/**
 * agc_controller.h
 *
 * Automatic Generation Control (AGC) for power systems.
 * Implements load frequency control (LFC), tie-line bias control,
 * and Area Control Error (ACE) computation.
 *
 * Knowledge coverage:
 *   L1: AGCArea, AGCController, AGCSystem structs
 *   L2: Frequency regulation (primary/secondary/tertiary), ACE concept
 *   L3: PI control, integrator windup, deadband nonlinearity
 *   L4: Frequency-power droop characteristic (R = Delta_f / Delta_P)
 *   L5: Digital PI controller with anti-windup
 *   L6: Kundur two-area system for AGC simulation
 *
 * Reference: Kundur, "Power System Stability and Control" (1994),
 *   Ch.11; IEEE Std 122-1985; NERC BAL-001-2 standard.
 */

#ifndef AGC_CONTROLLER_H
#define AGC_CONTROLLER_H

#ifdef __cplusplus
extern "C" {
#endif

/** The three levels of frequency control in power systems */
typedef enum {
    FC_PRIMARY   = 0,
    FC_SECONDARY = 1,
    FC_TERTIARY  = 2
} FrequencyControlLevel;

/** A single control area in a multi-area interconnection */
typedef struct {
    int     id;
    double  bias_B;
    double  droop_R;
    double  inertia_H;
    double  damping_D;
    double  P_tie_scheduled;
    double  P_tie_actual;
    double  delta_f;
    double  delta_P_m;
    double  delta_P_L;
    double  ACE;
} AGCArea;

/** PI-based AGC controller for secondary frequency regulation */
typedef struct {
    double  K_p;
    double  K_i;
    double  dt;
    double  integral_error;
    double  ace_deadband;
    double  output_min;
    double  output_max;
    double  output;
} AGCController;

/** Status codes for AGC operation */
typedef enum {
    AGC_OK            = 0,
    AGC_DEADBAND      = 1,
    AGC_SATURATED     = 2,
    AGC_EMERGENCY     = 3,
    AGC_NOT_CONVERGED = -1
} AGCStatus;

/** Multi-area AGC system configuration */
typedef struct {
    int           n_areas;
    double        f_nominal;
    double        tie_line_K_s;
    AGCArea      *areas;
    AGCController *controllers;
} AGCSystem;

/** Simplified governor-turbine model: G(s) = 1/(1+s*T_g) * 1/(1+s*T_t) */
typedef struct {
    double  T_g;
    double  T_t;
    double  droop_R;
    double  P_ref;
    double  x_g;
    double  x_t;
    double  P_m;
} GovernorTurbine;

/* ---- Core AGC API ---- */

AGCSystem* agc_system_create(int n_areas, double f_nominal);
void agc_system_free(AGCSystem *sys);
void agc_area_init(AGCArea *area, double bias_B, double droop_R,
                   double inertia_H, double damping_D, double P_tie_sched);
void agc_controller_init(AGCController *ctrl, double K_p, double K_i,
                         double dt, double deadband,
                         double out_min, double out_max);
double agc_compute_ACE(const AGCArea *area);
AGCStatus agc_controller_step(AGCController *ctrl, AGCArea *area);
void agc_primary_response(double H, double D, double droop_R,
                          double delta_P_L, double dt,
                          double *delta_f, double *delta_P_m);
void agc_system_simulate(AGCSystem *sys, int n_steps);
double agc_steady_state_freq_deviation(double delta_P_L, double D,
                                        double droop_R);
void governor_turbine_init(GovernorTurbine *gt, double T_g, double T_t,
                           double droop_R, double P_ref);
double governor_turbine_step(GovernorTurbine *gt, double delta_f, double dt);
double agc_tie_line_power_step(double *P_tie, double T12,
                               double delta_f1, double delta_f2, double dt);

#ifdef __cplusplus
}
#endif

#endif /* AGC_CONTROLLER_H */
