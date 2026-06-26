/**
 * stability_analysis.h
 *
 * Power System Stability Analysis.
 * Covers transient stability (swing equation, equal area criterion),
 * small-signal stability (eigenvalue analysis, participation factors),
 * and voltage stability (PV curves, V-Q sensitivity).
 *
 * Knowledge coverage:
 *   L1: SwingEq, StabilityResult, SMIB, Contingency structs
 *   L2: Rotor angle stability, voltage stability concepts
 *   L3: Nonlinear ODEs, linearization, eigenvalue analysis
 *   L4: Equal area criterion, Lyapunov indirect method
 *   L5: Swing equation integration (RK4), eigenvalue computation
 *   L6: Single-Machine Infinite-Bus (SMIB), IEEE 9-bus transient
 *   L7: N-1 contingency screening for grid operations
 *
 * Reference: Kundur, "Power System Stability and Control" (1994);
 *   Sauer and Pai, "Power System Dynamics and Stability" (1998).
 */

#ifndef STABILITY_ANALYSIS_H
#define STABILITY_ANALYSIS_H

#ifdef __cplusplus
extern "C" {
#endif

/** Swing equation state for a synchronous machine */
typedef struct {
    double  H;
    double  D;
    double  omega_s;
    double  P_m;
    double  P_e;
    double  delta;
    double  omega;
    double  P_max;
} SwingEq;

/** Single-Machine Infinite-Bus (SMIB) parameters */
typedef struct {
    double  H;
    double  D;
    double  X_d;
    double  X_tr;
    double  X_line;
    double  E_prime;
    double  V_inf;
    double  omega_s;
    double  P_m;
} SMIB;

/** Results from stability analysis */
typedef struct {
    double  critical_clearing_time;
    double  critical_clearing_angle;
    double  stability_margin;
    int     is_stable;
    int     n_eigenvalues;
    double *eigenvalues_real;
    double *eigenvalues_imag;
    double *damping_ratios;
    double  min_damping;
} StabilityResult;

/** Contingency definition for N-1 screening */
typedef struct {
    int     type;
    int     element_id;
    double  fault_time;
    double  clearing_time;
    int     fault_bus;
    double  fault_Z;
} Contingency;

/* ---- API ---- */

double sa_equal_area_cca(const SMIB *smib, double P_e_fault, double P_e_post);
double sa_critical_clearing_time(const SMIB *smib, double delta_cc);
void sa_swing_init(const SMIB *smib, SwingEq *sw);
void sa_swing_rk4_step(SwingEq *sw, double dt);
void sa_swing_simulate(SwingEq *sw, const double *P_e, int n_steps,
                       double dt, double *delta_out, double *omega_out);
void sa_small_signal_matrix(const SwingEq *sw, double A[4]);
void sa_eigenvalues_2x2(const double A[4], double *sigma,
                        double *omega_d, double *zeta);
void sa_participation_factors(const double *A, int n, double *participation);
double sa_max_power_transfer(double V_send, double V_recv, double X);
double sa_voltage_stability_L_index(const double *F, const double *V,
                                     int n, int bus_j);
double sa_vq_sensitivity(const double *J, int n, int bus_i, int *pq_bus_map);
double sa_line_outage_distribution_factor(const double *Ybus,
                                           const double *Bprime,
                                           int n, int line_lm, int line_k);
void sa_contingency_screening(const double *base_flows,
                               const double *ratings, int n_br,
                               const Contingency *contingencies,
                               int n_contingencies, double *severity);

#ifdef __cplusplus
}
#endif

#endif /* STABILITY_ANALYSIS_H */