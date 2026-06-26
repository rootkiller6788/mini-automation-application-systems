/**
 * @file reactor_safety.h
 * @brief Reactor safety analysis, runaway detection, and protection systems
 *
 * Covers L4: Semenov theory, Frank-Kamenetskii, critical conditions
 * Covers L7: industrial safety for pharma, petrochemical, nuclear applications
 *
 * References:
 *   - Semenov (1928) Thermal Explosion Theory
 *   - Frank-Kamenetskii (1939) Thermal Ignition
 *   - CCPS Guidelines for Chemical Process Quantitative Risk Analysis
 *   - IEC 61511 Functional Safety for Process Industry
 *
 * Course: Purdue CHE 575, MIT 10.450, Cambridge 4F3
 */

#ifndef REACTOR_SAFETY_H
#define REACTOR_SAFETY_H

#include "reactor_model.h"

/* Safety integrity levels per IEC 61511 */
typedef enum {
    SIL_NONE = 0,
    SIL_1    = 1,
    SIL_2    = 2,
    SIL_3    = 3,
    SIL_4    = 4
} safety_integrity_level_t;

/* Runaway severity classification */
typedef enum {
    RUNAWAY_SAFE       = 0,  /**< Normal operation */
    RUNAWAY_WARNING    = 1,  /**< Elevated risk, monitor closely */
    RUNAWAY_CRITICAL   = 2,  /**< Immediate action required */
    RUNAWAY_INESCAPABLE = 3  /**< Quench/inhibit immediately */
} runaway_level_t;

/* Safety barrier types (LOPA - Layer of Protection Analysis) */
typedef enum {
    BARRIER_INHERENT     = 0,  /**< Inherently safer design */
    BARRIER_PASSIVE      = 1,  /**< Passive protection (dike, blast wall) */
    BARRIER_ACTIVE       = 2,  /**< Active protection (relief valve) */
    BARRIER_SIS          = 3,  /**< Safety Instrumented System */
    BARRIER_MITIGATION   = 4   /**< Emergency response mitigation */
} safety_barrier_type_t;

typedef struct {
    char name[64];
    safety_barrier_type_t type;
    double response_time;    /**< Barrier activation time (s) */
    double reliability;      /**< Probability of failure on demand (PFD) */
    int is_independent;      /**< Independent from initiating event */
    int is_auditable;        /**< Can be tested/proof-tested */
} safety_barrier_t;

typedef struct {
    double max_temperature;          /**< Maximum allowable temperature (K) */
    double max_pressure;             /**< Maximum allowable pressure (Pa) */
    double max_temperature_rate;     /**< Max dT/dt before alarm (K/s) */
    double max_pressure_rate;        /**< Max dP/dt (Pa/s) */
    double max_concentration[8];     /**< Max allowable concentrations */
    double relief_setpoint_pressure; /**< Relief valve setpoint (Pa) */
    double relief_setpoint_temp;     /**< Relief valve setpoint (K) */
    double quench_activation_temp;   /**< Quench system activation T (K) */
    double emergency_shutdown_temp;  /**< ESD activation T (K) */
    int n_safety_barriers;
    safety_barrier_t barriers[10];
} safety_limits_t;

typedef struct {
    safety_limits_t limits;
    double current_temp;
    double current_temp_rate;
    double current_pressure;
    double current_conc[8];
    double max_adiabatic_temp;      /**< MAT from adiabatic calorimetry */
    double time_to_max_rate;        /**< TMRad (s) - time to maximum rate */
    double accumulated_heat;        /**< Total heat released (J) */
    runaway_level_t runaway_level;
    int active_barriers;
    int failed_barriers;
    double safety_margin_temp;      /**< T_limit - T_current */
    double safety_margin_pressure;
} reactor_safety_state_t;

/* ==========================================================================
 * L4: Thermal Runaway Theory
 * ========================================================================== */

/** Compute Semenov number for CSTR */
double compute_semenov(const reaction_t *reaction, double c0, double t0,
                       double tau, const thermo_props_t *props);

/** Frank-Kamenetskii critical parameter delta for given geometry */
double frank_kamenetskii_delta(int geometry);

/** Critical ambient temperature for thermal explosion (Semenov) */
double critical_ambient_temp(const reaction_t *reaction, double c0,
                             const thermo_props_t *props, double ua);

/** Time to maximum rate under adiabatic conditions (TMRad) */
double time_to_maximum_rate(const reaction_t *reaction, double c0,
                            double t0, const thermo_props_t *props);

/** Maximum adiabatic temperature rise: dT_ad = (-dH)*C0/(rho*Cp) */
double adiabatic_temp_rise(const reaction_t *reaction, double c0,
                           const thermo_props_t *props);

/** Compute runaway risk index (0-100 scale) */
double runaway_risk_index(double semenov, double tm_ratio,
                          double temp_margin, double press_margin);

/* ==========================================================================
 * L7: Safety System Functions
 * ========================================================================== */

/** Initialize reactor safety state */
void safety_state_init(reactor_safety_state_t *state,
                       const safety_limits_t *limits);

/** Update safety state from current measurements */
void safety_state_update(reactor_safety_state_t *state,
                         double temp, double temp_rate,
                         double pressure, const double *conc, int n_conc);

/** Determine runaway level from safety margins */
runaway_level_t runaway_assessment(const reactor_safety_state_t *state);

/** Check if emergency quench should activate */
int quench_needed(const reactor_safety_state_t *state);

/** Determine required SIL based on risk analysis */
safety_integrity_level_t required_sil(double frequency, double consequence,
                                      int exposure_factor, int avoidability);

/** Probability of failure on demand (PFD) for given SIL */
double sil_pfd(safety_integrity_level_t sil);

/** Risk reduction factor for SIL level */
double sil_rrf(safety_integrity_level_t sil);

/** Layer of Protection Analysis (LOPA) for reactor scenario */
double lopa_risk(double initiating_frequency,
                 const double *barrier_pfds, int n_barriers,
                 double consequence_severity);

/** Hazard and Operability (HAZOP) guideword-based deviation check */
int hazop_deviation_check(double actual, double design, double tolerance,
                          const char *guideword);

/** Relief valve sizing for reactor (API 520) */
double relief_valve_area(double mass_flow, double discharge_coeff,
                         double set_pressure, double back_pressure,
                         double temp, double mol_weight, double compress_factor);

/** Dow Fire & Explosion Index for reactor */
double dow_fire_explosion_index(double material_factor, double general_hazard,
                                double special_hazard);

/** Compute safety instrumented function (SIF) availability */
double sif_availability(double pfd_sensors, double pfd_logic_solver,
                        double pfd_final_elements, int voting_architecture);

/** Reactor emergency depressurization time */
double emergency_depress_time(double volume, double initial_pressure,
                              double target_pressure, double valve_cv,
                              double mol_weight, double temp);

#endif /* REACTOR_SAFETY_H */
