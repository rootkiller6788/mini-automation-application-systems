/**
 * @file energy_optimization.h
 * @brief Building energy optimization --- demand response, load shifting,
 *        peak shaving, thermal storage, economic dispatch
 *
 * L1 --- Definitions: EnergyProfile, TariffStructure, DemandResponseSignal,
 *       BatteryStorage, ThermalStorage, OptimizationProblem
 * L2 --- Core Concepts: peak load management, demand-side management,
 *       time-of-use optimization, load factor improvement, cost minimization
 * L3 --- Math Structures: linear programming, quadratic programming,
 *       dynamic programming for energy scheduling
 * L4 --- Fundamental Laws: Karush-Kuhn-Tucker conditions, Bellman optimality
 *       principle, duality in convex optimization
 * L5 --- Algorithms: LP simplex for energy dispatch, DP for battery scheduling,
 *       greedy peak shaving, model-predictive load shedding
 * L7 --- Applications: Demand Response (ISO-NE, CAISO, ERCOT markets),
 *       LEED/Optimization credits, smart grid tariff optimization
 * L8 --- Advanced Topics: stochastic DP under price uncertainty,
 *       multi-agent building-grid coordination
 *
 * Course alignment:
 *   MIT 6.255 Optimization Methods / IDS.337 Energy Systems Optimization
 *   Stanford MS&E 211 Linear and Nonlinear Optimization
 *   Berkeley IEOR 262 Optimization Methods in Energy Systems
 *   ETH 227-0526 Energy Systems Optimization
 *   Tsinghua Building Energy Optimization
 *
 * Textbook: Boyd & Vandenberghe, "Convex Optimization" (2004)
 *           Luenberger & Ye, "Linear and Nonlinear Programming" (2016)
 *           ASHRAE Guideline 36 High-Performance Sequences of Operation
 */

#ifndef ENERGY_OPTIMIZATION_H
#define ENERGY_OPTIMIZATION_H

#include <stddef.h>
#include "building_model.h"

/* -----------------------------------------------------------------------------
 * L1: Core energy optimization type definitions
 * ----------------------------------------------------------------------------- */

/** Time-of-use electricity tariff */
typedef struct {
    int    n_periods;
    double *hour_start;         /**< start hour of each rate period */
    double *hour_end;           /**< end hour of each rate period */
    double *energy_rate;        /**< energy charge [$/kWh] */
    double *demand_rate;        /**< demand charge [$/kW] (monthly peak) */
    double fixed_charge;        /**< fixed monthly charge [$] */
    int    season;              /**< 0=winter, 1=summer, 2=shoulder */
} TariffStructure;

/** Demand response event signal from grid operator */
typedef struct {
    int    event_id;
    double start_hour;          /**< event start [hours from midnight] */
    double duration_hours;      /**< event duration [hours] */
    double incentive_rate;      /**< payment for load reduction [$/kWh] */
    double baseline_load_kW;    /**< customer baseline load [kW] */
    double target_reduction_kW; /**< requested load reduction [kW] */
    int    event_type;          /**< 0=economic, 1=emergency, 2=ancillary */
} DemandResponseEvent;

/** Battery energy storage system (BESS) */
typedef struct {
    double capacity_kWh;        /**< total energy capacity [kWh] */
    double power_rating_kW;     /**< max charge/discharge power [kW] */
    double soc;                 /**< current state of charge [0-1] */
    double soc_min;             /**< minimum SOC limit [0-1] */
    double soc_max;             /**< maximum SOC limit [0-1] */
    double charge_efficiency;   /**< round-trip charging efficiency [0-1] */
    double discharge_efficiency;/**< round-trip discharge efficiency [0-1] */
    double self_discharge_rate; /**< self-discharge per hour [1/hr] */
    int    cycles;              /**< cumulative cycle count for degradation */
} BatteryStorage;

/** Thermal energy storage (TES) --- chilled water or ice storage */
typedef struct {
    double capacity_kWh;        /**< usable storage capacity [kWh] */
    double stored_energy_kWh;   /**< currently stored energy [kWh] */
    double charge_rate_max_kW;  /**< maximum charge rate [kW] */
    double discharge_rate_max_kW;/**< maximum discharge rate [kW] */
    double standing_loss_rate;  /**< thermal loss per hour [1/hr] */
    double charge_efficiency;   /**< COP during charging */
} ThermalStorage;

/** Load profile over a time horizon */
typedef struct {
    int     n_hours;            /**< number of hours in profile */
    double *hour;               /**< hour index [0..23] or sequential */
    double *load_kW;            /**< electric load at each hour [kW] */
    double *cooling_load_kW;    /**< cooling load [kW] */
    double *heating_load_kW;    /**< heating load [kW] */
    double  peak_kW;            /**< peak power over horizon [kW] */
    double  total_kWh;          /**< total energy over horizon [kWh] */
} LoadProfile;

/** Energy cost result */
typedef struct {
    double energy_cost;         /**< total energy cost [$] */
    double demand_cost;         /**< total demand cost [$] */
    double dr_revenue;          /**< demand response revenue [$] */
    double total_cost;          /**< net cost (energy+demand-DR_revenue) [$] */
    double peak_load_kW;        /**< achieved peak load [kW] */
    double load_factor;         /**< average/peak load ratio */
    double energy_consumed_kWh; /**< total energy consumed [kWh] */
} EnergyCostResult;

/** Optimization schedule result (battery or TES dispatch) */
typedef struct {
    int     n_steps;            /**< number of time steps */
    double *time_hours;         /**< time at each step [hours] */
    double *power_kW;           /**< optimal power at each step (+charge/-discharge) */
    double *soc;                /**< state of charge at each step */
    double  objective_value;    /**< objective function value */
    int     feasible;           /**< 1=feasible solution found */
} DispatchSchedule;

/** Building energy profile with renewable generation */
typedef struct {
    LoadProfile demand;         /**< building electric demand */
    double      *solar_pv_kW;   /**< PV generation at each hour [kW] */
    int         has_battery;
    BatteryStorage battery;     /**< battery storage parameters */
    int         has_tes;
    ThermalStorage tes;         /**< thermal storage parameters */
} BuildingEnergyProfile;

/* -----------------------------------------------------------------------------
 * L2: Energy analysis and baseline computation
 * ----------------------------------------------------------------------------- */

/** Compute total energy cost under given tariff
 *  cost = sum(load_i * rate_i * dt) + max(load_i) * demand_rate
 *  Reference: NISTIR 85-3273 energy cost calculation */
void compute_energy_cost(const LoadProfile *load, const TariffStructure *tariff,
                          EnergyCostResult *result);

/** Compute baseline load using ASHRAE high-low-of-5 method
 *  Baseline = average of 5 highest loads from 10 most recent eligible days
 *  Reference: NAESB Measurement & Verification standards */
double compute_dr_baseline(const double *loads_10days, int n_days, int hours_per_day);

/** Compute load factor = average_load / peak_load
 *  Higher load factor = more efficient use of infrastructure */
double compute_load_factor(const double *load_kW, int n_hours);

/** Compute time-of-use (TOU) energy shifting potential [kWh]
 *  Sum of load that can be shifted from peak to off-peak periods */
double tou_shift_potential(const LoadProfile *load, const TariffStructure *tariff);

/** Compute demand charge savings from peak shaving [$/month]
 *  Savings = (old_peak - new_peak) * demand_rate */
double peak_shaving_savings(double old_peak_kW, double new_peak_kW,
                             double demand_rate);

/* -----------------------------------------------------------------------------
 * L3: Optimization algorithms for energy management
 * ----------------------------------------------------------------------------- */

/** Greedy battery scheduling: charge when cheap, discharge when expensive
 *  Simple threshold-based dispatch heuristic
 *  Returns dispatch schedule (caller must free power_kW and soc arrays) */
DispatchSchedule greedy_battery_schedule(const double *load_kW,
                                          const double *price_per_kWh,
                                          const BatteryStorage *battery,
                                          int n_hours, double dt_hours);

/** LP-based optimal battery dispatch minimizing energy cost
 *  min sum(price_i * net_load_i * dt)
 *  s.t. SOC dynamics, power limits, SOC bounds
 *  Uses simple projected gradient for convex QP (no external solver)
 *  Returns 0 on success, -1 on infeasibility */
int optimal_battery_dispatch(const double *load_kW,
                              const double *price_per_kWh,
                              const BatteryStorage *battery,
                              int n_hours, double dt_hours,
                              DispatchSchedule *schedule);

/** Peak shaving with battery: limit grid power to target, use battery for remainder
 *  If load > target: discharge battery
 *  If load < target: charge battery (subject to SOC limits)
 *  Returns actual peak achieved [kW] */
double peak_shave_battery(const double *load_kW, int n_hours,
                           BatteryStorage *battery, double target_kW,
                           double dt_hours, double *battery_power_kW);

/** Optimal thermal storage scheduling
 *  Charge TES during off-peak, discharge during on-peak
 *  Accounts for chiller COP improvement at night (lower condenser temp) */
DispatchSchedule thermal_storage_schedule(const double *cooling_load_kW,
                                           const double *price_per_kWh,
                                           const ThermalStorage *tes,
                                           int n_hours, double dt_hours);

/** Dynamic programming for battery scheduling under TOU tariff
 *  State: SOC discretized into N levels
 *  Decision: charge/discharge amount
 *  Bellman: V(k, soc) = min_{action} [ cost(k, action) + V(k+1, soc_next) ]
 *  Returns 0 on success, -1 on error */
int dp_battery_schedule(const double *load_kW, const double *price_per_kWh,
                         const BatteryStorage *battery, int n_hours,
                         double dt_hours, int soc_discretization,
                         DispatchSchedule *schedule);

/** Solve small linear program for energy dispatch using simplex method
 *  min c'x s.t. Ax <= b, x >= 0
 *  n_vars <= 20, n_constraints <= 30 (small building optimization)
 *  Returns objective value, x filled with solution */
double simplex_energy_dispatch(const double *c, const double *A,
                                const double *b, int n_vars, int n_constraints,
                                double *x, int *feasible);

/* -----------------------------------------------------------------------------
 * L4: KKT conditions and optimality verification for energy problems
 * ----------------------------------------------------------------------------- */

/** Verify KKT conditions for battery dispatch LP
 *  Checks: primal feasibility, dual feasibility, complementary slackness
 *  Returns 0 if KKT satisfied, non-zero for each violation */
int kkt_verify_battery_dispatch(const double *load_kW, const double *price,
                                 const BatteryStorage *battery,
                                 const DispatchSchedule *schedule,
                                 int n_hours, double tol);

/** Compute marginal cost of energy storage capacity ($/kWh)
 *  Shadow price from dual variable of capacity constraint */
double storage_capacity_marginal_value(const double *price_per_kWh,
                                        int n_hours, double roundtrip_eff);

/* -----------------------------------------------------------------------------
 * L5: Demand response algorithms
 * ----------------------------------------------------------------------------- */

/** Compute optimal demand response load shed for a given event
 *  Maximizes: incentive * shed - discomfort * shed^2
 *  s.t. 0 <= shed <= max_shed
 *  Returns optimal shed [kW] */
double optimal_dr_shed(double incentive_rate, double discomfort_coeff,
                        double max_shed_kW);

/** Evaluate DR event participation: expected revenue vs. comfort penalty
 *  Revenue = sum_{events} incentive * shed * duration
 *  Penalty = discomfort * sum(shed^2 * duration) */
double dr_participation_value(const DemandResponseEvent *events, int n_events,
                               double max_shed_kW, double discomfort_coeff);

/** Pre-cooling strategy: lower zone temp before peak period to ride through
 *  Reduces cooling load during high-price hours
 *  Pre-cooling temp = T_set - delta_T * (peak_load / design_load)
 *  Reference: Braun (2003), Load Control Using Building Thermal Mass */
double precooling_setpoint(double base_setpoint_C, double peak_load_kW,
                            double design_load_kW, double max_delta_C);

/** Load shifting window: identify hours where load can be shifted
 *  Returns array of shiftable load [kW] per hour */
void shiftable_load_analysis(const LoadProfile *load, int n_hours,
                              double *shiftable_kW);

/** Global temperature adjustment for demand response
 *  Uniformly raise setpoints across building zones by delta_T
 *  Update all zones in envelope, return estimated load reduction [kW] */
double global_temp_adjust_dr(BuildingEnvelope *bldg, double delta_T_C,
                              double zone_UA);

/* -----------------------------------------------------------------------------
 * L6: Complete building energy optimization workflows
 * ----------------------------------------------------------------------------- */

/** Compute monthly energy cost for building with given tariff and load */
EnergyCostResult monthly_energy_cost(const LoadProfile *hourly_load,
                                      const TariffStructure *tariff,
                                      int days_in_month);

/** Optimize building energy profile: combine solar, battery, TES
 *  to minimize total cost under tariff
 *  Returns optimized net cost [$] */
double optimize_building_energy(BuildingEnergyProfile *profile,
                                 const TariffStructure *tariff,
                                 int n_hours, double dt_hours,
                                 double *net_load_out_kW);

/** Free dispatch schedule resources */
void dispatch_schedule_free(DispatchSchedule *sched);

/** Compute levelized cost of energy storage [$/kWh-cycle] */
double storage_levelized_cost(double capital_cost, double capacity_kWh,
                               int lifetime_cycles, double efficiency);

/** Peak demand limiting controller
 *  Monitors building demand and sheds loads to stay below limit
 *  Returns load shed amount [kW] */
double demand_limiting_control(double current_load_kW, double demand_limit_kW,
                                const double *sheddable_loads, int n_loads,
                                double *shed_amounts);

#endif /* ENERGY_OPTIMIZATION_H */
