/**
 * smart_grid.h
 *
 * Smart Grid and Distributed Energy Resources (DER) integration.
 * Covers microgrid control, demand response, renewable forecasting,
 * and islanding detection for modern power systems.
 *
 * Knowledge coverage:
 *   L1: DER, Microgrid, DemandResponse structs
 *   L2: Islanding detection, frequency restoration, power balance
 *   L3: Stochastic processes (renewable variability), optimization
 *   L4: Conservation of energy in islanded microgrids
 *   L5: Battery SOC tracking, DER dispatch algorithms
 *   L7: Smart grid applications, renewable integration
 *   L8: Probabilistic renewable forecasting, agent-based DER control
 *   L9: 100% inverter-based grids, autonomous energy systems
 *
 * Reference: IEEE 1547-2018 (DER Interconnection); Hatziargyriou,
 *   "Microgrids: Architectures and Control" (2014); NIST Framework
 *   for Cyber-Physical Systems.
 */

#ifndef SMART_GRID_H
#define SMART_GRID_H

#ifdef __cplusplus
extern "C" {
#endif

#define SG_MAX_DER     200
#define SG_MAX_BUSES   300

/** Distributed Energy Resource types */
typedef enum {
    DER_SOLAR    = 0,
    DER_WIND     = 1,
    DER_BATTERY  = 2,
    DER_EV       = 3,
    DER_FUEL_CELL = 4,
    DER_MICROTURBINE = 5,
    DER_DIESEL_GEN   = 6
} DERType;

/** A single Distributed Energy Resource */
typedef struct {
    int      id;
    DERType  type;
    int      bus_id;
    double   P_rated;
    double   P_current;
    double   Q_current;
    double   soc;
    double   soc_min;
    double   soc_max;
    double   efficiency;
    double   ramp_rate;
    int      online;
} DER;

/** Microgrid configuration */
typedef struct {
    int      id;
    int      n_buses;
    int      buses[SG_MAX_BUSES];
    int      n_ders;
    DER      ders[SG_MAX_DER];
    int      is_islanded;
    double   f_nominal;
    double   V_nominal;
    double   P_load_total;
    double   P_gen_total;
} Microgrid;

/** Demand response program parameters */
typedef struct {
    int      bus_id;
    double   flexible_load;
    double   price_signal;
    double   elasticity;
    double   curtailment;
    double   incentive;
} DemandResponse;

/** Solar irradiance forecast data point */
typedef struct {
    double   time_hours;
    double   irradiance;
    double   temperature;
    double   cloud_cover;
} SolarForecast;

/** Wind speed forecast data point */
typedef struct {
    double   time_hours;
    double   wind_speed;
    double   air_density;
} WindForecast;

/* ---- API ---- */

/** Initialize a DER unit. O(1). */
void sg_der_init(DER *der, DERType type, int bus_id, double P_rated,
                 double soc_init, double efficiency, double ramp_rate);

/** Compute solar PV power output from irradiance.
 *  P = irradiance * area * efficiency * (1 - beta*(T_cell - 25))
 *  Complexity: O(1). */
double sg_solar_power(double irradiance, double area, double efficiency,
                      double temperature, double beta);

/** Compute wind turbine power from wind speed using cubic power curve.
 *  P = 0.5 * rho * A * Cp * v^3  (Betz limit: Cp_max = 0.593)
 *  Complexity: O(1). */
double sg_wind_power(double wind_speed, double air_density,
                     double rotor_area, double Cp);

/** Update battery state of charge.
 *  SOC_new = SOC_old + (P_charge * efficiency - P_discharge/efficiency) * dt / capacity
 *  Complexity: O(1). */
double sg_battery_soc_update(double soc_current, double P, double dt,
                              double capacity, double efficiency);

/** Detect islanding using rate-of-change-of-frequency (ROCOF).
 *  ROCOF = df/dt. If |ROCOF| > threshold, islanding is declared.
 *  Complexity: O(1). */
int sg_islanding_detect_rocof(double df_dt, double threshold);

/** Detect islanding using vector shift (phase jump) method.
 *  Complexity: O(1). */
int sg_islanding_detect_vector_shift(double delta_theta, double threshold);

/** Compute frequency restoration setpoint for an islanded microgrid.
 *  Uses droop control: Delta_P = -K_f * (f_meas - f_nominal)
 *  Complexity: O(1). */
double sg_frequency_droop(double f_meas, double f_nominal, double K_f);

/** Dispatch DER units to meet net load in an islanded microgrid.
 *  Priority: renewables first, then battery, then dispatchable.
 *  Complexity: O(n_ders). */
void sg_microgrid_dispatch(Microgrid *mg);

/** Compute microgrid power balance: P_gen_total - P_load_total.
 *  Complexity: O(n_ders). */
double sg_power_balance(const Microgrid *mg);

/** Optimize demand response curtailment given a price signal.
 *  Curtailment = elasticity * (price_signal - base_price) / base_price
 *  capped at flexible_load.
 *  Complexity: O(1). */
double sg_demand_response_curtailment(double flexible_load, double price,
                                       double base_price, double elasticity);

/** Simple persistence forecast for solar irradiance.
 *  Next value = current value (persistence model, baseline).
 *  Complexity: O(1). */
double sg_forecast_solar_persistence(double current_irradiance);

/** Simple persistence forecast for wind speed. O(1). */
double sg_forecast_wind_persistence(double current_wind_speed);

/** Check if microgrid has sufficient generation for islanded operation.
 *  Returns 1 if sufficient, 0 otherwise.
 *  Complexity: O(n_ders). */
int sg_microgrid_self_sufficiency(const Microgrid *mg);

/** Compute the levelized cost of energy (LCOE) for a DER.
 *  LCOE = (capital_cost * CRF + O_and_M) / (8760 * capacity_factor * P_rated)
 *  CRF = r*(1+r)^n / ((1+r)^n - 1)
 *  Complexity: O(1). */
double sg_lcoe(double capital_cost, double om_cost, double P_rated,
               double capacity_factor, double discount_rate, int lifetime_years);

#ifdef __cplusplus
}
#endif

#endif /* SMART_GRID_H */