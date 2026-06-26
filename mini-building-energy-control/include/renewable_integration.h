/**
 * @file renewable_integration.h
 * @brief Renewable energy integration --- solar PV, wind, ground source,
 *        forecasting, storage coupling
 *
 * L1 --- Definitions: PVArray model, WindTurbine, GroundSourceHeatPump,
 *       SolarThermal, RenewableProfile
 * L2 --- Core Concepts: solar geometry, PV cell efficiency, MPPT,
 *       capacity factor, self-consumption, net-zero energy
 * L3 --- Math Structures: solar radiation models (HDKR, Perez),
 *       equivalent-circuit PV model, Weibull wind distribution
 * L7 --- Applications: Net-Zero Energy Buildings (NZEB), CA Title 24 solar
 *       mandate, Passive House, LEED Zero Carbon
 * L9 --- Research Frontiers: building-integrated photovoltaics (BIPV),
 *       agrivoltaics, building as virtual power plant
 *
 * Course alignment:
 *   MIT 4.463 Building Technology / 2.627 Solar Energy
 *   Stanford CEE 176C Energy Efficient Buildings / CEE 173A Electricity
 *   Berkeley CE 290R Renewable Energy Systems
 *   ETH 227-0524 Renewable Energy Integration in Buildings
 *   Tsinghua Building Integrated Renewable Energy
 *
 * Textbook: Duffie & Beckman, "Solar Engineering of Thermal Processes" (2013)
 *           Kalogirou, "Solar Energy Engineering" (2014)
 *           Masters, "Renewable and Efficient Electric Power Systems" (2013)
 */

#ifndef RENEWABLE_INTEGRATION_H
#define RENEWABLE_INTEGRATION_H

#include "building_model.h"
#include "energy_optimization.h"
#include <stddef.h>

/* -----------------------------------------------------------------------------
 * L1: Renewable energy system type definitions
 * ----------------------------------------------------------------------------- */

/** Solar PV panel model (single-diode equivalent circuit) */
typedef struct {
    int    n_panels;           /**< number of panels in array */
    double panel_area_m2;      /**< area per panel [m^2] */
    double rated_power_W;      /**< STC rated power per panel [W] */
    double efficiency_stc;     /**< STC module efficiency [0-1] */
    double temp_coeff_power;   /**< power temperature coefficient [%/degC] */
    double NOCT;               /**< nominal operating cell temp [degC] */
    double tilt_deg;           /**< array tilt angle [deg from horizontal] */
    double azimuth_deg;        /**< array azimuth [deg, 0=south in NH] */
    double inverter_efficiency;/**< inverter efficiency [0-1] */
    double soiling_loss;       /**< soiling/dirt loss factor [0-1] */
    double wiring_loss;        /**< DC and AC wiring loss [0-1] */
    double degradation_rate;   /**< annual degradation rate [1/year] */
    int    age_years;          /**< system age [years] */
} PVArray;

/** PV power output model */
typedef struct {
    double dc_power_W;         /**< DC power output [W] */
    double ac_power_W;         /**< AC power after inverter [W] */
    double cell_temp_C;        /**< cell temperature [degC] */
    double plane_of_array_Wm2; /**< POA irradiance [W/m^2] */
    double efficiency_actual;  /**< actual operating efficiency */
} PVPowerOutput;

/** Wind turbine (small building-scale, <100 kW) */
typedef struct {
    double rotor_diameter_m;   /**< rotor diameter [m] */
    double rated_power_kW;     /**< rated power [kW] */
    double rated_wind_speed;   /**< rated wind speed [m/s] */
    double cut_in_speed;       /**< cut-in wind speed [m/s] */
    double cut_out_speed;      /**< cut-out wind speed [m/s] */
    double hub_height_m;       /**< hub height [m] */
    double power_coefficient;  /**< Cp max (Betz limit = 0.593) */
} WindTurbine;

/** Ground source heat pump (GSHP) */
typedef struct {
    double heating_capacity_kW;/**< rated heating capacity [kW] */
    double cooling_capacity_kW;/**< rated cooling capacity [kW] */
    double COP_heating;        /**< heating coefficient of performance */
    double COP_cooling;        /**< cooling EER / energy efficiency ratio */
    double borehole_depth_m;   /**< borehole depth [m] */
    int    n_boreholes;        /**< number of boreholes */
    double ground_conductivity;/**< ground thermal conductivity [W/(m*K)] */
    double ground_temp_C;      /**< undisturbed ground temperature [degC] */
    double entering_water_temp_min_C;
    double entering_water_temp_max_C;
} GroundSourceHP;

/** Solar thermal collector */
typedef struct {
    double area_m2;            /**< collector area [m^2] */
    double efficiency_optical; /**< optical efficiency (eta_0) */
    double loss_coeff_1;       /**< first-order heat loss coeff [W/(m^2*K)] */
    double loss_coeff_2;       /**< second-order heat loss coeff [W/(m^2*K^2)] */
    double tilt_deg;           /**< collector tilt [deg] */
    double azimuth_deg;        /**< collector azimuth [deg] */
    double fluid_capacity;     /**< fluid thermal capacity [kJ/K] */
} SolarThermalCollector;

/** Complete renewable energy system for a building */
typedef struct {
    int                 has_pv;
    PVArray             pv;
    int                 has_wind;
    WindTurbine         wind;
    int                 has_gshp;
    GroundSourceHP      gshp;
    int                 has_solar_thermal;
    SolarThermalCollector solar_thermal;
    int                 has_battery;
    BatteryStorage      battery;  /* from energy_optimization.h */
} RenewableSystem;

/** Renewable generation profile over time */
typedef struct {
    int     n_hours;
    double *time_hours;
    double *pv_power_kW;       /**< PV generation [kW] */
    double *wind_power_kW;     /**< wind generation [kW] */
    double *total_renewable_kW; /**< total renewable [kW] */
    double  total_energy_kWh;  /**< total energy generated [kWh] */
    double  capacity_factor;   /**< overall capacity factor */
} RenewableProfile;

/* -----------------------------------------------------------------------------
 * L2: Solar geometry and resource assessment
 * ----------------------------------------------------------------------------- */

/** Compute extraterrestrial solar radiation on horizontal surface [W/m^2]
 *  G_on = G_sc * (1 + 0.033*cos(360*n/365))
 *  G_sc = 1367 W/m^2 (solar constant)
 *  n = day of year (1-365) */
double extraterrestrial_radiation(int day_of_year);

/** Compute solar declination angle [deg]
 *  delta = 23.45 * sin(360/365 * (284 + n))
 *  Cooper (1969) equation */
double solar_declination(int day_of_year);

/** Compute equation of time [minutes] (Spencer, 1971)
 *  Correction for earth's elliptical orbit */
double equation_of_time(int day_of_year);

/** Compute sunrise/sunset hour angle [deg]
 *  cos(omega_s) = -tan(phi)*tan(delta)
 *  phi = latitude [deg], delta = declination [deg]
 *  Returns hour angle at sunset, negative for sunrise */
double sunset_hour_angle(double latitude_deg, double declination_deg);

/** Compute day length [hours]
 *  N = 2/15 * arccos(-tan(phi)*tan(delta)) */
double day_length_hours(double latitude_deg, int day_of_year);

/** Compute clearness index Kt = GHI / G_extraterrestrial
 *  Used to classify sky conditions: clear (>0.65), partly cloudy, overcast (<0.3) */
double clearness_index(double GHI_Wm2, double extraterrestrial_Wm2);

/** Decompose GHI into DNI and DHI using Erbs correlation (1982)
 *  Based on clearness index Kt
 *  Reference: Erbs, Klein, Duffie (1982) */
void erbs_decomposition(double GHI, double extraterrestrial,
                         double *DNI, double *DHI);

/** Compute plane-of-array (POA) irradiance using HDKR model
 *  (Hay-Davies-Klucher-Reindl anisotropic sky model)
 *  POA = beam_component + diffuse_component + ground_reflected
 *  Reference: Duffie & Beckman (2013), Chapter 2 */
double hdkr_poa_irradiance(double GHI, double DNI, double DHI,
                            double tilt_deg, double azimuth_deg,
                            double sun_zenith_deg, double sun_azimuth_deg,
                            double albedo);

/** Compute sun position: zenith, azimuth, altitude
 *  Zenith = 90 - altitude
 *  Uses solar time, declination, latitude */
void sun_position_full(double latitude_deg, double longitude_deg,
                        int day_of_year, double local_hour,
                        int timezone_offset_h,
                        double *zenith_deg, double *azimuth_deg,
                        double *altitude_deg);

/* -----------------------------------------------------------------------------
 * L3: PV system modeling and performance
 * ----------------------------------------------------------------------------- */

/** Compute PV cell temperature [degC]
 *  T_cell = T_ambient + (NOCT - 20) * G / 800
 *  NOCT = Nominal Operating Cell Temperature (typically 42-47 degC)
 *  Reference: Duffie & Beckman (2013), eq. 23.2.2 */
double pv_cell_temperature(double ambient_temp_C, double irradiance_Wm2,
                            double NOCT);

/** Compute PV module DC power output [W]
 *  P_dc = P_rated * (G/G_ref) * [1 + gamma*(T_cell - T_ref)]
 *  G_ref = 1000 W/m^2, T_ref = 25 C
 *  gamma = temperature coefficient (negative, typ -0.003 to -0.005 /degC) */
double pv_dc_power(double rated_power_W, double irradiance_Wm2,
                    double cell_temp_C, double temp_coeff_power);

/** Compute PV AC power after inverter [W]
 *  P_ac = P_dc * eta_inverter (for P_dc < P_inv_rated)
 *  Clipping for P_dc > P_inv_rated */
double pv_ac_power(double dc_power_W, double inverter_rated_W,
                    double inverter_efficiency);

/** Compute total PV array output with all system losses
 *  Accounts for: soiling, wiring, mismatch, degradation, availability */
PVPowerOutput pv_array_output(const PVArray *pv, double irradiance_poa_Wm2,
                               double ambient_temp_C);

/** Compute annual PV energy production [kWh/year]
 *  Using monthly average POA irradiance and temperatures
 *  Simplified method from NREL PVWatts */
double pv_annual_energy(const PVArray *pv, const double *monthly_poa_kWh,
                         const double *monthly_temp_C);

/** Compute capacity factor for PV system
 *  CF = annual_energy / (rated_power * 8760) */
double pv_capacity_factor(double annual_energy_kWh, double rated_power_kW);

/** Compute optimal tilt angle for PV array [deg]
 *  Maximizing annual energy: tilt approx = latitude for most locations
 *  For winter-maximizing: tilt = latitude + 15 deg
 *  For summer-maximizing: tilt = latitude - 15 deg */
double pv_optimal_tilt(double latitude_deg, int season);  /* season: 0=annual, 1=winter, 2=summer */

/* -----------------------------------------------------------------------------
 * L5: Wind power and heat pump models
 * ----------------------------------------------------------------------------- */

/** Compute wind speed at hub height using power law profile
 *  v2/v1 = (h2/h1)^alpha
 *  alpha = wind shear exponent (~0.14 for open terrain, ~0.25 for urban)
 *  Reference: Masters (2013) */
double wind_speed_at_height(double v_ref, double h_ref,
                             double h_target, double shear_exponent);

/** Compute wind turbine power output [kW]
 *  P = 0.5 * rho * A * Cp * v^3
 *  With cut-in, rated, cut-out speeds
 *  Returns power [kW] */
double wind_turbine_power(const WindTurbine *turbine, double wind_speed_ms);

/** Compute Weibull distribution probability density
 *  f(v) = (k/c)*(v/c)^(k-1)*exp(-(v/c)^k)
 *  k = shape parameter, c = scale parameter [m/s] */
double weibull_pdf(double wind_speed, double k, double c);

/** Estimate Weibull parameters from mean wind speed
 *  k approx= (sigma/v_mean)^{-1.086} (Justus approximation)
 *  c = v_mean / Gamma(1 + 1/k) */
void weibull_parameters(double mean_wind_speed, double std_wind_speed,
                         double *k, double *c);

/** Compute GSHP COP as function of entering water temperature
 *  COP(T) = COP_rated * [1 - beta*(T - T_ref)]
 *  Beta depends on heat pump characteristics
 *  Returns temperature-adjusted COP */
double gshp_cop_adjusted(double COP_rated, double entering_water_temp_C,
                          double design_ewt_C, double degradation_per_K);

/** Compute solar thermal collector useful energy gain [W]
 *  Q_u = A_c * [eta_0*G_T - a1*(T_in - T_amb) - a2*(T_in - T_amb)^2]
 *  Reference: EN 12975-2:2006 Solar thermal collector standard */
double solar_thermal_output(const SolarThermalCollector *collector,
                             double irradiance_Wm2, double inlet_temp_C,
                             double ambient_temp_C);

/** Compute self-consumption ratio: ratio of PV energy consumed on-site
 *  SCR = min(PV_generation, building_load) integrated over time
 *  Returns self-consumption ratio [0-1] */
double self_consumption_ratio(const double *pv_gen_kW, const double *load_kW,
                               int n_hours);

/** Compute net-zero energy balance: net_energy = generation - consumption
 *  Positive = net producer, Negative = net consumer
 *  Returns annual net energy [kWh] */
double net_zero_balance(const RenewableProfile *gen,
                         const LoadProfile *load);

/** Simple PV power forecast using persistence + clear-sky model
 *  Forecast = alpha * persistence + (1-alpha) * clear_sky_model
 *  alpha decreases with horizon
 *  Returns forecasted PV power for each hour [kW] */
void pv_persistence_forecast(const double *recent_pv_kW, int n_recent,
                              const double *clear_sky_Wm2, int n_forecast,
                              const PVArray *pv, double *forecast_kW);

/** Compute levelized cost of electricity (LCOE) for PV system [$/kWh]
 *  LCOE = (CAPEX + sum(OPEX/(1+r)^t)) / sum(E_gen/(1+r)^t)
 *  Simplified: LCOE = (CAPEX + NPV_OPEX) / total_energy */
double pv_lcoe(double capex, double annual_opex, double annual_energy_kWh,
                int lifetime_years, double discount_rate);

/** Check California Title 24 solar mandate compliance
 *  Minimum PV system size based on climate zone and floor area
 *  CEC Reference: 2019 Building Energy Efficiency Standards Section 150.1 */
double title24_minimum_pv_kW(double floor_area_m2, int climate_zone,
                              int dwelling_units);

#endif /* RENEWABLE_INTEGRATION_H */
