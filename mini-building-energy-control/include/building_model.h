/**
 * @file building_model.h
 * @brief Building thermal dynamics models --- RC network, zone models,
 *        heat transfer, weather envelope
 *
 * L1 --- Definitions: BuildingZone, ThermalRCNetwork, WallAssembly, WeatherData,
 *       OccupancySchedule, InternalGain
 * L2 --- Core Concepts: thermal capacitance, thermal resistance, heat balance,
 *       multi-zone coupling, solar gain, infiltration, HVAC interaction
 * L3 --- Math Structures: ODE systems for thermal dynamics, state-space form
 * L4 --- Fundamental Laws: Fourier heat conduction, Newton's cooling law,
 *       conservation of energy, Stefan-Boltzmann radiation
 * L6 --- Canonical Systems: Single-zone RC model, multi-zone office building,
 *       ASHRAE standard zone
 *
 * Course alignment:
 *   MIT 4.401/4.464 Environmental Technologies in Buildings
 *   Stanford CEE 176A Energy Efficient Buildings
 *   Berkeley CE 268E Energy Systems and Control
 *   ETH 066-0422 Building Energy Simulation and Control
 *   Tsinghua Building Energy Research Centre (IBERC)
 *
 * Textbook: Underwood & Yik, "Modelling Methods for Energy in Buildings" (2004)
 *           ASHRAE Handbook --- Fundamentals (2021)
 *           Athienitis & O'Brien, "Modeling, Design, and Optimization of
 *           Net-Zero Energy Buildings" (2015)
 */

#ifndef BUILDING_MODEL_H
#define BUILDING_MODEL_H

#include <stddef.h>

/* -----------------------------------------------------------------------------
 * L1: Core type definitions for building thermal modeling
 * ----------------------------------------------------------------------------- */

/** A single thermal zone with lumped capacitance */
typedef struct {
    int    zone_id;             /**< zone identifier (1-indexed per ASHRAE) */
    double floor_area_m2;       /**< conditioned floor area [m^2] */
    double volume_m3;           /**< zone air volume [m^3] */
    double thermal_capacity;    /**< lumped heat capacitance [kJ/K] */
    double temperature_C;       /**< current zone air temperature [degC] */
    double humidity_ratio;      /**< humidity ratio [kg_H2O / kg_dry_air] */
    double setpoint_cool_C;     /**< cooling setpoint [degC] */
    double setpoint_heat_C;     /**< heating setpoint [degC] */
} BuildingZone;

/** External wall/roof/floor assembly (opaque envelope element) */
typedef struct {
    int    n_layers;            /**< number of material layers */
    double *layer_thickness;    /**< thickness of each layer [m] */
    double *layer_k;            /**< thermal conductivity of each layer [W/(m*K)] */
    double *layer_rho;          /**< density of each layer [kg/m^3] */
    double *layer_cp;           /**< specific heat of each layer [J/(kg*K)] */
    double area_m2;             /**< surface area [m^2] */
    double U_value;             /**< overall U-value [W/(m^2*K)] */
    double R_value;             /**< overall R-value [(m^2*K)/W] */
} WallAssembly;

/** Window/glazing element */
typedef struct {
    double area_m2;             /**< glazing area [m^2] */
    double U_value;             /**< center-of-glass U-value [W/(m^2*K)] */
    double SHGC;                /**< solar heat gain coefficient [0-1] */
    double visible_transmittance;
    double frame_fraction;      /**< frame area fraction [0-1] */
    int    orientation;         /**< azimuth angle [0=north, 90=east, ...] */
} WindowElement;

/** Outdoor weather data at a time step */
typedef struct {
    double outdoor_temp_C;      /**< dry-bulb temperature [degC] */
    double outdoor_humidity;    /**< humidity ratio [kg/kg] */
    double wind_speed_ms;       /**< wind speed [m/s] */
    double wind_direction_deg;  /**< wind direction [deg from north] */
    double global_horizontal_Wm2;  /**< global horizontal irradiance [W/m^2] */
    double direct_normal_Wm2;      /**< direct normal irradiance [W/m^2] */
    double diffuse_horizontal_Wm2; /**< diffuse horizontal irradiance [W/m^2] */
    double cloud_cover;         /**< cloud cover fraction [0-1] */
    double ground_temp_C;       /**< ground temperature [degC] */
} WeatherData;

/** Occupancy schedule (fraction of peak) */
typedef struct {
    int    day_type;            /**< 0=weekday, 1=saturday, 2=sunday/holiday */
    int    n_intervals;         /**< number of time intervals in schedule */
    double *time_hours;         /**< time points [hours from midnight] */
    double *occupancy_frac;     /**< occupancy fraction [0-1] at each time */
    double peak_occupants;      /**< number of people at full occupancy */
    double sensible_gain_per_person_W;  /**< sensible heat per person [W] */
    double latent_gain_per_person_W;    /**< latent heat per person [W] */
} OccupancySchedule;

/** Internal heat gains from equipment, lighting, people */
typedef struct {
    double equipment_W;         /**< plug/equipment load [W] */
    double lighting_W;          /**< lighting load [W] */
    double equipment_frac_radiant;  /**< radiant fraction of equipment [0-1] */
    double lighting_frac_radiant;   /**< radiant fraction of lighting [0-1] */
} InternalGain;

/** Complete building envelope model */
typedef struct {
    int               n_zones;           /**< number of thermal zones */
    BuildingZone      *zones;            /**< array of zones */
    WallAssembly      *walls;            /**< array of opaque envelope elements */
    WindowElement     *windows;          /**< array of window elements */
    int               n_wall_elements;   /**< number of wall elements */
    int               n_window_elements; /**< number of window elements */
    double            infiltration_ACH;  /**< infiltration rate [air changes/hr] */
    double            total_floor_area;  /**< total floor area [m^2] */
} BuildingEnvelope;

/** State vector for multi-zone building thermal dynamics */
typedef struct {
    int     n_states;            /**< number of states (typically = n_zones) */
    double *T_zone;             /**< zone temperatures [degC] */
    double *T_wall_inner;       /**< inner wall surface temperatures [degC] */
    double *T_wall_outer;       /**< outer wall surface temperatures [degC] */
} BuildingState;

/* -----------------------------------------------------------------------------
 * L2: Building physics --- thermal capacitance, resistance, heat balance
 * ----------------------------------------------------------------------------- */

/** Compute lumped thermal capacitance of air in a zone [kJ/K]
 *  C = rho_air * cp_air * V / 1000
 *  rho_air = 1.225 kg/m^3 at 15 C, cp_air = 1.005 kJ/(kg*K) */
double zone_thermal_capacitance(double volume_m3);

/** Compute U-value for a multi-layer wall assembly [W/(m^2*K)]
 *  U = 1 / (R_si + sum(L_i/k_i) + R_se)
 *  where R_si, R_se are interior/exterior surface resistances
 *  Reference: ISO 6946:2017 Building components thermal resistance */
double wall_U_value(const WallAssembly *wall);

/** Compute R-value from U-value [(m^2*K)/W] */
double wall_R_value(double U);

/** Overall heat loss coefficient UA for single zone [W/K]
 *  UA = sum_walls(U_i * A_i) + sum_windows(U_j * A_j) + rho*cp*infiltration*V/3600 */
double zone_UA_value(const WallAssembly *walls, int n_walls,
                     const WindowElement *windows, int n_windows,
                     double infiltration_ACH, double zone_volume);

/** Zone heat balance: dT/dt = (1/C) * [Q_gains - UA*(T - T_out)]
 *  returns dT/dt [K/s] */
double zone_temp_derivative(double T_zone, double T_out, double UA,
                            double C_thermal, double Q_internal);

/** Solar heat gain through a window [W]
 *  Q_solar = A_window * SHGC * I_solar * shading_factor
 *  I_solar depends on orientation, time, latitude */
double window_solar_gain(const WindowElement *win, double incident_irradiance,
                         double shading_factor);

/** Infiltration heat loss/gain [W]
 *  Q_inf = rho * cp * ACH * V / 3600 * (T_in - T_out)
 *  Standard: ASHRAE Handbook 2021, Chapter 16 */
double infiltration_heat_flow(double T_in, double T_out,
                              double ACH, double volume_m3);

/** Radiant heat exchange between two surfaces [W]
 *  q = sigma * epsilon * A * (T1^4 - T2^4), sigma = 5.67e-8
 *  Stefan-Boltzmann law for grey bodies */
double radiant_heat_exchange(double T1_K, double T2_K, double area_m2,
                             double emissivity);

/** Convective heat transfer coefficient for indoor surfaces [W/(m^2*K)]
 *  ASHRAE correlation: h = a * |dT|^n for natural convection */
double indoor_convection_coefficient(double T_surface, double T_air);

/* -----------------------------------------------------------------------------
 * L3: Multi-zone RC network and state-space formulation
 * ----------------------------------------------------------------------------- */

/** Build the thermal RC network state-space matrices for multi-zone building
 *  dx/dt = A*x + B*u + D*w
 *  x = zone temperatures, u = HVAC input [kW], w = disturbances (Tout, solar)
 *  Returns number of states (n_zones) on success, -1 on error */
int build_thermal_state_space(const BuildingEnvelope *bldg,
                               double **A, double **B, double **D,
                               int *n_rows, int *n_cols_u, int *n_cols_d);

/** Free allocated memory for state-space matrices */
void free_thermal_ss_matrices(double *A, double *B, double *D);

/** Compute inter-zone heat transfer coefficient [W/K]
 *  Based on surface area and combined convection/radiation coefficients */
double interzone_conductance(double area_m2, double h_combined);

/** Discretize continuous-time thermal model using Euler forward
 *  T_{k+1} = T_k + dt * dT/dt
 *  For stiff systems, use implicit Euler: T_{k+1} = (I - dt*A)^{-1} * (T_k + dt*B*u) */
void thermal_euler_step(BuildingState *state, const BuildingEnvelope *env,
                        const WeatherData *weather, double dt_hours,
                        double Q_hvac_kW);

/** Compute steady-state zone temperature for given HVAC input
 *  At steady state: 0 = A*x + B*u + D*w => x = -A^{-1}*(B*u + D*w) */
void steady_state_zone_temp(const double *A, int n, const double *B_u_D_w,
                             double *T_ss);

/* -----------------------------------------------------------------------------
 * L4: Building physics verification and diagnostics
 * ----------------------------------------------------------------------------- */

/** Self-test: verify conservation of energy for a simple 1-zone model
 *  Returns 0 on pass, non-zero on violation */
int energy_balance_self_test(double tol);

/** Check if building model parameters satisfy ASHRAE Standard 90.1 envelope
 *  requirements (maximum U-values by climate zone) */
int ashrae_901_envelope_check(const BuildingEnvelope *bldg, int climate_zone);

/** Compute Predicted Mean Vote (PMV) per Fanger's comfort model
 *  ISO 7730:2005 Ergonomics of the thermal environment
 *  PMV range: -3 (cold) to +3 (hot), 0 = neutral */
double fanger_pmv(double T_air, double T_radiant, double vel_air,
                  double humidity, double met_rate, double clo_level);

/** Compute Predicted Percentage Dissatisfied (PPD) from PMV
 *  PPD = 100 - 95*exp(-0.03353*PMV^4 - 0.2179*PMV^2)
 *  ISO 7730 comfort: PPD < 10% (acceptable) */
double fanger_ppd(double pmv);

/** Compute operative temperature [degC], the uniform temperature
 *  of an imaginary black enclosure with which occupant exchanges
 *  same heat by radiation and convection as in actual environment.
 *  T_op approx = (h_r*T_r + h_c*T_a)/(h_r + h_c) or for typical indoors: 0.5*(T_a + T_r) */
double operative_temperature(double T_air, double T_radiant);

/* -----------------------------------------------------------------------------
 * L6: Canonical building models (ASHRAE, DOE reference buildings)
 * ----------------------------------------------------------------------------- */

/** Initialize ASHRAE Standard 140 test case 600 (lightweight building)
 *  Single zone, 8m x 6m x 2.7m, south-facing window 12 m^2, no internal gains */
BuildingEnvelope ashrae140_case600(void);

/** Initialize DOE reference small office building (5 zones)
 *  511 m^2, 1 story, ASHRAE 90.1-2019 compliant */
BuildingEnvelope doe_ref_small_office(void);

/** Initialize a single-zone model with given parameters */
BuildingZone zone_create(int id, double area, double height,
                          double T0, double T_cool, double T_heat);

/** Create a standard wall assembly from U-value (simplified) */
WallAssembly wall_create_simple(double U_value, double area);

/** Create a standard window element */
WindowElement window_create(double area, double U, double SHGC, int orientation);

/** Free building envelope resources */
void building_envelope_free(BuildingEnvelope *bldg);

/** Initialize weather data from typical meteorological year (TMY) */
WeatherData weather_default(double T_out, double solar_GHI);

/** Initialize occupancy schedule for standard office (8:00-18:00) */
OccupancySchedule occupancy_office_default(double peak_occupants);

/** Compute solar position (altitude, azimuth) given latitude, day_of_year, hour
 *  Returns altitude angle [deg], azimuth [deg] */
void solar_position(double latitude, int day_of_year, double solar_time_hours,
                    double *altitude_deg, double *azimuth_deg);

/** Compute incident solar radiation on a tilted surface [W/m^2]
 *  using isotropic sky model (Liu & Jordan, 1963) */
double incident_solar_on_surface(double GHI, double DNI, double DHI,
                                 double tilt_deg, double azimuth_deg,
                                 double sun_altitude, double sun_azimuth);

#endif /* BUILDING_MODEL_H */
