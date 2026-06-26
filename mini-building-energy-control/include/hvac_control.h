/**
 * @file hvac_control.h
 * @brief HVAC control systems --- PI/PID loops, VAV control, AHU strategies,
 *        setpoint management, sequencing
 *
 * L1 --- Definitions: PIDController, VAVBox, AHUSystem, ChillerPlant,
 *       SetpointSchedule, Deadband
 * L2 --- Core Concepts: feedback control, cascade control, reset control,
 *       sequencing, staging, anti-windup, bumpless transfer
 * L3 --- Math Structures: discrete-time PID, rate limiter, hysteresis,
 *       lead-lag compensator
 * L4 --- Fundamental Laws: PID tuning rules (Ziegler-Nichols, Cohen-Coon,
 *       lambda tuning), Nyquist stability for HVAC loops
 * L5 --- Algorithms: auto-tuning, relay feedback tuning, gain scheduling,
 *       feedforward compensation, outdoor air reset
 * L6 --- Canonical Systems: VAV AHU, chiller plant, boiler, cooling tower
 *
 * Course alignment:
 *   MIT 6.302 Feedback Systems (HVAC case studies)
 *   Stanford CEE 243 Energy Systems (building HVAC applications)
 *   Berkeley ME 236 Advanced Control (process control for HVAC)
 *   Purdue ME 575 Industrial Control (building automation)
 *   ETH 151-0591 Control I (temperature control case studies)
 *
 * Textbook: ASHRAE Handbook --- HVAC Systems and Equipment (2020)
 *           Seborg, Edgar, Mellichamp, "Process Dynamics and Control" (2016)
 *           Astrom & Hagglund, "PID Controllers: Theory, Design, and Tuning" (1995)
 */

#ifndef HVAC_CONTROL_H
#define HVAC_CONTROL_H

#include "building_model.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* -----------------------------------------------------------------------------
 * L1: Core HVAC control type definitions
 * ----------------------------------------------------------------------------- */

/** PID controller structure with anti-windup */
typedef struct {
    double Kp;                  /**< proportional gain */
    double Ki;                  /**< integral gain [1/s] */
    double Kd;                  /**< derivative gain [s] */
    double Ts;                  /**< sampling time [s] */
    double setpoint;            /**< current setpoint */
    double output_min;          /**< minimum output (saturation) */
    double output_max;          /**< maximum output (saturation) */
    double integral_state;      /**< integrator accumulator */
    double prev_error;          /**< previous error for derivative */
    int    anti_windup_enabled; /**< 1 = anti-windup active */
    double tracking_gain;       /**< back-calculation gain for anti-windup */
} PIDController;

/** Cascade controller: outer loop (temperature) + inner loop (flow) */
typedef struct {
    PIDController outer;        /**< primary (temperature) controller */
    PIDController inner;        /**< secondary (flow/valve) controller */
    double outer_output;        /**< outer loop output (inner setpoint) */
    double inner_output;        /**< final control signal [0-100%] */
} CascadeController;

/** Variable Air Volume (VAV) box controller */
typedef struct {
    int    vav_id;
    double zone_temp_C;         /**< current zone temperature [degC] */
    double airflow_cmd;         /**< commanded airflow [m^3/s] */
    double airflow_min;         /**< minimum airflow [m^3/s] per ASHRAE 62.1 */
    double airflow_max;         /**< maximum airflow (design) [m^3/s] */
    double damper_position;     /**< damper position [0-1] */
    PIDController temp_loop;    /**< temperature control PID */
    PIDController flow_loop;    /**< flow control PID (cascade inner) */
    int    reheat_active;       /**< 1 = reheat coil active */
    double reheat_capacity_W;   /**< reheat coil capacity [W] */
} VAVBox;

/** Air Handling Unit (AHU) system */
typedef struct {
    double supply_air_temp_C;   /**< supply air temperature setpoint [degC] */
    double supply_air_temp_actual_C;
    double return_air_temp_C;
    double mixed_air_temp_C;
    double outdoor_air_frac;    /**< outdoor air fraction [0-1] (economizer) */
    double outdoor_air_min;     /**< minimum outdoor air fraction [0-1] */
    double supply_fan_speed;    /**< supply fan speed [0-1] */
    double return_fan_speed;    /**< return fan speed [0-1] */
    PIDController sat_loop;     /**< supply air temperature control */
    PIDController static_pressure_loop; /**< duct static pressure control */
    int    economizer_active;   /**< 1 = economizer mode */
    int    heating_active;
    int    cooling_active;
} AHUSystem;

/** Chiller plant with multiple chillers and staging logic */
typedef struct {
    int    n_chillers;          /**< number of chillers in plant */
    double *chiller_capacity_kW; /**< capacity of each chiller [kW] */
    int    *chiller_status;     /**< 0=off, 1=on for each chiller */
    double *chiller_COP;        /**< coefficient of performance for each */
    double chilled_water_setpoint_C;
    double chilled_water_return_C;
    double chilled_water_supply_C;
    double condenser_water_temp_C;
    double total_load_kW;
    int    staging_strategy;    /**< 0=sequential, 1=equal-load, 2=optimal */
    PIDController cws_loop;     /**< chilled water supply temp control */
} ChillerPlant;

/** Cooling tower model */
typedef struct {
    double fan_speed;           /**< fan speed [0-1] */
    double design_approach_C;   /**< design approach temperature [K] */
    double design_range_C;      /**< design range temperature [K] */
    double water_flow_rate;     /**< water flow [kg/s] */
    double T_wb;                /**< wet-bulb temperature [degC] */
    double T_cw_in;             /**< condenser water inlet [degC] */
    double T_cw_out;            /**< condenser water outlet [degC] */
} CoolingTower;

/** Setpoint schedule for time-based control */
typedef struct {
    int    n_intervals;          /**< number of schedule intervals */
    double *time_hours;          /**< time points [hours] */
    double *heat_setpoint_C;     /**< heating setpoint at each time */
    double *cool_setpoint_C;     /**< cooling setpoint at each time */
} SetpointSchedule;

/** Deadband with hysteresis for on/off control */
typedef struct {
    double setpoint;
    double deadband;            /**< deadband width [+/-] */
    double hysteresis;          /**< hysteresis gap */
    int    current_state;       /**< 0=off, 1=on */
} DeadbandController;

/* -----------------------------------------------------------------------------
 * L2: PID implementation with anti-windup and bumpless transfer
 * ----------------------------------------------------------------------------- */

/** Initialize a PID controller with given gains and limits */
void pid_init(PIDController *pid, double Kp, double Ki, double Kd,
              double Ts, double out_min, double out_max);

/** PID control update: u(k) = Kp*e(k) + Ki*Ts*sum(e) + Kd/Ts*(e(k)-e(k-1))
 *  With anti-windup back-calculation when saturated
 *  Returns control output */
double pid_update(PIDController *pid, double measurement);

/** Reset PID controller integrator to zero (for bumpless mode change) */
void pid_reset(PIDController *pid);

/** Set PID setpoint with optional bumpless transfer by freezing integrator */
void pid_setpoint(PIDController *pid, double new_setpoint);

/** Configure anti-windup tracking gain */
void pid_anti_windup_config(PIDController *pid, double tracking_gain);

/* -----------------------------------------------------------------------------
 * L3: Cascade and advanced PID structures
 * ----------------------------------------------------------------------------- */

/** Initialize cascade controller */
void cascade_init(CascadeController *csc,
                  double Kp_out, double Ki_out, double Kd_out,
                  double Kp_in, double Ki_in, double Kd_in,
                  double Ts, double out_min, double out_max);

/** Cascade control update: outer loop sets inner setpoint */
double cascade_update(CascadeController *csc, double measurement_outer,
                      double measurement_inner);

/** Feedforward compensation: u_ff = K_ff * disturbance
 *  Combined with feedback PID: u_total = u_pid + u_ff */
double feedforward_compensate(double disturbance, double K_ff,
                              double u_feedback);

/* -----------------------------------------------------------------------------
 * L4: PID tuning rules and stability analysis
 * ----------------------------------------------------------------------------- */

/** Ziegler-Nichols closed-loop tuning (ultimate gain method)
 *  From ultimate gain Ku and period Tu, compute Kp, Ki, Kd
 *  Reference: Ziegler & Nichols (1942), Optimum Settings for Automatic Controllers */
void ziegler_nichols_tuning(double Ku, double Tu,
                            double *Kp_out, double *Ki_out, double *Kd_out);

/** Cohen-Coon open-loop tuning for FOPDT models
 *  Process model: Kp / (tau*s + 1) * exp(-theta*s)
 *  Reference: Cohen & Coon (1953), Theoretical Consideration of
 *             Retarded Control */
void cohen_coon_tuning(double process_gain, double tau, double deadtime,
                        double *Kp, double *Ki, double *Kd);

/** Lambda (IMC) tuning for first-order plus deadtime
 *  Lambda = desired closed-loop time constant
 *  Reference: Chien & Fruehauf (1990), Consider IMC Tuning to Improve Performance */
void lambda_tuning(double process_gain, double tau, double deadtime,
                   double lambda_cl, double *Kp, double *Ki, double *Kd);

/** Relay feedback auto-tuning: estimate ultimate gain and period
 *  Using describing function analysis
 *  Reference: Astrom & Hagglund (1984), Automatic Tuning of Simple Regulators */
void relay_feedback_tuning(double hysteresis, double *process_output,
                            int n_samples, double Ts,
                            double *Ku, double *Tu);

/** Check PID stability margins: gain margin and phase margin
 *  For continuous-time PID: C(s) = Kp + Ki/s + Kd*s
 *  Returns phase margin [deg], phase margin < 30 considered poor */
double pid_phase_margin(double Kp, double Ki, double Kd,
                         double plant_gain, double plant_tau,
                         double plant_deadtime);

/** Compute open-loop crossover frequency for PID + FOPDT plant
 *  |C(jw)*G(jw)| = 1 at gain crossover frequency w_gc
 *  Returns gain crossover frequency [rad/s] */
double gain_crossover_frequency(double Kp, double Ki, double Kd,
                                 double plant_gain, double plant_tau);

/* -----------------------------------------------------------------------------
 * L5: HVAC-specific control algorithms
 * ----------------------------------------------------------------------------- */

/** Outdoor air temperature reset for heating hot water supply setpoint
 *  Colder outdoor temp -> higher hot water temp (and vice versa)
 *  Reference: ASHRAE Guideline 36 High-Performance Sequences */
double outdoor_air_reset(double T_outdoor, double T_out_min, double T_out_max,
                          double T_supply_min, double T_supply_max);

/** Economizer control: determine optimal outdoor air fraction
 *  Compares outdoor and return air enthalpies
 *  Returns optimal outdoor air fraction [0-1] */
double economizer_control(double T_out, double RH_out,
                          double T_return, double RH_return,
                          double T_supply_setpoint,
                          double outdoor_air_min);

/** Supply air temperature reset based on worst-case zone demand
 *  If all zones are cold -> raise SAT; if all warm -> lower SAT
 *  Returns new SAT setpoint [degC] */
double supply_air_temp_reset(const double *zone_temps, const double *zone_setpoints,
                              int n_zones, double sat_min, double sat_max);

/** Duct static pressure reset: reduce pressure until one VAV damper is nearly full open
 *  ASHRAE Guideline 36: trim and respond logic */
double static_pressure_reset(const double *damper_positions, int n_vav,
                              double current_sp, double sp_min, double sp_max);

/** VAV box flow setpoint from temperature error
 *  Heating: reverse acting (T < setpoint -> increase flow)
 *  Cooling: direct acting (T > setpoint -> increase flow)
 *  Returns airflow setpoint [m^3/s] */
double vav_flow_setpoint(double T_zone, double T_setpoint, double deadband,
                          double flow_min, double flow_max, int mode);

/** Chiller staging logic: decide which chillers to operate
 *  Based on current load and chiller efficiency curves
 *  Returns number of chillers that should be on */
int chiller_staging(double total_load_kW, const double *chiller_cap,
                     const double *chiller_COP, int n_chillers);

/** Cooling tower approach temperature model
 *  T_cw_out = T_wb + approach
 *  approach = f(fan_speed, water_flow, load)
 *  Reference: Braun (1989), Effectiveness models for cooling towers */
double cooling_tower_outlet_temp(double T_wb, double T_cw_in,
                                  double water_flow, double fan_speed,
                                  double design_approach);

/** Compute mixed air temperature in AHU
 *  T_mix = outdoor_frac * T_out + (1 - outdoor_frac) * T_return */
double mixed_air_temp(double T_out, double T_return, double outdoor_frac);

/** Heating coil model: outlet temp = inlet temp + capacity / (flow * cp)
 *  Q = mdot * cp * (T_out - T_in)
 *  Returns outlet air temperature [degC] */
double heating_coil_outlet(double T_in, double flow_rate_kg_s,
                            double capacity_W, double efficiency);

/** Cooling coil model with bypass factor
 *  T_out = BF * T_in + (1-BF) * T_coil_surface
 *  where BF = bypass factor [0-1]
 *  Returns outlet air temperature [degC] */
double cooling_coil_outlet(double T_in, double T_coil_surface,
                            double bypass_factor);

/* -----------------------------------------------------------------------------
 * L6: Complete HVAC system simulations
 * ----------------------------------------------------------------------------- */

/** Simulate a VAV AHU system for one time step
 *  Integrates: AHU supply air control, VAV box flow control,
 *  zone temperature dynamics */
void vav_ahu_simulate(AHUSystem *ahu, VAVBox *vavs, int n_vav,
                      BuildingState *zones, const WeatherData *weather,
                      double dt_hours);

/** Compute total HVAC energy consumption [kWh]
 *  Sums: chiller, boiler, fan, pump energy */
double hvac_total_energy(const ChillerPlant *chiller, double boiler_energy,
                          double fan_energy, double pump_energy,
                          double dt_hours);

/** Deadband controller update: on/off with hysteresis
 *  Returns 1=on, 0=off */
int deadband_update(DeadbandController *db, double measurement);

/** Initialize deadband controller */
void deadband_init(DeadbandController *db, double setpoint,
                   double deadband, double hysteresis);

#endif /* HVAC_CONTROL_H */
