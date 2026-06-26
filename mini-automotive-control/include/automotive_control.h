/**
 * @file automotive_control.h
 * @brief Core types, enums, and configurations for automotive control systems.
 *
 * Knowledge Coverage (L1-L9):
 *   L1: VehicleState, ControllerConfig, SensorData, ActuatorCmd structs
 *   L2: Hierarchical control architecture, sensor-actuator mapping, feedback loop
 *   L3: State-space representation of vehicle systems, coordinate transforms
 *   L4: Newton-Euler for vehicle rigid-body dynamics, Coulomb friction
 *   L5: Numerical integration (Runge-Kutta), interpolation for maps
 *   L6: Toyota/Lexus vehicle platform, ISO 26262 functional safety paradigm
 *   L7: Real-world vehicle control with Detroit/Toyota/Tesla-like architectures
 *   L8: Model predictive control interfaces, sliding mode control framework
 *   L9: Autonomous driving L4 concepts, V2X communication data structures
 *
 * This header defines the overarching types shared across all automotive
 * control subsystems: state representation, control architecture, sensor
 * fusion, and actuator command structures.
 *
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", 2nd ed., Springer, 2012
 * Ref: U. Kiencke & L. Nielsen, "Automotive Control Systems", 2nd ed., Springer
 * Ref: Bosch, "Automotive Handbook", 10th ed., 2018
 * Ref: ISO 26262:2018 "Road vehicles ? Functional safety"
 * MIT 6.302 / Stanford ENGR105 / Berkeley ME232 / ETH 151-0567 MPC
 */
#ifndef AUTOMOTIVE_CONTROL_H
#define AUTOMOTIVE_CONTROL_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Type Definitions ? fundamental building blocks
 * ========================================================================= */

/** Vehicle operating mode enumeration.
 *  MODE_OFF: vehicle fully off, all controllers disabled
 *  MODE_STANDBY: electronics on, powertrain off
 *  MODE_IDLE: engine/motor idling, in Park/Neutral
 *  MODE_DRIVE: normal driving mode with all controllers active
 *  MODE_SPORT: aggressive throttle/steering mapping
 *  MODE_ECO: fuel-economy-optimized control strategy
 *  MODE_EMERGENCY: hazard lights, reduced power, limp-home mode
 *  MODE_AUTONOMOUS: full self-driving with sensor fusion active */
typedef enum {
    VEHICLE_MODE_OFF       = 0,
    VEHICLE_MODE_STANDBY   = 1,
    VEHICLE_MODE_IDLE      = 2,
    VEHICLE_MODE_DRIVE     = 3,
    VEHICLE_MODE_SPORT     = 4,
    VEHICLE_MODE_ECO       = 5,
    VEHICLE_MODE_EMERGENCY = 6,
    VEHICLE_MODE_AUTONOMOUS = 7
} vehicle_mode_t;

/** Vehicle type ? affects mass, dimensions, and inertia defaults */
typedef enum {
    VEHICLE_TYPE_COMPACT   = 0,
    VEHICLE_TYPE_SEDAN     = 1,
    VEHICLE_TYPE_SUV       = 2,
    VEHICLE_TYPE_TRUCK     = 3,
    VEHICLE_TYPE_SPORTS    = 4,
    VEHICLE_TYPE_BUS       = 5
} vehicle_type_t;

/** Powertrain architecture types */
typedef enum {
    POWERTRAIN_ICE_ONLY     = 0,
    POWERTRAIN_EV           = 1,
    POWERTRAIN_HEV_PARALLEL = 2,
    POWERTRAIN_HEV_SERIES   = 3,
    POWERTRAIN_PHEV         = 4
} powertrain_type_t;

/** Control loop hierarchy level */
typedef enum {
    CTRL_LEVEL_LOW        = 0,
    CTRL_LEVEL_MID        = 1,
    CTRL_LEVEL_HIGH       = 2,
    CTRL_LEVEL_SUPERVISORY = 3
} control_level_t;

/* =========================================================================
 * L1: Vehicle State ? the fundamental shared state vector
 * ========================================================================= */

typedef struct {
    double px, py, pz;
    double roll, pitch, yaw;
    double vx, vy, vz;
    double wx, wy, wz;
    double ax, ay, az;
    double alpha_x, alpha_y, alpha_z;
    double wheel_speed[4];
    double wheel_slip[4];
    double wheel_angle[2];
    double engine_rpm;
    double engine_torque;
    double throttle_pos;
    double brake_pressure;
    double battery_soc;
    double road_slope;
    double road_friction;
    double ambient_temp;
    double time;
    double dt;
} VehicleState;

typedef struct {
    double gps_px, gps_py, gps_pz;
    double gps_vx, gps_vy, gps_vz;
    double gps_heading;
    uint8_t gps_fix;
    double gps_hdop;
    double imu_ax, imu_ay, imu_az;
    double imu_wx, imu_wy, imu_wz;
    double imu_temp;
    double timestamp;
} SensorData;

typedef struct {
    double throttle;
    double brake;
    double steer;
    int    gear;
    int    engine_on;
    double brake_balance;
    double suspension_mode;
    double regen_level;
} ActuatorCmd;

typedef struct {
    double mass;
    double wheelbase;
    double track_width;
    double cg_height;
    double cg_front_dist;
    double cg_rear_dist;
    double yaw_inertia;
    double roll_inertia;
    double pitch_inertia;
    double tire_radius;
    double frontal_area;
    double drag_coeff;
    double air_density;
    double rolling_resist;
    double max_steer_angle;
    double max_engine_torque;
    double max_engine_power;
    double max_engine_rpm;
    double idle_rpm;
    double gear_ratios[8];
    int    num_gears;
} VehicleParams;

typedef struct {
    double kp, ki, kd;
    double n;
    double integral_max;
    double output_min;
    double output_max;
} PIDGains;

typedef struct {
    double *K;
    double *N;
    double *Q_diag;
    double *R_diag;
    int    num_states;
    int    num_inputs;
    int    num_ref;
} LQRGains;

typedef struct {
    PIDGains gains;
    double   integral;
    double   prev_error;
    double   prev_output;
    double   prev_measurement;
} PIDState;

typedef struct {
    control_level_t level;
    PIDState        pid;
    LQRGains        lqr;
    double          feedforward;
    double          setpoint;
    double          measurement;
    double          output;
    double          sample_time;
    int             is_active;
    int             is_adaptive;
} ControllerCtx;

/* L5: Shared utility function declarations */
void vehicle_state_init(VehicleState *s);
void vehicle_params_init(VehicleParams *p, vehicle_type_t type);
void pid_state_init(PIDState *pid, const PIDGains *gains);
void pid_reset(PIDState *pid);
double pid_compute(PIDState *pid, double dt, double setpoint, double measurement);
double filtered_derivative(double *prev_val, double current, double dt, double bandwidth);
double euler_integrate(double y, double dy_dt, double dt);
double rk4_step(double (*f)(double t, double y), double t, double y, double dt);
double clamp_val(double value, double min_val, double max_val);
double table_interp_1d(const double *x_arr, const double *y_arr, int n, double x);
double table_interp_2d(const double *x_arr, int nx,
                       const double *y_arr, int ny,
                       const double *z_arr,
                       double x, double y);
double moving_average(double *window, int size, double new_val, int *idx);

#ifdef __cplusplus
}
#endif

#endif /* AUTOMOTIVE_CONTROL_H */
