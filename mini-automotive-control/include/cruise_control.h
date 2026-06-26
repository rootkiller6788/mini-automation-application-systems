/**
 * @file cruise_control.h
 * @brief Cruise control and adaptive cruise control (ACC).
 *
 * L1: CruiseController, ACCController, HeadwayPolicy structs
 * L2: Speed regulation feedback, headway control, stop-and-go logic
 * L3: Longitudinal vehicle dynamics state-space, relative kinematics
 * L4: Constant time-gap policy, string stability condition
 * L5: PID cruise, ACC with mode switching (speed/headway), Kalman tracking
 * L6: Highway cruise canonical problem, ISO 15622:2018 ACC standard
 *
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 5, Springer 2012
 * Ref: ISO 15622:2018 "Intelligent transport systems ? Adaptive Cruise Control systems"
 * Ref: P. Ioannou & C. Chien, "Autonomous Intelligent Cruise Control", IEEE TVT 1993
 * MIT 6.302 / Stanford ENGR105 / Berkeley ME232
 */
#ifndef CRUISE_CONTROL_H
#define CRUISE_CONTROL_H

#include "automotive_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L6: Standard Cruise Control (speed regulation)
 * ========================================================================= */

/**
 * Standard cruise controller.
 * Maintains desired vehicle speed on highways using PID control
 * with feedforward compensation for road grade and drag.
 *
 * Control law:
 *   throttle_cmd = PID(speed_error) + FF_grade + FF_drag
 * where:
 *   FF_grade = m*g*sin(theta) / (gear_ratio * engine_torque_max)
 *   FF_drag  = 0.5*rho*Cd*A*v^2 / (gear_ratio * engine_torque_max)
 *
 * Anti-windup: clamp integrator when throttle saturated at 0 or 1.
 */
typedef struct {
    PIDState pid;
    double   mass;              /* [kg] vehicle mass */
    double   gear_ratio_total;  /* gear * final_drive */
    double   tire_radius;       /* [m] */
    double   max_torque;        /* [Nm] for feedforward normalization */
    double   drag_coeff;        /* for feedforward */
    double   frontal_area;      /* [m^2] */
    int      is_active;         /* cruise enabled */
} CruiseController;

/** Initialize cruise controller. Complexity: O(1) */
void cruise_init(CruiseController *cc, const VehicleParams *vp,
                 const PIDGains *gains, double gear_ratio);

/**
 * Compute cruise control throttle command.
 * Returns throttle position [0, 1].
 * dt: control cycle time [s]
 * Complexity: O(1)
 */
double cruise_compute(CruiseController *cc, double dt, double setpoint_speed,
                      double current_speed, double road_slope);

/* =========================================================================
 * L6/L8: Adaptive Cruise Control (ACC)
 * ========================================================================= */

/**
 * ACC operating modes.
 * SPEED_CONTROL: no lead vehicle, maintain set speed (like standard cruise)
 * HEADWAY_CONTROL: following lead vehicle at desired time gap
 * APPROACH: closing gap to lead vehicle, transitioning to headway control
 */
typedef enum {
    ACC_MODE_SPEED    = 0,
    ACC_MODE_HEADWAY  = 1,
    ACC_MODE_APPROACH = 2
} acc_mode_t;

/**
 * Headway policy for ACC.
 *
 * Constant time-gap policy (most common):
 *   d_desired = t_gap * v_ego + d_standstill
 * where t_gap [s] is the time headway (1.0-2.0 s typical),
 * d_standstill [m] is the minimum gap at standstill (2-5 m).
 *
 * String stability condition for constant time-gap:
 *   t_gap >= 2*tau  (where tau = powertrain time constant)
 * ensures disturbances do not amplify downstream.
 *
 * Ref: Rajamani Ch. 5.3, Ioannou & Chien 1993
 */
typedef struct {
    double t_gap;          /* [s] desired time headway (1.0-2.5 s) */
    double d_standstill;   /* [m] minimum gap at v=0 */
    double max_gap;        /* [m] maximum gap before switching to speed mode */
    double min_gap;        /* [m] minimum gap before hard braking */
} HeadwayPolicy;

/**
 * ACC controller with mode switching.
 * Uses a control mixing strategy:
 *   In SPEED mode: throttle = PID_v(speed_error)
 *   In HEADWAY mode: throttle = PID_d(distance_error) + FF_speed
 *   In APPROACH mode: blend between the two
 *
 * Brake intervention when deceleration demand exceeds engine braking.
 */
typedef struct {
    acc_mode_t    mode;
    CruiseController cruise_pid;    /* speed control PID */
    PIDState      headway_pid;      /* headway distance PID */
    HeadwayPolicy policy;
    double        lead_speed;       /* [m/s] lead vehicle speed */
    double        lead_distance;    /* [m] measured range */
    double        rel_speed;        /* [m/s] v_lead - v_ego (<0 = closing) */
    double        accel_cmd;        /* [m/s^2] computed acceleration command */
    double        brake_cmd;        /* [0,1] brake command when decel needed */
    double        max_accel;        /* [m/s^2] comfort acceleration limit */
    double        max_decel;        /* [m/s^2] comfort deceleration limit */
    double        set_speed;        /* [m/s] driver-set cruise speed */
} ACCController;

/** Initialize ACC controller. Complexity: O(1) */
void acc_init(ACCController *acc, const VehicleParams *vp,
              const PIDGains *speed_gains, const PIDGains *headway_gains,
              double t_gap);

/**
 * Process radar/lidar measurement of lead vehicle.
 * lead_dist: measured range [m], lead_vel: lead vehicle speed [m/s]
 * Complexity: O(1)
 */
void acc_update_lead(ACCController *acc, double lead_dist, double lead_vel);

/**
 * Run one ACC control cycle.
 * Determines operating mode, computes throttle and brake commands.
 * dt: control cycle time [s]
 * Complexity: O(1)
 */
void acc_compute(ACCController *acc, double dt, double ego_speed,
                 double *throttle_out, double *brake_out);

/**
 * Compute desired headway distance from current speed.
 * d_des = t_gap * v_ego + d_standstill
 * Complexity: O(1)
 */
double headway_distance(const HeadwayPolicy *hp, double ego_speed);

/**
 * String stability check for ACC.
 * Returns 1 if constant time-gap policy is string-stable
 * (disturbances do not amplify downstream).
 * Condition: t_gap >= 2 * tau_powertrain
 * Complexity: O(1)
 * Ref: Rajamani Ch. 5.3.2
 */
int acc_string_stable(double t_gap, double tau_powertrain);

/* =========================================================================
 * L5: Speed Limiter and Stop-and-Go
 * ========================================================================= */

/**
 * Speed limiter (manual).
 * Driver sets a maximum speed; throttle is automatically reduced
 * when approaching the limit but driver maintains manual control.
 */
typedef struct {
    double limit_speed;    /* [m/s] maximum allowed speed */
    double warning_margin; /* [m/s] margin before throttle reduction */
    int    is_active;
} SpeedLimiter;

/** Initialize speed limiter. Complexity: O(1) */
void speed_limiter_init(SpeedLimiter *sl, double limit_mps);

/**
 * Compute speed limiter throttle override.
 * Returns 1.0 (no limit) when speed is below limit,
 * ramps down to 0.0 as speed approaches/exceeds limit.
 * Complexity: O(1)
 */
double speed_limiter_throttle(const SpeedLimiter *sl, double current_speed,
                              double driver_throttle);

/**
 * Stop-and-Go function for ACC in traffic jams.
 * Manages complete stops and automatic resumption when lead vehicle moves.
 * Implements a finite state machine: STOPPED, HOLDING, RESUMING, FOLLOWING.
 */
typedef enum {
    SG_STOPPED   = 0,
    SG_HOLDING   = 1,
    SG_RESUMING  = 2,
    SG_FOLLOWING = 3
} stopgo_state_t;

typedef struct {
    stopgo_state_t state;
    double hold_time;        /* [s] time spent holding at standstill */
    double resume_threshold; /* [s] lead vehicle must be moving this long to resume */
    double min_creep_speed;  /* [m/s] minimum speed for creep */
    int    driver_ack;       /* driver acknowledge required for resume? */
} StopAndGo;

/** Initialize stop-and-go controller. Complexity: O(1) */
void stopgo_init(StopAndGo *sg);

/**
 * Compute stop-and-go state transition.
 * ego_speed: current speed, lead_speed: lead vehicle speed
 * dt: time step [s]
 * Returns: acceleration command [m/s^2]
 * Complexity: O(1)
 */
double stopgo_compute(StopAndGo *sg, double ego_speed, double lead_speed,
                      double lead_distance, double dt);

/* =========================================================================
 * L5: Longitudinal Vehicle Model for Cruise/ACC
 * ========================================================================= */

/**
 * Simplified longitudinal dynamics for cruise control design.
 * State: [position_x, velocity_v]^T
 * Input: acceleration_cmd (or throttle/brake after powertrain mapping)
 *
 * dx/dt = v
 * dv/dt = (F_tractive - F_drag - F_roll - F_grade) / m
 *
 * where F_tractive = engine_torque * gear_ratio / tire_radius
 *
 * Ref: Rajamani Eq. 2.1-2.4
 */
typedef struct {
    double mass;
    double drag_factor;       /* 0.5 * rho * Cd * A */
    double roll_factor;       /* Cr * m * g */
    double powertrain_gain;   /* gear_ratio / tire_radius */
    double powertrain_tau;    /* [s] first-order time constant */
} LongDynamics;

/** Initialize longitudinal dynamics. Complexity: O(1) */
void long_dynamics_init(LongDynamics *ld, const VehicleParams *vp,
                        double gear_ratio);

/**
 * Compute longitudinal acceleration given throttle and current state.
 * Includes first-order powertrain lag.
 * Complexity: O(1)
 */
double long_acceleration(const LongDynamics *ld, double throttle,
                         double speed, double road_slope);

/**
 * Equilibrium throttle for given speed on flat road.
 * FF_throttle = (F_drag(v) + F_roll) / (max_engine_torque * powertrain_gain)
 * Complexity: O(1)
 */
double equilibrium_throttle(const LongDynamics *ld, double speed,
                            double max_torque);

#ifdef __cplusplus
}
#endif

#endif /* CRUISE_CONTROL_H */
