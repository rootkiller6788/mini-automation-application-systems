/**
 * @file brake_steer_control.h
 * @brief Braking and steering control ? ABS, ESC, EPS, AFS, brake distribution.
 *
 * L1: ABSState, ESCController, SteeringModel, BrakeSystem structs
 * L2: Anti-lock braking principle, electronic stability control logic,
 *     steering assist, brake force distribution
 * L3: Slip-based wheel dynamics, yaw moment control state-space
 * L4: Coulomb friction circle, optimal slip ratio (~0.15-0.20),
 *     Ackermann steering geometry
 * L5: Bang-bang/sliding mode ABS, rule-based ESC, PID-based steering
 * L6: ABS on low-mu surfaces, ESC fishhook test, steering self-centering
 *
 * Ref: Bosch, "Automotive Handbook", 10th ed., Ch. "Driving Safety Systems"
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 8, 10
 * Ref: ISO 26262:2018 Functional Safety / ISO 26262-6:2018 software
 * MIT 6.302 / Stanford ENGR105 / Caltech CDS 212 Robust
 */
#ifndef BRAKE_STEER_CONTROL_H
#define BRAKE_STEER_CONTROL_H

#include "automotive_control.h"
#include "vehicle_dynamics.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: ABS (Anti-lock Braking System) State Machine
 * ========================================================================= */

/**
 * ABS controller state machine.
 * RELEASED: no brake intervention, normal braking
 * PRESSURE_HOLD: wheel locking detected, hold pressure constant
 * PRESSURE_DECREASE: release pressure to restore wheel rotation
 * PRESSURE_INCREASE: slowly reapply pressure after wheel recovers
 *
 * ABS cycle: INCREASE ? HOLD ? DECREASE ? HOLD ? INCREASE ...
 * Typical cycle frequency: 5-15 Hz (hydraulic actuation limit).
 * Ref: Bosch, "Automotive Handbook", Ch. "ABS"
 */
typedef enum {
    ABS_STATE_RELEASED  = 0,
    ABS_STATE_HOLD      = 1,
    ABS_STATE_DECREASE  = 2,
    ABS_STATE_INCREASE  = 3
} abs_state_t;

/**
 * Per-wheel ABS state.
 * Tracks slip ratio, wheel acceleration, pressure, and state machine.
 */
typedef struct {
    abs_state_t state;
    double slip_ratio;           /* current estimated slip */
    double wheel_accel;          /* [rad/s^2] wheel angular acceleration */
    double brake_pressure;       /* [bar] current pressure */
    double slip_threshold;       /* activation threshold (~0.15-0.20) */
    double wheel_accel_threshold;/* [rad/s^2] deceleration threshold for lockup */
    double pressure_inc_rate;    /* [bar/s] pressure increase ramp */
    double pressure_dec_rate;    /* [bar/s] pressure decrease ramp */
    double time_in_state;        /* [s] time spent in current state */
    int    cycle_count;          /* number of pressure cycles */
} ABSWheel;

/**
 * Full ABS controller managing all four wheels independently.
 * "Select-low" strategy on each axle: both wheels respond to
 * the wheel with lower friction (worse case).
 */
typedef struct {
    ABSWheel wheels[4];          /* FL=0, FR=1, RL=2, RR=3 */
    double   master_pressure;    /* [bar] driver-requested brake pressure */
    double   max_pressure;       /* [bar] system limit (~200 bar) */
    int      is_active;          /* ABS intervention active? */
    double   vehicle_speed;      /* [m/s] reference vehicle speed for slip calc */
} ABSController;

/** Initialize ABS controller. Complexity: O(1) */
void abs_init(ABSController *abs);

/**
 * Run one ABS control cycle.
 * For each wheel, estimate slip, update state machine, and output
 * the regulated brake pressure.
 * dt: control cycle time [s]
 * Complexity: O(1) ? constant work per wheel
 */
void abs_update(ABSController *abs, const double *wheel_speeds,
                double vehicle_speed, double driver_pressure, double dt,
                double *pressure_out);

/* =========================================================================
 * L2: ESC (Electronic Stability Control)
 * ========================================================================= */

/**
 * Electronic Stability Control (ESC).
 * Compares driver-intended yaw rate (from steering angle and speed)
 * with measured yaw rate. If vehicle understeers or oversteers,
 * ESC applies differential braking to create corrective yaw moment.
 *
 * Yaw moment control law:
 *   Delta_Mz = Kp * e_yaw + Kd * d(e_yaw)/dt
 * where e_yaw = wz_desired - wz_measured
 *
 * Ref: Rajamani Ch. 8, "Electronic Stability Control"
 * Ref: van Zanten et al., "VDC, The Vehicle Dynamics Control System of Bosch", SAE 950759
 */
typedef struct {
    /* Reference model parameters */
    double lf, lr;             /* [m] CG-to-axle distances */
    double m;                  /* [kg] vehicle mass */
    double Cf, Cr;             /* [N/rad] cornering stiffness */
    double Vx;                 /* [m/s] current longitudinal speed */

    /* Controller parameters */
    PIDGains yaw_rate_pid;     /* yaw rate tracking PID */
    PIDState yaw_pid_state;

    /* Detection thresholds */
    double understeer_threshold; /* [rad/s] yaw rate error for US detection */
    double oversteer_threshold;  /* [rad/s] yaw rate error for OS detection */
    double sideslip_limit;       /* [rad] max allowable sideslip angle */

    /* Outputs */
    double corrective_yaw_moment; /* [Nm] desired additional yaw moment */
    double brake_delta[4];        /* [bar] differential brake pressure per wheel */
    int    esc_active;            /* ESC intervention flag */
} ESCController;

/** Initialize ESC controller. Complexity: O(1) */
void esc_init(ESCController *esc, const VehicleParams *vp);

/**
 * Compute desired yaw rate from driver steering input
 * using the linear bicycle model steady-state gain.
 * wz_des = Vx * delta / (lf + lr + Kus*Vx^2/g)
 * Limited by tire friction: |wz_des| <= mu*g/Vx
 * Complexity: O(1)
 */
double esc_desired_yaw_rate(const ESCController *esc, double steer_angle,
                            double Vx, double mu);

/**
 * Run one ESC control cycle.
 * Computes desired yaw rate, error, and corrective yaw moment.
 * Allocates braking force to individual wheels via differential braking.
 * Complexity: O(1)
 */
void esc_update(ESCController *esc, double steer_angle, double measured_wz,
                double Vx, double mu, double dt);

/* =========================================================================
 * L2: Steering Control ? EPS (Electric Power Steering) and AFS (Active Front Steering)
 * ========================================================================= */

/**
 * Steering system model including EPS assist and AFS overlay.
 * EPS: electric motor provides variable assist torque proportional to
 *      driver steering torque. Reduces effort at low speed, adds feel at high speed.
 * AFS: superimposes an additional steer angle on driver input for
 *      stability (variable gear ratio) or autonomous steering.
 * Ref: Rajamani Ch. 10, "Steering Control for Automated Lane Keeping"
 */
typedef struct {
    double steer_ratio;          /* steering wheel angle / road wheel angle */
    double assist_gain_low;      /* EPS motor gain at low speed [Nm/Nm] */
    double assist_gain_high;     /* EPS motor gain at high speed [Nm/Nm] */
    double speed_threshold;      /* [m/s] transition speed for assist curve */
    double max_assist_torque;    /* [Nm] saturation limit */
    double active_steer_angle;   /* [rad] AFS overlay angle */
    double active_steer_max;     /* [rad] AFS authority limit */
    PIDGains steer_pid;          /* position PID for active steering */
    PIDState steer_pid_state;
    double damping_coeff;        /* steering column damping [Nm/(rad/s)] */
    double friction_torque;      /* [Nm] Coulomb friction in steering */
} SteeringModel;

/** Initialize steering model. Complexity: O(1) */
void steering_init(SteeringModel *steer, const VehicleParams *vp);

/**
 * Compute EPS assist torque as function of driver torque and vehicle speed.
 * Low speed: high assist (parking), high speed: low assist (highway feel).
 * Complexity: O(1)
 */
double eps_assist_torque(const SteeringModel *steer, double driver_torque,
                         double vehicle_speed);

/**
 * Compute total road wheel angle from driver input and AFS overlay.
 * delta_road = (theta_sw / steer_ratio) + delta_afs
 * with saturation and rate limiting.
 * Complexity: O(1)
 */
double steering_road_wheel_angle(const SteeringModel *steer,
                                 double steering_wheel_angle, double dt);

/* =========================================================================
 * L4: Brake Force Distribution
 * ========================================================================= */

/**
 * Brake force distribution between front and rear axles.
 * Ideal distribution follows the "ideal braking curve":
 *   F_bf / F_br = (lr + h*mu) / (lf - h*mu)
 * where h = CG height
 *
 * ECE R13 regulation mandates minimum rear braking to prevent
 * rear-wheel lockup before front.
 * Ref: Bosch Handbook, Ch. "Brake Systems"
 */
typedef struct {
    double ideal_balance;     /* front/rear split ratio (typically 0.6-0.8) */
    double ece_lower_bound;   /* ECE R13 minimum rear adhesion curve */
    double cg_height;         /* [m] CG height */
    double wheelbase;         /* [m] L = lf + lr */
    double lf, lr;            /* [m] CG-to-axle distances */
} BrakeDistribution;

/** Initialize brake distribution model. Complexity: O(1) */
void brake_distribution_init(BrakeDistribution *bd, const VehicleParams *vp);

/**
 * Compute front and rear brake pressures from master cylinder pressure.
 * Applies proportioning valve logic and ECE R13 compliance.
 * Complexity: O(1)
 */
void brake_distribution_apply(const BrakeDistribution *bd,
                              double master_pressure, double decel,
                              double *p_front, double *p_rear);

/**
 * Compute ideal front-to-rear brake force ratio for given deceleration.
 * Handles the case a = 0 (no division by zero).
 * Complexity: O(1)
 */
double ideal_brake_balance(double lf, double lr, double cg_height,
                           double decel, double g);

#ifdef __cplusplus
}
#endif

#endif /* BRAKE_STEER_CONTROL_H */
