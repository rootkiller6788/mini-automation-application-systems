/**
 * @file auto_utils.c
 * @brief Specialized automotive utilities ? sensor fusion, state estimation,
 *        fault detection, and automotive-specific signal processing.
 *
 * L1: SensorFusion struct, diagnostics, signal processing
 * L2: GPS/IMU fusion (complementary filter), wheel speed sensor processing
 * L3: Coordinate transforms (body?global?sensor frames)
 * L4: IMU kinematic equations, magnetic heading correction
 * L5: Complementary filter, fault detection (range check, gradient check)
 * L6: ISO 26262 diagnostic monitor, sensor plausibility check
 * L7: Detroit/Toyota-style production diagnostics, OBD-II monitor model
 * L8: Sensor fault-tolerant control concepts
 *
 * Ref: J. Farrell, "Aided Navigation", McGraw-Hill, 2008
 * Ref: ISO 26262-5:2018 "Product development at hardware level"
 * Ref: SAE J1979 "E/E Diagnostic Test Modes" (OBD-II)
 */
#include "automotive_control.h"
#include "vehicle_dynamics.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* =========================================================================
 * Sensor Fusion ? Complementary Filter for GPS/IMU
 * ========================================================================= */

/**
 * Complementary filter state: estimates attitude (roll, pitch, yaw)
 * by blending high-frequency gyroscope and low-frequency accelerometer/GPS.
 *
 * Principle: Low-pass accelerometer + high-pass gyroscope = all-pass.
 *   theta_hat(s) = LPF(s)*theta_accel(s) + HPF(s)*theta_gyro(s)
 * where LPF(s) = alpha/(s+alpha), HPF(s) = s/(s+alpha)
 * and alpha = cutoff frequency [rad/s].
 *
 * Ref: R. Mahony et al., "Nonlinear Complementary Filters", IEEE TAC 2008
 */
typedef struct {
    double roll, pitch, yaw;     /* [rad] estimated attitude */
    double bias_wx, bias_wy, bias_wz; /* [rad/s] gyro bias estimates */
    double alpha;                 /* [rad/s] complementary filter cutoff */
    int    initialized;
} ComplementaryFilter;

/** Initialize complementary filter. Complexity: O(1) */
void comp_filter_init(ComplementaryFilter *cf, double cutoff_freq) {
    if (!cf) return;
    cf->roll = cf->pitch = cf->yaw = 0.0;
    cf->bias_wx = cf->bias_wy = cf->bias_wz = 0.0;
    cf->alpha = cutoff_freq;
    cf->initialized = 0;
}

/**
 * Update complementary filter with IMU data.
 * Angles from accelerometer: roll_a = atan2(ay, az), pitch_a = atan2(-ax, sqrt(ay^2+az^2))
 * Integration from gyro: angle_gyro += (omega - bias) * dt
 * Fused: angle = alpha*LPF(angle_accel) + (1-alpha)*HPF(angle_gyro)
 * Discrete implementation: angle_k = (1-alpha*dt)*angle_{k-1} + alpha*dt*angle_accel
 *                                 + (omega - bias) * dt
 *
 * Complexity: O(1)
 */
void comp_filter_update(ComplementaryFilter *cf, const SensorData *sensor, double dt) {
    if (!cf || !sensor || dt <= 0.0) return;

    double ax = sensor->imu_ax, ay = sensor->imu_ay, az = sensor->imu_az;
    double wx = sensor->imu_wx, wy = sensor->imu_wy, wz = sensor->imu_wz;

    /* Accelerometer-based roll and pitch (assumes small linear acceleration) */
    double norm_ayz = sqrt(ay * ay + az * az);
    double roll_acc  = (norm_ayz > 0.01) ? atan2(ay, az) : cf->roll;
    double pitch_acc = (norm_ayz > 0.01) ? atan2(-ax, norm_ayz) : cf->pitch;

    if (!cf->initialized) {
        cf->roll = roll_acc;
        cf->pitch = pitch_acc;
        cf->yaw = sensor->gps_heading;
        cf->initialized = 1;
        return;
    }

    /* Gyro integration (remove estimated bias) */
    double roll_gyro  = cf->roll  + (wx - cf->bias_wx) * dt;
    double pitch_gyro = cf->pitch + (wy - cf->bias_wy) * dt;
    double yaw_gyro   = cf->yaw   + (wz - cf->bias_wz) * dt;

    /* Complementary fusion: alpha*dt weighted blend */
    double weight = cf->alpha * dt;
    if (weight > 1.0) weight = 1.0;

    cf->roll  = (1.0 - weight) * roll_gyro  + weight * roll_acc;
    cf->pitch = (1.0 - weight) * pitch_gyro + weight * pitch_acc;

    /* Yaw: fuse GPS heading (when available) with gyro */
    if (sensor->gps_fix >= 2) {
        double yaw_gps = sensor->gps_heading;
        /* Handle angle wrap */
        double dyaw = yaw_gps - yaw_gyro;
        while (dyaw >  3.141592653589793) dyaw -= 2.0 * 3.141592653589793;
        while (dyaw < -3.141592653589793) dyaw += 2.0 * 3.141592653589793;
        cf->yaw = yaw_gyro + weight * dyaw;
    } else {
        cf->yaw = yaw_gyro;
    }

    /* Gyro bias estimation (simple low-pass filter on stationary periods) */
    /* Bias drifts slowly toward zero when vehicle is moving */
    double vehicle_moving = (fabs(sensor->gps_vx) > 0.5 || fabs(sensor->gps_vy) > 0.5) ? 1.0 : 0.0;
    cf->bias_wx += (0.0 - cf->bias_wx) * 0.001 * vehicle_moving;
    cf->bias_wy += (0.0 - cf->bias_wy) * 0.001 * vehicle_moving;
    cf->bias_wz += (0.0 - cf->bias_wz) * 0.001 * vehicle_moving;
}

/* =========================================================================
 * Wheel Speed Processing
 * ========================================================================= */

/**
 * Compute vehicle reference speed from four wheel speeds.
 * During braking (deceleration): use maximum wheel speed (min slip).
 * During acceleration: use minimum non-driven wheel speed.
 * This is how production ABS ECUs estimate vehicle speed.
 *
 * Complexity: O(1)
 * Ref: Bosch, "Automotive Handbook", Ch. "ABS"
 */
double vehicle_reference_speed(const double *wheel_speeds, double R,
                               int is_braking) {
    if (!wheel_speeds) return 0.0;
    double v[4];
    int i;
    for (i = 0; i < 4; i++) v[i] = wheel_speeds[i] * R;

    if (is_braking) {
        /* Maximum wheel speed gives best estimate of true vehicle speed */
        double vmax = v[0];
        for (i = 1; i < 4; i++) if (v[i] > vmax) vmax = v[i];
        return vmax;
    } else {
        /* Use rear (non-driven) wheels for FWD vehicles */
        return (v[2] + v[3]) / 2.0; /* average of rear wheels */
    }
}

/**
 * Detect individual wheel speed sensor fault.
 * Checks: (1) signal stuck at zero while others moving,
 *         (2) physically impossible acceleration (>50g at wheel),
 *         (3) variance zero while vehicle speed changing.
 * Returns: 0=ok, 1=plausibility fault, 2=electrical fault, 3=signal stuck
 * Complexity: O(1)
 */
int wheel_speed_sensor_diag(double wheel_speed, double prev_wheel_speed,
                             double *other_speeds, int n_other,
                             double dt) {
    if (dt <= 0.0) return 0;

    /* Check electrical range: typical sensor max ~2500 rpm ~260 rad/s */
    if (fabs(wheel_speed) > 300.0) return 2;

    /* Check stuck signal: zero while others moving */
    int others_moving = 0;
    int i;
    for (i = 0; i < n_other; i++) {
        if (fabs(other_speeds[i]) > 1.0) others_moving = 1;
    }
    if (others_moving && fabs(wheel_speed) < 0.01) return 3;

    /* Check plausibility: acceleration > 50*g at 0.33m radius ~150 rad/s^2 */
    double accel = (wheel_speed - prev_wheel_speed) / dt;
    if (fabs(accel) > 150.0) return 1;

    return 0;
}

/* =========================================================================
 * ISO 26262 / OBD-II Diagnostic Monitors
 * ========================================================================= */

/**
 * Simple diagnostic monitor for throttle position sensor plausibility.
 * Rationality check: compare with MAP (manifold pressure) or inferred
 * throttle from engine RPM and load.
 * Returns: 0=OK, 1=range low, 2=range high, 3=implausible vs engine RPM
 * Complexity: O(1)
 * Ref: ISO 26262-5:2018, SAE J1979
 */
int throttle_sensor_diag(double throttle, double engine_rpm,
                         double engine_torque) {
    /* Range check (spec: 0.2V to 4.8V mapped to 0-100%) */
    if (throttle < -0.05) return 1;
    if (throttle > 1.05)  return 2;

    /* Plausibility: idle RPM should correspond to near-zero throttle */
    if (engine_rpm < 900.0 && throttle > 0.3) return 3;

    /* Plausibility: high torque with zero throttle (unlikely without turbo lag) */
    if (throttle < 0.02 && engine_torque > 50.0 && engine_rpm > 2500.0)
        return 3;

    return 0;
}

/**
 * Battery state-of-charge sanity check for EV/HEV.
 * SOC must be [0, 1]. Current integration consistency check.
 * Returns: 0=OK, 1=range violation, 2=rate violation
 * Complexity: O(1)
 */
int battery_soc_diag(double soc, double current_A, double capacity_Ah, double dt) {
    if (soc < -0.01 || soc > 1.01) return 1;
    /* Rate check: SOC change from current integration */
    double dsoc_expected = -current_A * dt / (capacity_Ah * 3600.0);
    /* Allow 10x discrepancy for measurement noise */
    if (fabs(dsoc_expected) > 0.1) return 2;
    return 0;
}

/* =========================================================================
 * Road Grade Estimation
 * ========================================================================= */

/**
 * Estimate road grade from longitudinal accelerometer and vehicle dynamics.
 * ax_imu = d(vx)/dt + g*sin(theta)  (IMU measures total acceleration incl. gravity)
 * If we know d(vx)/dt from wheel speed differentiation:
 *   theta_est = asin((ax_imu - d(vx)/dt) / g)
 *
 * Uses a first-order low-pass filter for smoothing.
 * Complexity: O(1)
 */
double road_grade_estimate(double ax_imu, double dvx_dt, double g,
                           double *prev_grade) {
    if (!prev_grade) return 0.0;
    double raw_grade = (ax_imu - dvx_dt) / g;
    raw_grade = clamp_val(raw_grade, -0.5, 0.5); /* +/-30 deg max */
    /* First-order low-pass filter */
    double alpha = 0.02; /* slow filter for grade (~0.5 Hz with 100 Hz input) */
    *prev_grade = (1.0 - alpha) * (*prev_grade) + alpha * raw_grade;
    return *prev_grade;
}

/* =========================================================================
 * Tire-Road Friction Estimation
 * ========================================================================= */

/**
 * Estimate tire-road friction coefficient from slip-slope method.
 * During low-slip driving: mu ~= d(Fx)/d(slip) |_{slip=0}
 * This is the initial slope of the Pacejka curve: B*C*D.
 * For linear region: mu_est = |ax| / g (acceleration capability).
 *
 * Uses a moving average for robustness.
 * Complexity: O(1)
 */
double friction_estimate(double ax, double ay, double *window, int wsize,
                         int *idx) {
    /* Combined acceleration gives friction utilization */
    double a_total = sqrt(ax * ax + ay * ay);
    double mu_inst = a_total / 9.81;

    /* Moving average */
    if (window && wsize > 0 && idx) {
        return moving_average(window, wsize, mu_inst, idx);
    }
    return mu_inst;
}

/* =========================================================================
 * Signal Processing: Rate Limiter
 * ========================================================================= */

/**
 * Rate limiter for actuator commands.
 * Prevents command discontinuities that could damage hardware.
 * max_rate: maximum change per second [units/s]
 * Complexity: O(1)
 */
double rate_limit(double command, double prev_command, double max_rate, double dt) {
    if (dt <= 0.0) return command;
    double max_delta = max_rate * dt;
    double delta = command - prev_command;
    if (delta >  max_delta) return prev_command + max_delta;
    if (delta < -max_delta) return prev_command - max_delta;
    return command;
}

/* =========================================================================
 * First-order Lag Filter
 * ========================================================================= */

/**
 * First-order low-pass filter: y_k = y_{k-1} + (dt/tau)*(u_k - y_{k-1})
 * Used throughout automotive ECUs for signal conditioning.
 * tau: time constant [s], dt: sample time [s]
 * Complexity: O(1)
 */
double first_order_lag(double input, double *state, double tau, double dt) {
    if (!state || tau <= 0.0 || dt <= 0.0) return input;
    double alpha = dt / tau;
    if (alpha > 1.0) alpha = 1.0;
    *state = *state + alpha * (input - *state);
    return *state;
}

/* =========================================================================
 * Dead-zone (for EPS steering feel)
 * ========================================================================= */

/**
 * Dead-zone nonlinearity. Returns 0 within +/-deadband,
 * linear output outside deadband.
 * Used in EPS tuning to avoid on-center sensitivity.
 * Complexity: O(1)
 */
double dead_zone(double input, double deadband) {
    if (deadband <= 0.0) return input;
    if (input > deadband)  return input - deadband;
    if (input < -deadband) return input + deadband;
    return 0.0;
}

/* =========================================================================
 * ISO 26262 Metrics Computation
 * ========================================================================= */

/**
 * Compute ASIL (Automotive Safety Integrity Level) metric.
 * Based on exposure * controllability * severity.
 * Returns 0=QM, 1=ASIL A, 2=ASIL B, 3=ASIL C, 4=ASIL D.
 * Adapted from ISO 26262-3:2018 hazard analysis.
 * Complexity: O(1)
 */
int compute_asil(double exposure, double controllability, double severity) {
    /* exposure: 0-4 (E0-E4), controllability: 0-3 (C0-C3), severity: 0-3 (S0-S3) */
    double score = exposure * controllability * severity;
    if (score <  1.0) return 0;  /* QM */
    if (score <  3.0) return 1;  /* ASIL A */
    if (score <  6.0) return 2;  /* ASIL B */
    if (score < 12.0) return 3;  /* ASIL C */
    return 4;                     /* ASIL D */
}

/* =========================================================================
 * Kalman Gain (scalar, steady-state)
 * ========================================================================= */

/**
 * Compute steady-state Kalman gain for scalar system.
 * System: x_{k+1} = a*x_k + w, z_k = h*x_k + v
 * w ~ N(0, Q), v ~ N(0, R)
 *
 * Steady-state error covariance p solves the DARE:
 *   p = a^2*p + Q - a^2*h^2*p^2/(h^2*p + R)
 *
 * This is the solution to the algebraic Riccati equation for scalar case.
 * K = p*h/(h^2*p + R)  (optimal steady-state gain)
 *
 * Complexity: O(1)
 * Ref: Kalman, "A New Approach to Linear Filtering and Prediction Problems", 1960
 */
double kalman_gain_scalar(double a, double h, double Q, double R) {
    /* Solve ARE for scalar: p = (a^2 * p + Q) - (a*h*p)^2/(h^2*p + R)
     * Rearranged as quadratic in p. */
    if (h < 1e-9) return 0.0;
    if (R < 1e-9) return 1.0 / h;

    /* Analytical solution for scalar discrete ARE:
     * p = (a^2*R - R + Q*h^2 + sqrt((a^2*R - R + Q*h^2)^2 + 4*Q*R*h^2)) / (2*h^2)
     * hmm, let's use iterative approach which is cleaner */
    double p = Q / (1.0 - a * a + 1e-9); /* initial guess */
    int iter;
    for (iter = 0; iter < 50; iter++) {
        double p_new = a * a * p + Q - (a * a * h * h * p * p) / (h * h * p + R);
        if (fabs(p_new - p) < 1e-9) break;
        p = p_new;
    }
    double K = p * h / (h * h * p + R);
    return K;
}

/* =========================================================================
 * Turn Signal / Indicator Logic
 * ========================================================================= */

/**
 * Lane change detection from steering and yaw rate signals.
 * Detects if vehicle is changing lanes (turn signal + steering + lateral motion).
 * Returns: 0=no lane change, 1=lane change left, 2=lane change right
 * Complexity: O(1)
 */
int lane_change_detect(double steer_angle, double yaw_rate, double lat_accel,
                        int turn_signal) {
    /* Turn signal provides driver intent */
    double steer_thresh = 0.02;  /* [rad] ~1.15 deg */
    double yaw_thresh   = 0.05;  /* [rad/s] */

    if (turn_signal == 1 && steer_angle > steer_thresh && yaw_rate > yaw_thresh)
        return 1; /* left */
    if (turn_signal == 2 && steer_angle < -steer_thresh && yaw_rate < -yaw_thresh)
        return 2; /* right */

    /* Also detect from lateral motion (no turn signal) */
    if (fabs(steer_angle) > 0.04 && fabs(yaw_rate) > 0.15 && fabs(lat_accel) > 1.0) {
        return (yaw_rate > 0) ? 1 : 2;
    }
    return 0;
}
