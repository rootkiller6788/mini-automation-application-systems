/**
 * @file cruise_control.c
 * @brief Cruise control and Adaptive Cruise Control (ACC) implementation.
 *
 * L1: CruiseController, ACCController, HeadwayPolicy, StopAndGo implemented
 * L2: Speed regulation feedback, headway control, mode switching
 * L3: Longitudinal vehicle dynamics state-space, relative kinematics
 * L4: Constant time-gap policy, string stability condition
 * L5: PID cruise control, ACC with dual-mode switching, stop-and-go
 * L6: Highway cruise canonical problem, ISO 15622:2018 ACC standard
 *
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 5, 2012
 * Ref: ISO 15622:2018 "Adaptive Cruise Control systems"
 * Ref: P. Ioannou & C. Chien, "Autonomous Intelligent Cruise Control", IEEE TVT 1993
 */
#include "cruise_control.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* =========================================================================
 * Standard Cruise Control
 * ========================================================================= */

void cruise_init(CruiseController *cc, const VehicleParams *vp,
                 const PIDGains *gains, double gear_ratio) {
    if (!cc || !vp) return;
    memset(cc, 0, sizeof(CruiseController));
    cc->mass = vp->mass;
    cc->gear_ratio_total = gear_ratio * vp->gear_ratios[0]; /* gear * final_drive */
    cc->tire_radius = vp->tire_radius;
    cc->max_torque = vp->max_engine_torque;
    cc->drag_coeff = vp->drag_coeff;
    cc->frontal_area = vp->frontal_area;
    cc->is_active = 0;
    if (gains) pid_state_init(&cc->pid, gains);
}

double cruise_compute(CruiseController *cc, double dt, double setpoint_speed,
                      double current_speed, double road_slope) {
    if (!cc) return 0.0;

    /* PID speed control */
    double throttle_pid = pid_compute(&cc->pid, dt, setpoint_speed, current_speed);

    /* Feedforward: estimated throttle to maintain steady speed.
     * Force balance: F_tractive = F_drag + F_roll + F_grade
     * F_drag = 0.5 * rho * Cd * A * v^2
     * F_roll = Cr * m * g * cos(slope)
     * F_grade = m * g * sin(slope)
     * Throttle ~ F_tractive / (max_torque * gear_ratio / tire_radius) */
    double v = current_speed;
    double F_drag = 0.5 * 1.225 * cc->drag_coeff * cc->frontal_area * v * v;
    double F_roll = 0.012 * cc->mass * 9.81 * cos(road_slope);
    double F_grade = cc->mass * 9.81 * sin(road_slope);
    double F_tractive = F_drag + F_roll + F_grade;

    double max_tractive = cc->max_torque * cc->gear_ratio_total / cc->tire_radius;
    double ff_throttle = (max_tractive > 1.0) ? F_tractive / max_tractive : 0.0;
    ff_throttle = clamp_val(ff_throttle, 0.0, 1.0);

    double throttle = throttle_pid + 0.7 * ff_throttle; /* blend: 70% FF, 30% PID fine-tuning */
    return clamp_val(throttle, 0.0, 1.0);
}

/* =========================================================================
 * Adaptive Cruise Control (ACC)
 * ========================================================================= */

void acc_init(ACCController *acc, const VehicleParams *vp,
              const PIDGains *speed_gains, const PIDGains *headway_gains,
              double t_gap) {
    if (!acc || !vp) return;
    memset(acc, 0, sizeof(ACCController));
    cruise_init(&acc->cruise_pid, vp, speed_gains, 1.0);
    if (headway_gains) pid_state_init(&acc->headway_pid, headway_gains);
    acc->mode = ACC_MODE_SPEED;
    acc->policy.t_gap = t_gap;
    acc->policy.d_standstill = 3.0;
    acc->policy.max_gap = 120.0;
    acc->policy.min_gap = 5.0;
    acc->max_accel = 2.0;     /* comfort limit: 2 m/s^2 */
    acc->max_decel = 3.5;     /* comfort deceleration: 3.5 m/s^2 (~0.35g) */
    acc->set_speed = 30.0;    /* default: ~108 km/h */
}

void acc_update_lead(ACCController *acc, double lead_dist, double lead_vel) {
    if (!acc) return;
    acc->lead_distance = lead_dist;
    acc->lead_speed = lead_vel;
}

void acc_compute(ACCController *acc, double dt, double ego_speed,
                 double *throttle_out, double *brake_out) {
    if (!acc) return;
    double desired_gap = headway_distance(&acc->policy, ego_speed);
    double gap_error = acc->lead_distance - desired_gap;
    acc->rel_speed = acc->lead_speed - ego_speed;

    /* Mode determination */
    if (acc->lead_distance > acc->policy.max_gap || acc->lead_speed < 0.5) {
        /* No lead vehicle in range ? speed control */
        acc->mode = ACC_MODE_SPEED;
    } else if (gap_error < -2.0 && acc->rel_speed < -0.5) {
        /* Closing gap too quickly ? approach mode */
        acc->mode = ACC_MODE_APPROACH;
    } else {
        acc->mode = ACC_MODE_HEADWAY;
    }

    double throttle = 0.0, brake = 0.0;

    switch (acc->mode) {
    case ACC_MODE_SPEED:
        /* Standard speed control */
        throttle = cruise_compute(&acc->cruise_pid, dt, acc->set_speed,
                                   ego_speed, 0.0);
        brake = 0.0;
        acc->accel_cmd = acc->max_accel * throttle; /* approximate accel mapping */
        break;

    case ACC_MODE_HEADWAY: {
        /* Headway distance PID */
        double speed_error = acc->rel_speed; /* positive = lead faster (safe) */
        (void)acc->lead_speed;            /* feedforward matching lead speed (reserved) */
        acc->accel_cmd = pid_compute(&acc->headway_pid, dt, desired_gap,
                                      acc->lead_distance) + 0.3 * speed_error;

        /* Convert acceleration to throttle/brake */
        if (acc->accel_cmd >= 0.0) {
            throttle = clamp_val(acc->accel_cmd / acc->max_accel, 0.0, 1.0);
            brake = 0.0;
        } else {
            throttle = 0.0;
            brake = clamp_val(-acc->accel_cmd / acc->max_decel, 0.0, 1.0);
        }
        break;
    }

    case ACC_MODE_APPROACH: {
        /* Blend speed and headway: transition to headway as gap closes */
        double approach_factor = clamp_val(
            (acc->lead_distance - acc->policy.min_gap) / (desired_gap - acc->policy.min_gap),
            0.0, 1.0);
        /* Compute both controllers */
        double thr_speed = cruise_compute(&acc->cruise_pid, dt, acc->set_speed,
                                           ego_speed, 0.0);
        double gap_pid = pid_compute(&acc->headway_pid, dt, desired_gap,
                                      acc->lead_distance);
        double accel_speed = acc->max_accel * thr_speed;
        double accel_gap = gap_pid + 0.3 * acc->rel_speed;

        acc->accel_cmd = approach_factor * accel_speed + (1.0 - approach_factor) * accel_gap;

        if (acc->accel_cmd >= 0.0) {
            throttle = clamp_val(acc->accel_cmd / acc->max_accel, 0.0, 1.0);
            brake = 0.0;
        } else {
            throttle = 0.0;
            brake = clamp_val(-acc->accel_cmd / acc->max_decel, 0.0, 1.0);
        }
        break;
    }
    }

    /* Safety override: emergency brake if too close */
    if (acc->lead_distance < acc->policy.min_gap && acc->lead_speed > 0.5) {
        brake = (acc->rel_speed < -1.0) ? 1.0 : clamp_val(brake + 0.3, 0.0, 1.0);
        throttle = 0.0;
    }

    if (throttle_out) *throttle_out = throttle;
    if (brake_out)   *brake_out   = brake;
}

double headway_distance(const HeadwayPolicy *hp, double ego_speed) {
    if (!hp) return 0.0;
    return hp->t_gap * ego_speed + hp->d_standstill;
}

int acc_string_stable(double t_gap, double tau_powertrain) {
    /* String stability condition: t_gap >= 2 * tau
     * This ensures |G(jw)| <= 1 for all w, i.e., spacing errors
     * do not amplify toward the end of a platoon.
     * Ref: Rajamani Ch. 5.3.2 */
    return (t_gap >= 2.0 * tau_powertrain) ? 1 : 0;
}

/* =========================================================================
 * Speed Limiter
 * ========================================================================= */

void speed_limiter_init(SpeedLimiter *sl, double limit_mps) {
    if (!sl) return;
    sl->limit_speed = limit_mps;
    sl->warning_margin = 2.0; /* [m/s] ~7.2 km/h margin */
    sl->is_active = 1;
}

double speed_limiter_throttle(const SpeedLimiter *sl, double current_speed,
                              double driver_throttle) {
    if (!sl || !sl->is_active) return driver_throttle;

    /* No limit if well below limit */
    if (current_speed < sl->limit_speed - sl->warning_margin)
        return driver_throttle;

    /* Linear ramp-down as speed approaches/exceeds limit */
    double excess = current_speed - (sl->limit_speed - sl->warning_margin);
    double factor = 1.0 - excess / sl->warning_margin;
    factor = clamp_val(factor, 0.0, 1.0);

    return driver_throttle * factor;
}

/* =========================================================================
 * Stop-and-Go (Traffic Jam Assist)
 * ========================================================================= */

void stopgo_init(StopAndGo *sg) {
    if (!sg) return;
    sg->state = SG_FOLLOWING;
    sg->hold_time = 0.0;
    sg->resume_threshold = 1.5;   /* lead must move >1.5s before resume */
    sg->min_creep_speed = 0.5;    /* [m/s] */
    sg->driver_ack = 0;           /* auto-resume enabled */
}

double stopgo_compute(StopAndGo *sg, double ego_speed, double lead_speed,
                      double lead_distance, double dt) {
    if (!sg) return 0.0;

    switch (sg->state) {
    case SG_FOLLOWING:
        /* Normal following until stopping */
        if (ego_speed < 0.1 && lead_speed < 0.1 && lead_distance < 5.0) {
            sg->state = SG_STOPPED;
            sg->hold_time = 0.0;
            return -2.0; /* bring to complete stop */
        }
        return 0.0; /* normal acc control continues */

    case SG_STOPPED:
        sg->hold_time += dt;
        if (lead_speed > 0.5) {
            /* Lead vehicle starts moving */
            sg->state = SG_HOLDING;
            sg->hold_time = 0.0;
        }
        return 0.0; /* hold stopped */

    case SG_HOLDING:
        sg->hold_time += dt;
        if (sg->hold_time >= sg->resume_threshold) {
            sg->state = SG_RESUMING;
            return 0.8; /* gentle acceleration */
        }
        if (lead_speed < 0.1) {
            sg->state = SG_STOPPED;
            sg->hold_time = 0.0;
        }
        return 0.0; /* wait */

    case SG_RESUMING:
        if (ego_speed > sg->min_creep_speed && lead_distance > 6.0) {
            sg->state = SG_FOLLOWING;
        }
        return 1.0; /* modest acceleration to creep */
    }
    return 0.0;
}

/* =========================================================================
 * Longitudinal Vehicle Dynamics (simplified)
 * ========================================================================= */

void long_dynamics_init(LongDynamics *ld, const VehicleParams *vp,
                        double gear_ratio) {
    if (!ld || !vp) return;
    ld->mass = vp->mass;
    ld->drag_factor = 0.5 * vp->air_density * vp->drag_coeff * vp->frontal_area;
    ld->roll_factor = vp->rolling_resist * vp->mass * 9.81;
    ld->powertrain_gain = gear_ratio * vp->gear_ratios[0] / vp->tire_radius;
    ld->powertrain_tau = 0.2; /* typical powertrain lag */
}

double long_acceleration(const LongDynamics *ld, double throttle,
                         double speed, double road_slope) {
    if (!ld) return 0.0;
    /* F_tractive = throttle * max_torque * powertrain_gain (simplified linear map) */
    double F_tractive = throttle * 250.0 * ld->powertrain_gain;
    double F_drag = ld->drag_factor * speed * speed;
    double F_roll = ld->roll_factor * cos(road_slope);
    double F_grade = ld->mass * 9.81 * sin(road_slope);

    /* Net force */
    double F_net = F_tractive - F_drag - F_roll - F_grade;
    return F_net / ld->mass;
}

double equilibrium_throttle(const LongDynamics *ld, double speed,
                            double max_torque) {
    if (!ld) return 0.0;
    double F_drag = ld->drag_factor * speed * speed;
    double F_roll = ld->roll_factor;
    double F_total = F_drag + F_roll;
    double F_max_tractive = max_torque * ld->powertrain_gain;
    if (F_max_tractive <= 0.0) return 0.0;
    return clamp_val(F_total / F_max_tractive, 0.0, 1.0);
}
