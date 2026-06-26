/**
 * @file brake_steer_control.c
 * @brief Braking and steering control ? ABS, ESC, EPS, AFS, brake distribution.
 *
 * L1: ABSController, ESCController, SteeringModel, BrakeDistribution implemented
 * L2: ABS state machine, ESC yaw moment control, EPS assist curves
 * L3: Slip dynamics, yaw moment allocation
 * L4: Optimal slip ratio, Coulomb friction circle, Ackermann geometry
 * L5: Bang-bang ABS logic, rule-based ESC, PID steering
 * L6: ABS on low-mu, ESC fishhook test, steering centering
 *
 * Ref: Bosch, "Automotive Handbook", 10th ed., 2018
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 8, 10, 2012
 * Ref: van Zanten et al., "VDC ? Vehicle Dynamics Control System of Bosch", SAE 950759
 */
#include "brake_steer_control.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* =========================================================================
 * ABS (Anti-lock Braking System)
 * ========================================================================= */

void abs_init(ABSController *abs) {
    if (!abs) return;
    memset(abs, 0, sizeof(ABSController));
    int i;
    for (i = 0; i < 4; i++) {
        abs->wheels[i].state = ABS_STATE_RELEASED;
        abs->wheels[i].slip_threshold = 0.18;  /* optimal slip ~0.15-0.20 */
        abs->wheels[i].wheel_accel_threshold = -40.0; /* [rad/s^2] severe decel */
        abs->wheels[i].pressure_inc_rate = 50.0;    /* [bar/s] slow reapply */
        abs->wheels[i].pressure_dec_rate = 150.0;   /* [bar/s] fast release */
        abs->wheels[i].time_in_state = 0.0;
        abs->wheels[i].cycle_count = 0;
    }
    abs->max_pressure = 200.0; /* typical hydraulic system limit */
}

void abs_update(ABSController *abs, const double *wheel_speeds,
                double vehicle_speed, double driver_pressure, double dt,
                double *pressure_out) {
    if (!abs || !wheel_speeds || !pressure_out) return;
    abs->vehicle_speed = vehicle_speed;
    abs->master_pressure = driver_pressure;
    /* Detect if ABS should be active: driver braking and vehicle moving */
    int any_wheel_locking = 0;
    double R = 0.33; /* typical tire radius */
    int i;

    /* Compute per-wheel slip and run state machine */
    for (i = 0; i < 4; i++) {
        ABSWheel *w = &abs->wheels[i];
        /* Estimate slip ratio */
        double v_ref = (vehicle_speed > 0.5) ? vehicle_speed : 0.5;
        double v_wheel = wheel_speeds[i] * R;
        w->slip_ratio = (v_ref - v_wheel) / v_ref;
        if (w->slip_ratio < 0.0) w->slip_ratio = 0.0;

        /* Estimate wheel deceleration (simplified: use previous to current speed change) */
        static double prev_ws[4] = {0, 0, 0, 0};
        w->wheel_accel = (wheel_speeds[i] - prev_ws[i]) / ((dt > 0.001) ? dt : 0.001);
        prev_ws[i] = wheel_speeds[i];

        /* ABS state machine */
        switch (w->state) {
        case ABS_STATE_RELEASED:
            w->brake_pressure = driver_pressure;
            /* Activate ABS if slip exceeds threshold and wheel decelerating fast */
            if (w->slip_ratio > w->slip_threshold &&
                w->wheel_accel < w->wheel_accel_threshold) {
                w->state = ABS_STATE_HOLD;
                w->time_in_state = 0.0;
                any_wheel_locking = 1;
            }
            break;

        case ABS_STATE_HOLD:
            /* Hold pressure constant, monitor wheel recovery */
            w->time_in_state += dt;
            if (w->slip_ratio > w->slip_threshold + 0.05) {
                /* Slip still too high ? decrease pressure */
                w->state = ABS_STATE_DECREASE;
                w->time_in_state = 0.0;
            } else if (w->wheel_accel > 0.0) {
                /* Wheel recovering ? start reapply */
                w->state = ABS_STATE_INCREASE;
                w->time_in_state = 0.0;
            }
            break;

        case ABS_STATE_DECREASE:
            w->brake_pressure -= w->pressure_dec_rate * dt;
            if (w->brake_pressure < 0.0) w->brake_pressure = 0.0;
            w->time_in_state += dt;
            /* When wheel starts accelerating again, hold */
            if (w->wheel_accel > -10.0 || w->slip_ratio < 0.1) {
                w->state = ABS_STATE_HOLD;
                w->time_in_state = 0.0;
                w->cycle_count++;
            }
            break;

        case ABS_STATE_INCREASE:
            /* Slow reapply to maintain near-optimal slip */
            w->brake_pressure += w->pressure_inc_rate * dt;
            if (w->brake_pressure > driver_pressure)
                w->brake_pressure = driver_pressure;
            w->time_in_state += dt;
            /* If slip returns above threshold, cycle again */
            if (w->slip_ratio > w->slip_threshold ||
                w->wheel_accel < w->wheel_accel_threshold) {
                w->state = ABS_STATE_HOLD;
                w->time_in_state = 0.0;
                w->cycle_count++;
            }
            break;
        }

        if (w->brake_pressure > abs->max_pressure) w->brake_pressure = abs->max_pressure;
        pressure_out[i] = w->brake_pressure;
    }
    abs->is_active = any_wheel_locking;
}

/* =========================================================================
 * ESC (Electronic Stability Control)
 * ========================================================================= */

void esc_init(ESCController *esc, const VehicleParams *vp) {
    if (!esc || !vp) return;
    memset(esc, 0, sizeof(ESCController));
    esc->lf = vp->cg_front_dist;
    esc->lr = vp->cg_rear_dist;
    esc->m = vp->mass;
    /* Default cornering stiffness estimates for sedan */
    esc->Cf = 80000.0;
    esc->Cr = 80000.0;
    esc->Vx = 0.0;

    /* Yaw rate tracking PID */
    PIDGains yaw_gains = { 800.0, 50.0, 100.0, 10.0, 5000.0, -10000.0, 10000.0 };
    pid_state_init(&esc->yaw_pid_state, &yaw_gains);

    esc->understeer_threshold = 0.05;   /* [rad/s] */
    esc->oversteer_threshold  = 0.08;   /* [rad/s] */
    esc->sideslip_limit = 0.08;          /* [rad] ~4.6 deg */
    esc->esc_active = 0;
}

double esc_desired_yaw_rate(const ESCController *esc, double steer_angle,
                            double Vx, double mu) {
    if (!esc || Vx < 0.1) return 0.0;
    double Kus = understeer_gradient(esc->m, esc->lf, esc->lr, esc->Cf, esc->Cr);
    double wz_des = steady_state_yaw_rate(Vx, steer_angle, esc->lf, esc->lr, Kus);

    /* Limit: cannot exceed friction circle |wz| <= mu * g / Vx */
    double wz_max = mu * 9.81 / Vx;
    if (wz_des >  wz_max) wz_des =  wz_max;
    if (wz_des < -wz_max) wz_des = -wz_max;

    return wz_des;
}

void esc_update(ESCController *esc, double steer_angle, double measured_wz,
                double Vx, double mu, double dt) {
    if (!esc) return;
    esc->Vx = Vx;

    /* Desired yaw rate from driver steering */
    double wz_des = esc_desired_yaw_rate(esc, steer_angle, Vx, mu);
    double e_yaw = wz_des - measured_wz;
    /* Determine stability condition */
    int is_understeer = (e_yaw > esc->understeer_threshold);  /* vehicle not turning enough */
    int is_oversteer  = (e_yaw < -esc->oversteer_threshold);  /* vehicle turning too much */

    if (is_understeer || is_oversteer) {
        esc->esc_active = 1;
        /* PID corrective yaw moment */
        esc->corrective_yaw_moment = pid_compute(&esc->yaw_pid_state, dt, wz_des, measured_wz);

        /* Allocate yaw moment to brake pressures on individual wheels.
         * Understeer: brake inner rear wheel to create yaw moment into turn.
         * Oversteer: brake outer front wheel to counter over-rotation. */
        double track = 1.6; /* typical track width */
        double R = 0.33;    /* tire radius */
        double F_brake_per_wheel = fabs(esc->corrective_yaw_moment) / (track / 2.0);
        double P_brake = F_brake_per_wheel * R / 100.0; /* simplified pressure conversion */

        /* Clear previous allocation */
        int i;
        for (i = 0; i < 4; i++) esc->brake_delta[i] = 0.0;

        if (is_understeer) {
            /* Brake inner-rear (left turn: RL=2, right turn: RR=3) */
            int inner = (steer_angle > 0) ? 2 : 3;
            esc->brake_delta[inner] = clamp_val(P_brake, 0.0, 80.0);
        } else if (is_oversteer) {
            /* Brake outer-front (left turn: FR=1, right turn: FL=0) */
            int outer = (e_yaw < 0) ? 1 : 0;
            esc->brake_delta[outer] = clamp_val(P_brake, 0.0, 80.0);
        }
    } else {
        esc->esc_active = 0;
        esc->corrective_yaw_moment = 0.0;
        int i;
        for (i = 0; i < 4; i++) esc->brake_delta[i] = 0.0;
        /* Reset integrator when inactive */
        esc->yaw_pid_state.integral = 0.0;
    }
}

/* =========================================================================
 * Steering Control ? EPS and AFS
 * ========================================================================= */

void steering_init(SteeringModel *steer, const VehicleParams *vp) {
    if (!steer || !vp) return;
    memset(steer, 0, sizeof(SteeringModel));
    steer->steer_ratio = 16.0;       /* typical: 14:1 to 18:1 */
    steer->assist_gain_low = 4.0;    /* strong assist at parking speed */
    steer->assist_gain_high = 1.0;   /* reduced assist at highway speed */
    steer->speed_threshold = 15.0;   /* [m/s] ~54 km/h transition */
    steer->max_assist_torque = 50.0; /* [Nm] */
    steer->active_steer_max = 0.087; /* [rad] ~5 deg AFS authority */
    steer->damping_coeff = 0.5;
    steer->friction_torque = 0.8;
    PIDGains sp_gains = { 2.0, 0.5, 0.1, 5.0, 1.0, -0.6, 0.6 };
    pid_state_init(&steer->steer_pid_state, &sp_gains);
}

double eps_assist_torque(const SteeringModel *steer, double driver_torque,
                         double vehicle_speed) {
    if (!steer) return 0.0;
    /* Gain scheduling: high assist at low speed, low assist at high speed */
    double speed = fabs(vehicle_speed);
    double alpha = (speed > steer->speed_threshold) ? 0.0 :
                   (1.0 - speed / steer->speed_threshold);
    /* Interpolate gain */
    double gain = steer->assist_gain_high +
                  alpha * (steer->assist_gain_low - steer->assist_gain_high);
    double assist = gain * driver_torque;
    return clamp_val(assist, -steer->max_assist_torque, steer->max_assist_torque);
}

double steering_road_wheel_angle(const SteeringModel *steer,
                                 double steering_wheel_angle, double dt) {
    if (!steer) return 0.0;
    /* Driver contribution: steering wheel angle divided by ratio */
    double delta_driver = steering_wheel_angle / steer->steer_ratio;

    /* AFS overlay (active steering) ? PID-controlled */
    double delta_afs = steer->active_steer_angle;
    delta_afs = clamp_val(delta_afs, -steer->active_steer_max, steer->active_steer_max);

    /* Total road wheel angle */
    double delta_total = delta_driver + delta_afs;

    /* Rate limiting (steering column dynamics) */
    static double prev_delta = 0.0;
    double max_rate = 0.5; /* [rad/s] max steering rate */
    double delta_rate = (delta_total - prev_delta) / ((dt > 0.001) ? dt : 0.001);
    if (fabs(delta_rate) > max_rate) {
        double sign = (delta_rate > 0) ? 1.0 : -1.0;
        delta_total = prev_delta + sign * max_rate * dt;
    }
    prev_delta = delta_total;
    return delta_total;
}

/* =========================================================================
 * Brake Force Distribution
 * ========================================================================= */

void brake_distribution_init(BrakeDistribution *bd, const VehicleParams *vp) {
    if (!bd || !vp) return;
    bd->cg_height = vp->cg_height;
    bd->wheelbase = vp->cg_front_dist + vp->cg_rear_dist;
    bd->lf = vp->cg_front_dist;
    bd->lr = vp->cg_rear_dist;
    bd->ideal_balance = 0.70; /* default: 70% front */
    /* ECE R13 lower bound: rear adhesion must be >= front adhesion
     * approximated as minimum rear pressure = 0.15*master_pressure */
    bd->ece_lower_bound = 0.15;
}

void brake_distribution_apply(const BrakeDistribution *bd,
                              double master_pressure, double decel,
                              double *p_front, double *p_rear) {
    if (!bd) return;
    /* Ideal front fraction for given deceleration */
    double ideal_front = ideal_brake_balance(bd->lf, bd->lr, bd->cg_height,
                                             decel, 9.81);

    /* Apply proportioning: ensure rear never exceeds ideal */
    double front = master_pressure * ideal_front;
    double rear  = master_pressure * (1.0 - ideal_front);

    /* ECE R13 compliance: minimum rear braking */
    if (rear < master_pressure * bd->ece_lower_bound)
        rear = master_pressure * bd->ece_lower_bound;

    if (p_front) *p_front = front;
    if (p_rear)  *p_rear  = rear;
}

double ideal_brake_balance(double lf, double lr, double cg_height,
                           double decel, double g) {
    /* Ideal ratio: F_front / F_total = (lr + h*(a/g)) / (lf + lr)
     * where a = deceleration magnitude (positive), h = CG height
     * This comes from moment equilibrium about CG:
     *   F_front*(lf) - F_rear*(lr) - (F_front+F_rear)*h*(a/g) = 0
     * Avoid division by zero */
    if (fabs(decel) < 0.01) {
        /* Static weight distribution */
        return lr / (lf + lr);
    }
    double wheelbase = lf + lr;
    if (wheelbase <= 0.0) return 0.5;
    double a_over_g = fabs(decel) / g;
    return (lr + cg_height * a_over_g) / wheelbase;
}
