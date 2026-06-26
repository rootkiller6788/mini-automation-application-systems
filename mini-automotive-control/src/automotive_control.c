/**
 * @file automotive_control.c
 * @brief Core utilities ? PID, numerical integration, interpolation, filters.
 *
 * L1: PIDState, VehicleParams initialization
 * L2: PID with anti-windup, derivative filtering, bumpless transfer
 * L3: Runge-Kutta 4, table interpolation (1D/2D)
 * L4: Clamping/saturation (embedded in all control computations)
 * L5: All utility algorithms: RK4, bilinear interp, moving avg, PID compute
 *
 * Ref: K. Astrom & T. Hagglund, "PID Controllers", 2nd ed., ISA 1995
 * Ref: J. Butcher, "Numerical Methods for ODEs", 2nd ed., Wiley 2008
 * Ref: Bosch, "Automotive Handbook", 10th ed., 2018
 */
#include "automotive_control.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* =========================================================================
 * VehicleState and VehicleParams initialization
 * ========================================================================= */

void vehicle_state_init(VehicleState *s) {
    if (!s) return;
    memset(s, 0, sizeof(VehicleState));
    s->road_friction = 0.85;    /* default dry asphalt */
    s->ambient_temp = 25.0;     /* deg C */
    s->battery_soc = 1.0;       /* full charge for EV/HEV */
    s->dt = 0.001;              /* 1 ms default time step */
}

void vehicle_params_init(VehicleParams *p, vehicle_type_t type) {
    if (!p) return;
    memset(p, 0, sizeof(VehicleParams));
    p->air_density = 1.225;
    p->rolling_resist = 0.012;
    switch (type) {
    case VEHICLE_TYPE_COMPACT:
        p->mass = 1300.0; p->wheelbase = 2.60; p->track_width = 1.55;
        p->cg_height = 0.52; p->cg_front_dist = 1.04; p->cg_rear_dist = 1.56;
        p->yaw_inertia = 2100.0; p->roll_inertia = 450.0; p->pitch_inertia = 1800.0;
        p->tire_radius = 0.31; p->frontal_area = 2.1; p->drag_coeff = 0.30;
        p->max_steer_angle = 0.61;
        p->max_engine_torque = 170.0; p->max_engine_power = 100000.0;
        p->max_engine_rpm = 6500.0; p->idle_rpm = 750.0;
        p->gear_ratios[0] = 3.9; p->gear_ratios[1] = 3.55; p->gear_ratios[2] = 2.11;
        p->gear_ratios[3] = 1.45; p->gear_ratios[4] = 1.05; p->gear_ratios[5] = 0.78;
        p->num_gears = 5;
        break;
    case VEHICLE_TYPE_SEDAN:
        p->mass = 1550.0; p->wheelbase = 2.82; p->track_width = 1.60;
        p->cg_height = 0.55; p->cg_front_dist = 1.15; p->cg_rear_dist = 1.67;
        p->yaw_inertia = 2600.0; p->roll_inertia = 550.0; p->pitch_inertia = 2200.0;
        p->tire_radius = 0.33; p->frontal_area = 2.25; p->drag_coeff = 0.28;
        p->max_steer_angle = 0.59;
        p->max_engine_torque = 250.0; p->max_engine_power = 150000.0;
        p->max_engine_rpm = 6800.0; p->idle_rpm = 700.0;
        p->gear_ratios[0] = 3.6; p->gear_ratios[1] = 3.30; p->gear_ratios[2] = 1.96;
        p->gear_ratios[3] = 1.35; p->gear_ratios[4] = 1.00; p->gear_ratios[5] = 0.74;
        p->num_gears = 5;
        break;
    case VEHICLE_TYPE_SUV:
        p->mass = 2100.0; p->wheelbase = 2.85; p->track_width = 1.65;
        p->cg_height = 0.65; p->cg_front_dist = 1.20; p->cg_rear_dist = 1.65;
        p->yaw_inertia = 3800.0; p->roll_inertia = 750.0; p->pitch_inertia = 3100.0;
        p->tire_radius = 0.36; p->frontal_area = 2.7; p->drag_coeff = 0.35;
        p->max_steer_angle = 0.58;
        p->max_engine_torque = 350.0; p->max_engine_power = 200000.0;
        p->max_engine_rpm = 6000.0; p->idle_rpm = 650.0;
        p->gear_ratios[0] = 4.1; p->gear_ratios[1] = 3.80; p->gear_ratios[2] = 2.22;
        p->gear_ratios[3] = 1.52; p->gear_ratios[4] = 1.10; p->gear_ratios[5] = 0.82;
        p->num_gears = 5;
        break;
    case VEHICLE_TYPE_TRUCK:
        p->mass = 2500.0; p->wheelbase = 3.30; p->track_width = 1.72;
        p->cg_height = 0.75; p->cg_front_dist = 1.45; p->cg_rear_dist = 1.85;
        p->yaw_inertia = 5000.0; p->roll_inertia = 950.0; p->pitch_inertia = 4200.0;
        p->tire_radius = 0.38; p->frontal_area = 3.2; p->drag_coeff = 0.42;
        p->max_steer_angle = 0.55;
        p->max_engine_torque = 550.0; p->max_engine_power = 280000.0;
        p->max_engine_rpm = 5500.0; p->idle_rpm = 600.0;
        p->gear_ratios[0] = 3.73; p->gear_ratios[1] = 4.17; p->gear_ratios[2] = 2.34;
        p->gear_ratios[3] = 1.52; p->gear_ratios[4] = 1.14; p->gear_ratios[5] = 0.87;
        p->num_gears = 5;
        break;
    case VEHICLE_TYPE_SPORTS:
        p->mass = 1450.0; p->wheelbase = 2.55; p->track_width = 1.58;
        p->cg_height = 0.45; p->cg_front_dist = 1.05; p->cg_rear_dist = 1.50;
        p->yaw_inertia = 2200.0; p->roll_inertia = 400.0; p->pitch_inertia = 1700.0;
        p->tire_radius = 0.33; p->frontal_area = 2.0; p->drag_coeff = 0.29;
        p->max_steer_angle = 0.55;
        p->max_engine_torque = 420.0; p->max_engine_power = 280000.0;
        p->max_engine_rpm = 8000.0; p->idle_rpm = 850.0;
        p->gear_ratios[0] = 3.44; p->gear_ratios[1] = 3.59; p->gear_ratios[2] = 2.19;
        p->gear_ratios[3] = 1.55; p->gear_ratios[4] = 1.19; p->gear_ratios[5] = 0.97;
        p->gear_ratios[6] = 0.82;
        p->num_gears = 6;
        break;
    case VEHICLE_TYPE_BUS:
        p->mass = 12000.0; p->wheelbase = 6.0; p->track_width = 2.0;
        p->cg_height = 1.2; p->cg_front_dist = 2.8; p->cg_rear_dist = 3.2;
        p->yaw_inertia = 45000.0; p->roll_inertia = 12000.0; p->pitch_inertia = 60000.0;
        p->tire_radius = 0.52; p->frontal_area = 7.5; p->drag_coeff = 0.65;
        p->max_steer_angle = 0.50;
        p->max_engine_torque = 1600.0; p->max_engine_power = 250000.0;
        p->max_engine_rpm = 2500.0; p->idle_rpm = 550.0;
        p->gear_ratios[0] = 5.13; p->gear_ratios[1] = 6.98; p->gear_ratios[2] = 4.06;
        p->gear_ratios[3] = 2.37; p->gear_ratios[4] = 1.42; p->gear_ratios[5] = 1.00;
        p->num_gears = 5;
        break;
    default:
        break;
    }
}

/* =========================================================================
 * PID Controller ? the workhorse of automotive control
 * ========================================================================= */

void pid_state_init(PIDState *pid, const PIDGains *gains) {
    if (!pid || !gains) return;
    pid->gains = *gains;
    pid->integral = 0.0;
    pid->prev_error = 0.0;
    pid->prev_output = 0.0;
    pid->prev_measurement = 0.0;
}

void pid_reset(PIDState *pid) {
    if (!pid) return;
    pid->integral = 0.0;
    pid->prev_error = 0.0;
    pid->prev_output = 0.0;
}

double pid_compute(PIDState *pid, double dt, double setpoint, double measurement) {
    if (!pid) return 0.0;
    if (dt <= 0.0) dt = 0.001;  /* guard against zero/negative */

    PIDGains *g = &pid->gains;
    double error = setpoint - measurement;

    /* Proportional term */
    double P = g->kp * error;

    /* Integral term with clamping anti-windup */
    double I = pid->integral + g->ki * error * dt;
    if (I > g->integral_max)  I = g->integral_max;
    if (I < -g->integral_max) I = -g->integral_max;
    pid->integral = I;

    /* Derivative term with first-order filter (derivative-on-measurement) */
    /* D(s) = Kd * N * s / (s + N) ? filtered derivative
     * Discrete approximation: D_k = (N*dt/(1+N*dt)) * D_{k-1} - (Kd*N/(1+N*dt)) * (y_k - y_{k-1})
     * Note: we use measurement, not error, to avoid "derivative kick" */
    double D = 0.0;
    if (g->kd != 0.0) {
        double Tf = 1.0 / (g->n > 0.001 ? g->n : 0.001);
        double alpha = Tf / (Tf + dt);
        /* D term based on filtered negative derivative of measurement */
        double meas_deriv = (measurement - pid->prev_measurement) / dt;
        D = -g->kd * meas_deriv * alpha;
    }

    /* Compute raw output */
    double raw = P + I + D;

    /* Output saturation */
    if (raw > g->output_max) raw = g->output_max;
    if (raw < g->output_min) raw = g->output_min;

    /* Conditional integration: freeze integral when saturated */
    if ((raw >= g->output_max && error > 0) ||
        (raw <= g->output_min && error < 0)) {
        pid->integral = I - g->ki * error * dt; /* undo this step's integral accumulation */
    }

    pid->prev_error = error;
    pid->prev_measurement = measurement;
    pid->prev_output = raw;
    return raw;
}

/* =========================================================================
 * Numerical Methods
 * ========================================================================= */

double filtered_derivative(double *prev_val, double current, double dt,
                           double bandwidth) {
    if (!prev_val || dt <= 0.0) return 0.0;
    /* First-order low-pass: dy/dt = bandwidth * (u - y)
     * Discretized via backward Euler: y_k = (y_{k-1} + bandwidth*dt*u_k) / (1 + bandwidth*dt) */
    double alpha = 1.0 / (1.0 + bandwidth * dt);
    double raw_deriv = (current - *prev_val) / dt;
    *prev_val = current;
    return raw_deriv * alpha;
}

double euler_integrate(double y, double dy_dt, double dt) {
    return y + dy_dt * dt;
}

double rk4_step(double (*f)(double t, double y), double t, double y, double dt) {
    if (!f) return y;
    double k1 = f(t, y);
    double k2 = f(t + dt * 0.5, y + dt * 0.5 * k1);
    double k3 = f(t + dt * 0.5, y + dt * 0.5 * k2);
    double k4 = f(t + dt, y + dt * k3);
    return y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}

double clamp_val(double value, double min_val, double max_val) {
    if (value < min_val) return min_val;
    if (value > max_val) return max_val;
    return value;
}

/* =========================================================================
 * Table Interpolation (Lookup Tables) ? Engine Maps and More
 * ========================================================================= */

double table_interp_1d(const double *x_arr, const double *y_arr, int n, double x) {
    if (!x_arr || !y_arr || n < 2) return 0.0;

    /* Binary search for interval [x_arr[i], x_arr[i+1]] containing x */
    int lo = 0, hi = n - 1;
    if (x <= x_arr[0])  return y_arr[0];
    if (x >= x_arr[hi]) return y_arr[hi];

    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x_arr[mid] <= x) lo = mid;
        else                  hi = mid;
    }
    /* Linear interpolation between (x_arr[lo], y_arr[lo]) and (x_arr[hi], y_arr[hi]) */
    double t = (x - x_arr[lo]) / (x_arr[hi] - x_arr[lo]);
    return y_arr[lo] + t * (y_arr[hi] - y_arr[lo]);
}

double table_interp_2d(const double *x_arr, int nx,
                       const double *y_arr, int ny,
                       const double *z_arr,
                       double x, double y) {
    if (!x_arr || !y_arr || !z_arr || nx < 2 || ny < 2) return 0.0;

    /* Find x interval */
    int ix_lo = 0, ix_hi = nx - 1;
    if (x <= x_arr[0])       { ix_hi = 1; ix_lo = 0; }
    else if (x >= x_arr[ix_hi]) { ix_lo = nx - 2; ix_hi = nx - 1; }
    else {
        while (ix_hi - ix_lo > 1) {
            int mid = (ix_lo + ix_hi) / 2;
            if (x_arr[mid] <= x) ix_lo = mid;
            else                 ix_hi = mid;
        }
    }

    /* Find y interval */
    int iy_lo = 0, iy_hi = ny - 1;
    if (y <= y_arr[0])       { iy_hi = 1; iy_lo = 0; }
    else if (y >= y_arr[iy_hi]) { iy_lo = ny - 2; iy_hi = ny - 1; }
    else {
        while (iy_hi - iy_lo > 1) {
            int mid = (iy_lo + iy_hi) / 2;
            if (y_arr[mid] <= y) iy_lo = mid;
            else                 iy_hi = mid;
        }
    }

    /* Bilinear interpolation */
    double tx = (x - x_arr[ix_lo]) / (x_arr[ix_hi] - x_arr[ix_lo]);
    double ty = (y - y_arr[iy_lo]) / (y_arr[iy_hi] - y_arr[iy_lo]);

    double z00 = z_arr[ix_lo * ny + iy_lo];
    double z01 = z_arr[ix_lo * ny + iy_hi];
    double z10 = z_arr[ix_hi * ny + iy_lo];
    double z11 = z_arr[ix_hi * ny + iy_hi];

    double z0 = z00 + ty * (z01 - z00);
    double z1 = z10 + ty * (z11 - z10);
    return z0 + tx * (z1 - z0);
}

double moving_average(double *window, int size, double new_val, int *idx) {
    if (!window || size <= 0 || !idx) return new_val;
    window[*idx] = new_val;
    *idx = (*idx + 1) % size;
    double sum = 0.0;
    int i;
    for (i = 0; i < size; i++) sum += window[i];
    return sum / (double)size;
}
