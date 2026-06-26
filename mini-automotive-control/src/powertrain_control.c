/**
 * @file powertrain_control.c
 * @brief Powertrain control ? engine model, transmission, idle speed control.
 *
 * L1: EngineModel, TransmissionModel, TorqueConverter implemented
 * L2: Engine torque lookup, idle speed regulation, gear shift strategy
 * L3: Engine maps as 2D lookup tables, mean-value engine model
 * L4: Energy balance, torque-speed characteristic
 * L5: PID idle control, map-based feedforward, gear scheduling
 * L6: Engine idle speed canonical problem, Toyota hybrid paradigm
 *
 * Ref: L. Guzzella & C. Onder, "Introduction to Modeling and Control of ICE", 2010
 * Ref: U. Kiencke & L. Nielsen, "Automotive Control Systems", 2nd ed.
 * Ref: Bosch, "Automotive Handbook", 10th ed., 2018
 */
#include "powertrain_control.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Engine Model
 * ========================================================================= */

void engine_model_init(EngineModel *eng, vehicle_type_t vtype) {
    if (!eng) return;
    memset(eng, 0, sizeof(EngineModel));
    /* Set sensible defaults based on vehicle type */
    switch (vtype) {
    case VEHICLE_TYPE_COMPACT:
        eng->J_e = 0.15; eng->V_d = 0.0016; eng->tau_e = 0.08;
        eng->eta_vol = 0.85; eng->lambda_stoich = 14.7;
        eng->heating_value = 44e6; eng->idle_target_rpm = 750.0;
        eng->T_friction_nom = 8.0;
        break;
    case VEHICLE_TYPE_SEDAN:
        eng->J_e = 0.20; eng->V_d = 0.0024; eng->tau_e = 0.09;
        eng->eta_vol = 0.87; eng->lambda_stoich = 14.7;
        eng->heating_value = 44e6; eng->idle_target_rpm = 700.0;
        eng->T_friction_nom = 10.0;
        break;
    case VEHICLE_TYPE_SUV:
        eng->J_e = 0.28; eng->V_d = 0.0035; eng->tau_e = 0.12;
        eng->eta_vol = 0.82; eng->lambda_stoich = 14.7;
        eng->heating_value = 44e6; eng->idle_target_rpm = 650.0;
        eng->T_friction_nom = 14.0;
        break;
    case VEHICLE_TYPE_TRUCK:
        eng->J_e = 0.40; eng->V_d = 0.0050; eng->tau_e = 0.15;
        eng->eta_vol = 0.78; eng->lambda_stoich = 14.7;
        eng->heating_value = 43e6; eng->idle_target_rpm = 600.0;
        eng->T_friction_nom = 22.0;
        break;
    case VEHICLE_TYPE_SPORTS:
        eng->J_e = 0.18; eng->V_d = 0.0030; eng->tau_e = 0.06;
        eng->eta_vol = 0.90; eng->lambda_stoich = 14.7;
        eng->heating_value = 44e6; eng->idle_target_rpm = 850.0;
        eng->T_friction_nom = 12.0;
        break;
    case VEHICLE_TYPE_BUS:
        eng->J_e = 0.80; eng->V_d = 0.0120; eng->tau_e = 0.25;
        eng->eta_vol = 0.75; eng->lambda_stoich = 14.7;
        eng->heating_value = 42e6; eng->idle_target_rpm = 550.0;
        eng->T_friction_nom = 50.0;
        break;
    default:
        break;
    }
    /* Default engine map: simplified 5x5 table */
    eng->map.n_rpm = 5;
    eng->map.n_thr = 5;
    eng->map.rpm_breakpoints = (double*)malloc(5 * sizeof(double));
    eng->map.throttle_breakpoints = (double*)malloc(5 * sizeof(double));
    eng->map.torque_map = (double*)malloc(25 * sizeof(double));
    if (eng->map.rpm_breakpoints) {
        eng->map.rpm_breakpoints[0] = 800.0;
        eng->map.rpm_breakpoints[1] = 2000.0;
        eng->map.rpm_breakpoints[2] = 3500.0;
        eng->map.rpm_breakpoints[3] = 5000.0;
        eng->map.rpm_breakpoints[4] = 6500.0;
    }
    if (eng->map.throttle_breakpoints) {
        eng->map.throttle_breakpoints[0] = 0.0;
        eng->map.throttle_breakpoints[1] = 0.25;
        eng->map.throttle_breakpoints[2] = 0.50;
        eng->map.throttle_breakpoints[3] = 0.75;
        eng->map.throttle_breakpoints[4] = 1.0;
    }
    /* Generate a plausible torque map (Nm) ? max torque ~180 Nm at 4000 rpm */
    if (eng->map.torque_map) {
        int i, j;
        for (i = 0; i < 5; i++) {
            double rpm = eng->map.rpm_breakpoints[i];
            /* torque curve: rising to peak at 4000 rpm, then falling */
            double factor = 1.0 - 0.3 * fabs(rpm - 4000.0) / 4000.0;
            if (factor < 0.3) factor = 0.3;
            for (j = 0; j < 5; j++) {
                double thr = eng->map.throttle_breakpoints[j];
                eng->map.torque_map[i * 5 + j] = 180.0 * factor * thr;
            }
        }
    }
    eng->map.max_torque = 180.0;
    eng->map.max_power_rpm = 4000.0;
    eng->map.fuel_cutoff_rpm = 6800.0;
}

double engine_torque_lookup(const EngineModel *eng, double rpm, double throttle) {
    if (!eng) return 0.0;
    return table_interp_2d(eng->map.rpm_breakpoints, eng->map.n_rpm,
                           eng->map.throttle_breakpoints, eng->map.n_thr,
                           eng->map.torque_map, rpm, throttle);
}

void engine_state_dx(const EngineModel *eng, const double *state,
                     double throttle, double T_load, double *dstate) {
    if (!eng || !state || !dstate) return;
    double omega_e = state[0];  /* [rad/s] */
    double T_e     = state[1];  /* [Nm] */

    /* RPM from rad/s */
    double rpm = omega_e * 60.0 / (2.0 * 3.141592653589793);

    /* Look up steady-state torque from map */
    double T_map = engine_torque_lookup(eng, rpm, throttle);

    /* Stribeck-like friction torque */
    double T_fric = eng->T_friction_nom * (0.8 + 0.2 * (omega_e / 83.78)); /* 83.78 rad/s = 800 rpm */

    /* Engine speed dynamics: J_e * d(omega)/dt = T_e - T_load - T_fric */
    dstate[0] = (T_e - T_load - T_fric) / eng->J_e;

    /* Torque production lag (first-order): tau * d(T_e)/dt = T_map - T_e */
    if (eng->tau_e > 0.001)
        dstate[1] = (T_map - T_e) / eng->tau_e;
    else
        dstate[1] = 0.0;
}

/* =========================================================================
 * Idle Speed Controller
 * ========================================================================= */

void idle_controller_init(IdleSpeedController *isc, double target_rpm,
                          const PIDGains *gains) {
    if (!isc) return;
    pid_state_init(&isc->pid, gains);
    isc->target_rpm = target_rpm;
    isc->friction_feedforward = 0.0;
    isc->accessory_load = 0.0;
    isc->is_idle = 0;
}

double idle_control_compute(IdleSpeedController *isc, double dt,
                            double current_rpm) {
    if (!isc) return 0.0;
    /* PID control of engine speed at idle */
    double throttle = pid_compute(&isc->pid, dt, isc->target_rpm, current_rpm);

    /* Add feedforward for known loads (A/C, alternator) */
    double feedforward = (isc->friction_feedforward + isc->accessory_load) / 100.0;
    throttle += feedforward;

    /* Clamp throttle to [0, 1] */
    if (throttle > 1.0) throttle = 1.0;
    if (throttle < 0.0) throttle = 0.0;

    return throttle;
}

/* =========================================================================
 * Transmission Model
 * ========================================================================= */

void transmission_init(TransmissionModel *trans, const VehicleParams *vp) {
    if (!trans || !vp) return;
    memset(trans, 0, sizeof(TransmissionModel));
    trans->efficiency = 0.90;
    int i;
    for (i = 0; i < 8 && i < vp->num_gears + 1; i++)
        trans->gear_ratios[i] = vp->gear_ratios[i];
    trans->num_gears = vp->num_gears;
    /* Default shift points (rpm) */
    for (i = 0; i < trans->num_gears && i < 8; i++) {
        trans->shift_up_rpm[i] = 3000.0 + i * 400.0;
        trans->shift_dn_rpm[i] = 1500.0 + i * 200.0;
    }
    trans->current_gear = 1;
    trans->shift_delay = 0.5;
    trans->time_since_shift = 0.0;
}

void transmission_output(const TransmissionModel *trans, double T_in,
                         double omega_in, double *T_out, double *omega_out) {
    if (!trans) return;
    double ratio = trans->gear_ratios[0] * trans->gear_ratios[trans->current_gear];
    if (T_out)    *T_out    = T_in * ratio * trans->efficiency;
    if (omega_out) *omega_out = omega_in / ratio;
}

int transmission_shift_decision(const TransmissionModel *trans, double rpm,
                                double throttle, double dt) {
    (void)dt; /* reserved for time-based shift delay logic */
    if (!trans) return 1;
    int gear = trans->current_gear;

    /* Upshift: RPM exceeds upshift threshold and not at top gear */
    if (gear > 0 && gear < trans->num_gears &&
        rpm > trans->shift_up_rpm[gear - 1] &&
        throttle > 0.1) {
        gear++;
    }
    /* Downshift: RPM below downshift threshold and not at 1st gear */
    else if (gear > 1 &&
             rpm < trans->shift_dn_rpm[gear - 1]) {
        gear--;
    }
    /* Kick-down: high throttle + low RPM = demand for acceleration */
    else if (throttle > 0.85 && gear > 1 &&
             rpm < trans->shift_up_rpm[0]) {
        gear--;
    }
    return gear;
}

/* =========================================================================
 * Torque Converter
 * ========================================================================= */

void torque_converter_init(TorqueConverter *tc) {
    if (!tc) return;
    tc->K_factor_nom = 1.0;
    tc->torque_ratio_stall = 2.0;
    tc->coupling_rpm = 1800.0;
    tc->is_locked = 0;
}

void torque_converter_output(const TorqueConverter *tc, double T_pump,
                             double omega_pump, double omega_turbine,
                             double *T_turbine) {
    if (!tc) return;
    /* Speed ratio = omega_turbine / omega_pump */
    double sr = (omega_pump > 10.0) ? omega_turbine / omega_pump : 0.0;
    sr = clamp_val(sr, 0.0, 1.0);

    /* Torque ratio: linear decay from stall (2.0) to 1.0 at coupling point */
    double tr = tc->torque_ratio_stall - (tc->torque_ratio_stall - 1.0) * sr;
    if (tr < 1.0) tr = 1.0; /* minimum torque multiplication is 1:1 (locked) */

    if (T_turbine) *T_turbine = T_pump * tr;
}

/* =========================================================================
 * Fuel and Lambda Control
 * ========================================================================= */

double fuel_flow_rate(double torque_Nm, double rpm, double bsfc_g_per_kWh) {
    /* Power [kW] = Torque [Nm] * Speed [rad/s] / 1000
     * Fuel flow [g/s] = Power [kW] * BSFC [g/kWh] / 3600 */
    double power_kW = torque_Nm * rpm * 2.0 * 3.141592653589793 / 60000.0;
    if (power_kW < 0.0) power_kW = 0.0;
    return power_kW * bsfc_g_per_kWh / 3600.0;
}

double lambda_control(double target_lambda, double measured_lambda,
                      const PIDGains *gains, double *integral_state, double dt) {
    if (!gains || !integral_state) return 0.0;
    double error = target_lambda - measured_lambda;
    *integral_state += gains->ki * error * dt;
    /* Anti-windup for lambda integrator */
    if (*integral_state > 0.3)  *integral_state = 0.3;
    if (*integral_state < -0.3) *integral_state = -0.3;
    double correction = gains->kp * error + *integral_state + gains->kd * error / dt;
    return clamp_val(correction, -1.0, 1.0);
}
