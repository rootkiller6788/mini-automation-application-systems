/**
 * @file reactor_control.c
 * @brief Process reactor control strategy implementations
 * Implements PID, cascade, feedforward, ratio, inferential, MPC,
 * gain-scheduled, split-range, Smith predictor, MRAC, fuzzy, STR.
 */
#include "reactor_control.h"
#include "process_utils.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ========== L2: PID Controller ========== */

void pid_init(pid_controller_t *pid, double kp, double ki, double kd,
              double out_min, double out_max, double sample_time) {
    if (!pid) return;
    memset(pid, 0, sizeof(pid_controller_t));
    pid->kp = kp; pid->ki = ki; pid->kd = kd;
    pid->output_min = out_min; pid->output_max = out_max;
    pid->integral_min = out_min; pid->integral_max = out_max;
    pid->sample_time = sample_time;
    pid->filter_coeff = 0.1;
    pid->auto_mode = 1;
}

double pid_update(pid_controller_t *pid, double measurement) {
    if (!pid) return 0.0;
    if (!pid->auto_mode) return pid->manual_output;
    double error = pid->setpoint - measurement;
    /* Proportional */
    double p_term = pid->kp * error;
    /* Integral with anti-windup */
    pid->integral += pid->ki * error * pid->sample_time;
    if (pid->integral > pid->integral_max) pid->integral = pid->integral_max;
    if (pid->integral < pid->integral_min) pid->integral = pid->integral_min;
    /* Derivative with filtering */
    double d_raw = (error - pid->prev_error) / pid->sample_time;
    pid->prev_filtered = pid->filter_coeff * d_raw +
                         (1.0 - pid->filter_coeff) * pid->prev_filtered;
    double d_term = pid->kd * pid->prev_filtered;
    pid->prev_error = error;
    double output = p_term + pid->integral + d_term;
    if (output > pid->output_max) output = pid->output_max;
    if (output < pid->output_min) output = pid->output_min;
    return output;
}

double pid_update_2dof(pid_controller_t *pid, double measurement,
                       double sp_weight_p, double sp_weight_d) {
    if (!pid || !pid->auto_mode) return pid->manual_output;
    /* 2-DOF PID: setpoint weighting on P and D terms */
    double error = pid->setpoint - measurement;
    double sp_err = sp_weight_p * pid->setpoint - measurement;
    double p_term = pid->kp * sp_err;
    pid->integral += pid->ki * error * pid->sample_time;
    if (pid->integral > pid->integral_max) pid->integral = pid->integral_max;
    if (pid->integral < pid->integral_min) pid->integral = pid->integral_min;
    double d_sp_err = sp_weight_d * pid->setpoint - measurement;
    double d_raw = (d_sp_err - pid->prev_error) / pid->sample_time;
    pid->prev_filtered = pid->filter_coeff * d_raw +
                         (1.0 - pid->filter_coeff) * pid->prev_filtered;
    double d_term = pid->kd * pid->prev_filtered;
    pid->prev_error = d_sp_err;
    double out = p_term + pid->integral + d_term;
    if (out > pid->output_max) out = pid->output_max;
    if (out < pid->output_min) out = pid->output_min;
    return out;
}

void pid_reset(pid_controller_t *pid) {
    if (!pid) return;
    pid->integral = 0;
    pid->prev_error = 0;
    pid->prev_filtered = 0;
}

void pid_set_manual(pid_controller_t *pid, double manual_output) {
    if (!pid) return;
    pid->auto_mode = 0;
    pid->manual_output = manual_output;
}

void pid_set_auto(pid_controller_t *pid) {
    if (!pid) return;
    pid->auto_mode = 1;
}

void pid_ziegler_nichols_open_loop(double K, double tau, double theta, pid_controller_t *pid) {
    if (!pid || tau <= 0) return;
    pid->kp = 1.2 * tau / (K * theta);
    pid->ki = pid->kp / (2.0 * theta);
    pid->kd = pid->kp * 0.5 * theta;
    pid->integral = 0; pid->prev_error = 0; pid->prev_filtered = 0;
}

void pid_ziegler_nichols_closed_loop(double Ku, double Pu, pid_controller_t *pid) {
    if (!pid || Pu <= 0) return;
    pid->kp = 0.6 * Ku;
    pid->ki = 1.2 * Ku / Pu;
    pid->kd = 0.075 * Ku * Pu;
    pid->integral = 0; pid->prev_error = 0; pid->prev_filtered = 0;
}

void pid_cohen_coon(double K, double tau, double theta, pid_controller_t *pid) {
    if (!pid || tau <= 0) return;
    double r = theta / tau;
    pid->kp = (1.35 / K) * (1.0 + 0.185 * r) / r;
    pid->ki = pid->kp / (theta * (2.5 + 0.46 * r) / (1.0 + 0.13 * r));
    pid->kd = pid->kp * theta * (0.37 + 0.1 * r) / (1.0 + 0.47 * r);
    pid->integral = 0; pid->prev_error = 0; pid->prev_filtered = 0;
}

void pid_imc_tuning(double K, double tau, double theta, double lambda, pid_controller_t *pid) {
    if (!pid || tau <= 0) return;
    double tc = lambda > 0 ? lambda : tau;
    pid->kp = (tau + theta/2.0) / (K * (tc + theta/2.0));
    pid->ki = pid->kp / (tau + theta/2.0);
    pid->kd = pid->kp * tau * theta / (2.0 * tau + theta);
    pid->integral = 0; pid->prev_error = 0; pid->prev_filtered = 0;
}

void pid_amigo_tuning(double K, double tau, double theta, pid_controller_t *pid) {
    if (!pid || tau <= 0) return;
    /* AMIGO: Approximate M-constrained Integral Gain Optimization (Astrom & Hagglund) */
    double L = theta;
    pid->kp = (0.15 + 0.35*tau/L - 0.25*(tau/L)*(tau/L)/((1.0+tau/L)*(1.0+tau/L))) / K;
    double Ti = 0.35*L + 13.0*L*tau*tau/(tau*tau + 12.0*L*tau + 7.0*L*L);
    pid->ki = pid->kp / Ti;
    pid->kd = pid->kp * (0.22*L + 0.4*L*tau/(tau + 0.1*L));
    pid->integral = 0; pid->prev_error = 0; pid->prev_filtered = 0;
}

/* ========== L3: Advanced Control Algorithms ========== */

void cascade_init(cascade_controller_t *cc, double primary_sp,
                  double pkp, double pki, double pkd,
                  double skp, double ski, double skd, double dt) {
    if (!cc) return;
    memset(cc, 0, sizeof(cascade_controller_t));
    cc->primary_setpoint = primary_sp;
    pid_init(&cc->primary, pkp, pki, pkd, -100, 100, dt);
    pid_init(&cc->secondary, skp, ski, skd, -100, 100, dt);
    cc->primary.setpoint = primary_sp;
}

double cascade_update(cascade_controller_t *cc, double primary_pv, double secondary_pv) {
    if (!cc) return 0;
    cc->primary_pv = primary_pv;
    cc->secondary_pv = secondary_pv;
    cc->secondary_setpoint = pid_update(&cc->primary, primary_pv);
    cc->secondary.setpoint = cc->secondary_setpoint;
    cc->secondary_output = pid_update(&cc->secondary, secondary_pv);
    return cc->secondary_output;
}

void feedforward_init(feedforward_controller_t *ff,
                      double fkp, double fki, double fkd,
                      double ffg, double ffl, double fflag, double dt) {
    if (!ff) return;
    memset(ff, 0, sizeof(feedforward_controller_t));
    pid_init(&ff->feedback, fkp, fki, fkd, -100, 100, dt);
    ff->ff_gain = ffg;
    ff->ff_lead = ffl;
    ff->ff_lag = fflag;
    ff->sample_time = dt;
}

double feedforward_update(feedforward_controller_t *ff,
                          double measurement, double setpoint,
                          double disturbance) {
    if (!ff) return 0;
    /* Feedforward: lead-lag filter on disturbance */
    double ff_out;
    if (ff->ff_lag > 0) {
        ff_out = ff->ff_gain * (ff->ff_lead * (disturbance - ff->prev_ff_input) / ff->sample_time
                 + disturbance - ff->prev_ff_output) / (ff->ff_lag / ff->sample_time + 1.0);
        ff->prev_ff_output += (ff_out - ff->prev_ff_output) * ff->sample_time / (ff->ff_lag + ff->sample_time);
    } else {
        ff_out = ff->ff_gain * disturbance;
    }
    ff->prev_ff_input = disturbance;
    /* Feedback correction */
    ff->feedback.setpoint = setpoint;
    double fb_out = pid_update(&ff->feedback, measurement);
    return ff_out + fb_out;
}

void ratio_init(ratio_controller_t *rc, double ratio_sp,
                double fkp, double fki, double fkd, double dt) {
    if (!rc) return;
    memset(rc, 0, sizeof(ratio_controller_t));
    rc->ratio_setpoint = ratio_sp;
    pid_init(&rc->flow_pid, fkp, fki, fkd, -100, 100, dt);
}

double ratio_update(ratio_controller_t *rc, double wild_flow, double controlled_flow) {
    if (!rc) return 0;
    rc->wild_flow = wild_flow;
    rc->controlled_flow_sp = wild_flow * rc->ratio_setpoint;
    rc->flow_pid.setpoint = rc->controlled_flow_sp;
    return pid_update(&rc->flow_pid, controlled_flow);
}

void gain_schedule_init(gain_scheduled_t *gs, int n_regions,
                        const double *schedule_pts, const pid_controller_t *pids,
                        double blend_width, double dt) {
    if (!gs || !schedule_pts || !pids || n_regions < 1) return;
    gs->n_schedules = n_regions;
    gs->schedule_points = (double*)malloc(n_regions * sizeof(double));
    gs->controllers = (pid_controller_t*)malloc(n_regions * sizeof(pid_controller_t));
    if (!gs->schedule_points || !gs->controllers) return;
    memcpy(gs->schedule_points, schedule_pts, n_regions * sizeof(double));
    memcpy(gs->controllers, pids, n_regions * sizeof(pid_controller_t));
    gs->blend_width = blend_width;
    gs->current_region = 0;
}

double gain_schedule_update(gain_scheduled_t *gs, double measurement,
                            double setpoint, double schedule_var) {
    if (!gs || gs->n_schedules < 1) return 0;
    gs->current_schedule_var = schedule_var;
    /* Find region */
    int region = 0;
    for (int i = 0; i < gs->n_schedules - 1; i++)
        if (schedule_var >= gs->schedule_points[i]) region = i;
    gs->current_region = region;
    gs->controllers[region].setpoint = setpoint;
    double u1 = pid_update(&gs->controllers[region], measurement);
    /* Blend with adjacent region if near boundary */
    if (region < gs->n_schedules - 1) {
        double dist = gs->schedule_points[region + 1] - gs->schedule_points[region];
        if (dist > 0 && fabs(schedule_var - gs->schedule_points[region]) < gs->blend_width * dist) {
            gs->controllers[region + 1].setpoint = setpoint;
            double u2 = pid_update(&gs->controllers[region + 1], measurement);
            double alpha = fabs(schedule_var - gs->schedule_points[region]) / (gs->blend_width * dist);
            if (alpha > 1) alpha = 1;
            return u1 * (1 - alpha) + u2 * alpha;
        }
    }
    return u1;
}

void split_range_init(split_range_controller_t *src,
                      double kp, double ki, double kd,
                      double split_point, int heat_act, int cool_act, double dt) {
    if (!src) return;
    memset(src, 0, sizeof(split_range_controller_t));
    pid_init(&src->controller, kp, ki, kd, -100, 100, dt);
    src->split_point = split_point;
    src->heating_action = heat_act;
    src->cooling_action = cool_act;
}

void split_range_update(split_range_controller_t *src,
                        double measurement, double setpoint,
                        double *heat_out, double *cool_out) {
    if (!src || !heat_out || !cool_out) return;
    src->controller.setpoint = setpoint;
    double u = pid_update(&src->controller, measurement);
    if (u > src->split_point) {
        *heat_out = 0;
        *cool_out = (u - src->split_point) / (100.0 - src->split_point) * 100.0;
        if (src->cooling_action < 0) *cool_out = 100.0 - *cool_out;
    } else {
        *cool_out = 0;
        *heat_out = u / src->split_point * 100.0;
        if (src->heating_action < 0) *heat_out = 100.0 - *heat_out;
    }
}

/* MPC config */
void mpc_config_init(mpc_config_t *mpc, int ns, int ni, int no, int Np, int Nc, double dt) {
    if (!mpc) return;
    memset(mpc, 0, sizeof(mpc_config_t));
    mpc->n_states = ns; mpc->n_inputs = ni; mpc->n_outputs = no;
    mpc->prediction_horizon = Np; mpc->control_horizon = Nc;
    mpc->sample_time = dt;
    mpc->Q = (double*)calloc(no * no, sizeof(double));
    mpc->R = (double*)calloc(ni * ni, sizeof(double));
    mpc->A = (double*)calloc(ns * ns, sizeof(double));
    mpc->B = (double*)calloc(ns * ni, sizeof(double));
    mpc->C = (double*)calloc(no * ns, sizeof(double));
    mpc->input_min = (double*)calloc(ni, sizeof(double));
    mpc->input_max = (double*)calloc(ni, sizeof(double));
    mpc->input_rate_min = (double*)calloc(ni, sizeof(double));
    mpc->input_rate_max = (double*)calloc(ni, sizeof(double));
    if (mpc->Q) for (int i = 0; i < no; i++) mpc->Q[i*no+i] = 1.0;
    if (mpc->R) for (int i = 0; i < ni; i++) mpc->R[i*ni+i] = 0.1;
    if (mpc->input_max) for (int i = 0; i < ni; i++) mpc->input_max[i] = 100;
    if (mpc->input_min) for (int i = 0; i < ni; i++) mpc->input_min[i] = -100;
}

int mpc_compute(const mpc_config_t *mpc, const double *current_state,
                const double *reference, const double *prev_input,
                double *optimal_input, double *predicted_outputs) {
    if (!mpc || !current_state || !reference || !optimal_input) return -1;
    int ns = mpc->n_states, ni = mpc->n_inputs, no = mpc->n_outputs;
    int Np = mpc->prediction_horizon;
    /* Simplified unconstrained MPC: K_mpc = (B'*Q*B + R)^{-1} * B'*Q */
    /* For now, use deadbeat-like approach: one-step ahead prediction */
    double x_pred[16]; /* assume max 16 states */
    if (mpc->A && mpc->B) {
        mat_vec_mul(mpc->A, current_state, x_pred, ns, ns);
        for (int i = 0; i < ns; i++) {
            double bu = 0;
            for (int j = 0; j < ni; j++)
                bu += mpc->B[i * ni + j] * (prev_input ? prev_input[j] : 0);
            x_pred[i] += bu;
        }
    }
    /* Simple unconstrained control: minimize tracking error */
    for (int j = 0; j < ni; j++) {
        optimal_input[j] = 0;
        if (mpc->C && reference) {
            for (int k = 0; k < no; k++) {
                double yk = 0;
                for (int i = 0; i < ns; i++)
                    yk += mpc->C[k * ns + i] * x_pred[i];
                double ek = reference[k] - yk;
                for (int i = 0; i < ns; i++)
                    optimal_input[j] += ek * mpc->C[k * ns + i] * mpc->B[i * ni + j] * mpc->Q[k * no + k];
            }
        }
        if (mpc->R) optimal_input[j] /= (mpc->R[j * ni + j] + 1e-6);
    }
    /* Apply constraints */
    for (int j = 0; j < ni; j++) {
        if (mpc->input_max && optimal_input[j] > mpc->input_max[j])
            optimal_input[j] = mpc->input_max[j];
        if (mpc->input_min && optimal_input[j] < mpc->input_min[j])
            optimal_input[j] = mpc->input_min[j];
    }
    return 0;
}

void mpc_config_free(mpc_config_t *mpc) {
    if (!mpc) return;
    free(mpc->Q); free(mpc->R); free(mpc->A); free(mpc->B); free(mpc->C);
    free(mpc->input_min); free(mpc->input_max);
    free(mpc->input_rate_min); free(mpc->input_rate_max);
    memset(mpc, 0, sizeof(mpc_config_t));
}

/* ========== L4: CSTR-Specific Control ========== */

double cstr_temp_control(pid_controller_t *pid, double reactor_temp, double setpoint_temp) {
    if (!pid) return 300.0;
    pid->setpoint = setpoint_temp;
    return pid_update(pid, reactor_temp);
}

double cstr_conc_control(pid_controller_t *pid, double conc_meas, double conc_sp,
                         double base_flow, double flow_min, double flow_max) {
    if (!pid) return base_flow;
    pid->setpoint = conc_sp;
    double correction = pid_update(pid, conc_meas);
    double flow = base_flow + correction;
    if (flow > flow_max) flow = flow_max;
    if (flow < flow_min) flow = flow_min;
    return flow;
}

void cstr_cascade_init(cstr_cascade_t *ctrl, double temp_sp,
                       double pkp, double pki, double pkd,
                       double skp, double ski, double skd, double dt) {
    if (!ctrl) return;
    memset(ctrl, 0, sizeof(cstr_cascade_t));
    cascade_init(&ctrl->cascade, temp_sp, pkp, pki, pkd, skp, ski, skd, dt);
}

double cstr_cascade_update(cstr_cascade_t *ctrl, double reactor_temp, double jacket_temp) {
    if (!ctrl) return 0;
    ctrl->reactor_temp = reactor_temp;
    ctrl->jacket_temp = jacket_temp;
    ctrl->jacket_valve_position = cascade_update(&ctrl->cascade, reactor_temp, jacket_temp);
    return ctrl->jacket_valve_position;
}

int cstr_runaway_check(double temperature, double temp_rate,
                       double max_temp, double max_rate, double *emergency_action) {
    int level = 0;
    if (temperature > max_temp * 0.95) level = 1;
    if (temperature > max_temp) level = 2;
    if (temp_rate > max_rate) level = (level > 1) ? 3 : 2;
    if (emergency_action) {
        switch (level) {
        case 0: *emergency_action = 0; break;
        case 1: *emergency_action = 25.0; break;
        case 2: *emergency_action = 75.0; break;
        case 3: *emergency_action = 100.0; break;
        }
    }
    return level;
}

/* ========== L5: Performance Metrics ========== */

double compute_iae(const double *error, int n, double dt) {
    if (!error || n <= 0) return 0;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += fabs(error[i]);
    return sum * dt;
}

double compute_ise(const double *error, int n, double dt) {
    if (!error || n <= 0) return 0;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += error[i] * error[i];
    return sum * dt;
}

double compute_itae(const double *error, const double *time, int n) {
    if (!error || !time || n <= 0) return 0;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += time[i] * fabs(error[i]);
    return sum;
}

double compute_tv(const double *control, int n) {
    if (!control || n <= 1) return 0;
    double sum = 0;
    for (int i = 1; i < n; i++) sum += fabs(control[i] - control[i-1]);
    return sum;
}

double compute_settling_time(const double *response, const double *time,
                             int n, double final_val, double pct) {
    if (!response || !time || n <= 0) return -1;
    double band = pct / 100.0 * fabs(final_val);
    double lo = final_val - band, hi = final_val + band;
    double ts = -1;
    for (int i = n - 1; i >= 0; i--) {
        if (response[i] < lo || response[i] > hi) {
            if (i + 1 < n) ts = time[i + 1];
            break;
        }
    }
    return ts;
}

double compute_overshoot(const double *response, int n, double final_val) {
    if (!response || n <= 0) return 0;
    double peak = response[0];
    for (int i = 1; i < n; i++)
        if (response[i] > peak) peak = response[i];
    if (final_val <= 0) return 0;
    return (peak - final_val) / final_val * 100.0;
}

double compute_steady_state_error(double setpoint, double final_val) {
    return fabs(setpoint - final_val);
}

/* ========== L6: Reactor Control Benchmarks ========== */

int cstr_simulate_pid_control(cstr_state_t *state, const double *c_in, double t_in,
                              const reaction_t *reactions, int n_rxn, int n_species,
                              const thermo_props_t *props, pid_controller_t *pid,
                              double setpoint, double dt, int n_steps,
                              double *temp_hist, double *jacket_hist, double *out_hist) {
    if (!state || !reactions || !props || !pid) return -1;
    for (int k = 0; k < n_steps; k++) {
        double u = cstr_temp_control(pid, state->temperature, setpoint);
        state->coolant_temp = u;
        cstr_rk4_step(state, c_in, t_in, reactions, n_rxn, n_species, props, dt);
        if (temp_hist) temp_hist[k] = state->temperature;
        if (jacket_hist) jacket_hist[k] = state->coolant_temp;
        if (out_hist) out_hist[k] = u;
    }
    return 0;
}

int cstr_simulate_cascade_control(cstr_state_t *state, const double *c_in, double t_in,
                                  const reaction_t *reactions, int n_rxn, int n_species,
                                  const thermo_props_t *props, cstr_cascade_t *ctrl,
                                  double dt, int n_steps,
                                  double *temp_hist, double *jacket_hist, double *valve_hist) {
    if (!state || !reactions || !props || !ctrl) return -1;
    for (int k = 0; k < n_steps; k++) {
        double valve = cstr_cascade_update(ctrl, state->temperature, state->coolant_temp);
        state->coolant_temp = 280.0 + 80.0 * valve / 100.0;
        cstr_rk4_step(state, c_in, t_in, reactions, n_rxn, n_species, props, dt);
        if (temp_hist) temp_hist[k] = state->temperature;
        if (jacket_hist) jacket_hist[k] = state->coolant_temp;
        if (valve_hist) valve_hist[k] = valve;
    }
    return 0;
}

/* MRAC */
void mrac_init(mrac_controller_t *mrac, double ref_pole, double ref_gain, double adapt_gain) {
    if (!mrac) return;
    memset(mrac, 0, sizeof(mrac_controller_t));
    mrac->reference_model_a = ref_pole;
    mrac->reference_model_b = ref_gain;
    mrac->adaptation_gain = adapt_gain;
}

double mrac_update(mrac_controller_t *mrac, double measurement, double setpoint, double dt) {
    if (!mrac) return 0;
    double ym = mrac->prev_ref_output;
    /* Reference model: ym_dot = -a*ym + b*r */
    double ym_dot = -mrac->reference_model_a * ym + mrac->reference_model_b * setpoint;
    double ym_new = ym + ym_dot * dt;
    double error = measurement - ym_new;
    /* Simple gradient adaptation */
    mrac->theta[0] += mrac->adaptation_gain * error * measurement * dt;
    mrac->theta[1] += mrac->adaptation_gain * error * setpoint * dt;
    double u = mrac->theta[0] * measurement + mrac->theta[1] * setpoint;
    mrac->prev_error = error;
    mrac->prev_input = u;
    mrac->prev_output = measurement;
    mrac->prev_ref_output = ym_new;
    return u;
}

/* ========== L8: Advanced Control ========== */

void smith_predictor_init(smith_predictor_t *sp, double kp, double ki, double kd,
                          double pg, double pt, double pdt, double dt) {
    if (!sp) return;
    memset(sp, 0, sizeof(smith_predictor_t));
    pid_init(&sp->primary_pid, kp, ki, kd, -100, 100, dt);
    sp->process_gain = pg;
    sp->process_tau = pt;
    sp->process_deadtime = pdt;
    sp->delay_steps = (int)(pdt / dt) + 1;
    sp->delay_buffer = (double*)calloc(sp->delay_steps, sizeof(double));
    sp->delay_index = 0;
}

double smith_predictor_update(smith_predictor_t *sp, double measurement, double setpoint) {
    if (!sp) return 0;
    /* Delay-free model prediction */
    if (sp->delay_buffer) {
        sp->delay_buffer[sp->delay_index] = sp->model_output_nodelay;
        sp->delay_index = (sp->delay_index + 1) % sp->delay_steps;
    }
    /* Model update (simple first-order) */
    double u = sp->primary_pid.manual_output;
    sp->model_output_nodelay += (sp->process_gain * u - sp->model_output_nodelay)
                                * sp->primary_pid.sample_time / sp->process_tau;
    /* Delayed prediction */
    double delayed_pred = sp->delay_buffer ? sp->delay_buffer[sp->delay_index] : 0;
    /* Corrected measurement (subtract model, add prediction) */
    double corrected = measurement - delayed_pred + sp->model_output_nodelay;
    sp->primary_pid.setpoint = setpoint;
    u = pid_update(&sp->primary_pid, corrected);
    return u;
}

void smith_predictor_free(smith_predictor_t *sp) {
    if (!sp) return;
    free(sp->delay_buffer);
    memset(sp, 0, sizeof(smith_predictor_t));
}

/* Fuzzy controller */
void fuzzy_controller_init(fuzzy_controller_t *fc, double dt) {
    if (!fc) return;
    memset(fc, 0, sizeof(fuzzy_controller_t));
    fc->sample_time = dt;
    /* Default triangular membership centers for 7 fuzzy sets: NB,NM,NS,ZO,PS,PM,PB */
    double mf[] = {-1.0, -0.66, -0.33, 0.0, 0.33, 0.66, 1.0};
    memcpy(fc->error_mf, mf, 7 * sizeof(double));
    memcpy(fc->derror_mf, mf, 7 * sizeof(double));
    /* Simple rule table: output = -(e + de)/2 (PD-like) */
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
            fc->rule_table[i][j] = -(fc->error_mf[i] + fc->derror_mf[j]) / 2.0;
}

double fuzzy_controller_update(fuzzy_controller_t *fc, double error) {
    if (!fc) return 0;
    double de = (error - fc->prev_error) / fc->sample_time;
    fc->prev_error = error;
    /* Simplified fuzzy: weighted average of rule outputs */
    double num = 0, denom = 0;
    for (int i = 0; i < 7; i++) {
        double mu_e = exp(-(error - fc->error_mf[i]) * (error - fc->error_mf[i]) / 0.05);
        for (int j = 0; j < 7; j++) {
            double mu_de = exp(-(de - fc->derror_mf[j]) * (de - fc->derror_mf[j]) / 0.05);
            double mu = mu_e * mu_de;
            num += mu * fc->rule_table[i][j];
            denom += mu;
        }
    }
    return (denom > 1e-10) ? num / denom : 0;
}

/* Self-Tuning Regulator */
void str_init(self_tuning_regulator_t *str, int n, double lambda) {
    if (!str || n < 1) return;
    memset(str, 0, sizeof(self_tuning_regulator_t));
    str->n_params = n;
    str->forgetting_factor = lambda;
    str->theta = (double*)calloc(n, sizeof(double));
    str->P = (double*)calloc(n * n, sizeof(double));
    str->phi = (double*)calloc(n, sizeof(double));
    if (str->P) {
        for (int i = 0; i < n; i++) str->P[i * n + i] = 1000.0;
    }
}

void str_estimate(self_tuning_regulator_t *str, double input, double output) {
    if (!str || !str->phi || !str->P || !str->theta) return;
    int n = str->n_params;
    /* Update regression vector phi */
    for (int i = n - 1; i > 0; i--) str->phi[i] = str->phi[i - 1];
    str->phi[0] = output;
    if (n > 2) str->phi[n - 1] = input;
    /* RLS update */
    double *P = str->P, *phi = str->phi, *th = str->theta;
    double lambda = str->forgetting_factor;
    double P_phi[8]; /* max n=8 */
    for (int i = 0; i < n; i++) {
        P_phi[i] = 0;
        for (int j = 0; j < n; j++) P_phi[i] += P[i * n + j] * phi[j];
    }
    double denom = lambda;
    for (int i = 0; i < n; i++) denom += phi[i] * P_phi[i];
    double y_hat = 0;
    for (int i = 0; i < n; i++) y_hat += th[i] * phi[i];
    double e = output - y_hat;
    for (int i = 0; i < n; i++) th[i] += P_phi[i] * e / denom;
    /* Update P */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            P[i * n + j] = (P[i * n + j] - P_phi[i] * P_phi[j] / denom) / lambda;
    str->prev_input = input;
    str->prev_output = output;
}

double str_control(self_tuning_regulator_t *str, double setpoint,
                   double *poles, int n_poles) {
    if (!str || !str->theta) return 0;
    /* Pole-placement: compute control from estimated params */
    double u = setpoint;
    for (int i = 0; i < str->n_params && i < n_poles; i++)
        u -= str->theta[i] * str->phi[i];
    if (str->n_params > 2) u += str->theta[str->n_params - 1] * u;
    return u;
}

void str_free(self_tuning_regulator_t *str) {
    if (!str) return;
    free(str->theta); free(str->P); free(str->phi);
    memset(str, 0, sizeof(self_tuning_regulator_t));
}
