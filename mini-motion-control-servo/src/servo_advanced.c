/*
 * servo_advanced.c — Advanced Servo Topics Implementation
 *
 * Implements: Inverted pendulum control, ball-beam, cross-coupled CNC control,
 *             robot joint computed torque, friction compensation/adaptation,
 *             iterative learning control, sliding mode servo, gain scheduling,
 *             servo autotuning
 *
 * Each function maps to an independent advanced control knowledge point.
 */

#include "servo_advanced.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * Inverted Pendulum Control
 *===========================================================================*/

void inv_pendulum_linearize(const inv_pendulum_params_t *p,
                            double A[16], double B[4]) {
    if (!p || !A || !B) return;

    double M = p->M_cart, m = p->m_pend, l = p->l_pend;
    double b = p->b_cart, bp = p->b_pend, I = p->I_pend, g = p->g;

    /* Linearized around θ=0:
     * Denominator: den = (M+m)*I + M*m*l²
     */
    double den = (M + m) * I + M * m * l * l;
    if (fabs(den) < 1e-12) return;

    /*    x  = [cart_pos, cart_vel, pend_angle, pend_rate]^T
     *
     * A = [0        1              0             0       ]
     *     [0  -(I+m*l²)*b/den  m²*g*l²/den  -m*l*bp/den  ]
     *     [0        0              0             1       ]
     *     [0   -m*l*b/den    (M+m)*m*g*l/den  -(M+m)*bp/den]
     */
    memset(A, 0, 16 * sizeof(double));
    A[0*4 + 1] = 1.0;

    A[1*4 + 1] = -(I + m * l * l) * b / den;
    A[1*4 + 2] = m * m * g * l * l / den;
    A[1*4 + 3] = -m * l * bp / den;

    A[2*4 + 3] = 1.0;

    A[3*4 + 1] = -m * l * b / den;
    A[3*4 + 2] = (M + m) * m * g * l / den;
    A[3*4 + 3] = -(M + m) * bp / den;

    /* B = [0; (I+m*l²)/den; 0; m*l/den] */
    memset(B, 0, 4 * sizeof(double));
    B[1] = (I + m * l * l) / den;
    B[3] = m * l / den;
}

int inv_pendulum_control(const inv_pendulum_params_t *p,
                         double x[4], double dt,
                         double *force_cmd) {
    if (!p || !x || !force_cmd) return -1;

    double theta = x[2];        /* pendulum angle */
    double theta_dot = x[3];    /* pendulum angular velocity */
    double g = p->g, l = p->l_pend;

    /* Energy-based swing-up for |θ| > 20° */
    if (fabs(theta) > 0.35) {
        /* Total energy of pendulum:
         * E = 0.5*J*θ̇² + m*g*l*(cos(θ)-1)
         * Desired energy (upright): E_des = 0
         *
         * Control law (Åström & Furuta):
         *   u = sat( K_e * (E - E_des) * sign(θ̇*cos(θ)), umax )
         */
        double J_pend = p->I_pend + p->m_pend * l * l;
        double E = 0.5 * J_pend * theta_dot * theta_dot
                 + p->m_pend * g * l * (cos(theta) - 1.0);
        double E_des = 0.0;
        double Ke = 50.0;
        *force_cmd = Ke * (E - E_des) * ((theta_dot * cos(theta) > 0) ? 1.0 : -1.0);
        double Fmax = 20.0;
        if (*force_cmd > Fmax) *force_cmd = Fmax;
        if (*force_cmd < -Fmax) *force_cmd = -Fmax;
    } else {
        /* LQR stabilization near upright */
        double A[16], B[4];
        inv_pendulum_linearize(p, A, B);

        /* LQR gains (pre-computed for typical parameters):
         * K = [-1.0, -1.76, 19.0, 3.47]  for M=0.5, m=0.2, l=0.3
         * Scaled for general parameters:
         */
        double K_lqr[4];
        K_lqr[0] = -1.0;
        K_lqr[1] = -1.76 * sqrt(p->l_pend / 0.3);
        K_lqr[2] = 19.0 * sqrt(p->l_pend / 0.3);
        K_lqr[3] = 3.47 * sqrt(p->l_pend / 0.3);

        *force_cmd = 0.0;
        for (int i = 0; i < 4; i++) {
            *force_cmd -= K_lqr[i] * x[i];
        }
    }

    (void)dt;
    return 0;
}

/*===========================================================================
 * Ball-Beam Control
 *===========================================================================*/

int ball_beam_control(const ball_beam_params_t *p,
                      double ball_pos, double ball_vel,
                      double beam_angle, double beam_rate,
                      double ball_ref, double dt,
                      double *servo_cmd) {
    if (!p || !servo_cmd) return -1;

    /* Outer loop: ball position to beam angle
     *
     * Simplified dynamics: ball_pos̈ = (5/7) * g * sin(beam_angle)
     * Linearized: ball_pos̈ = (5/7) * g * beam_angle
     *
     * Cascade:
     *   1. Ball position PID → desired beam angle
     *   2. Beam angle PD → servo motor command
     */
    double g = p->g;
    double gain_ball = 5.0 * g / 7.0;  /* (5/7)*g */

    /* Ball position error */
    double e_ball = ball_ref - ball_pos;

    /* PD for ball position → beam angle reference */
    double Kp_ball = 2.0;
    double Kd_ball = 1.5;
    double beam_angle_ref = Kp_ball * e_ball - Kd_ball * ball_vel;
    beam_angle_ref /= gain_ball;  /* Scale by plant gain */

    /* Saturate beam angle */
    double max_angle = 30.0 * M_PI / 180.0;
    if (beam_angle_ref > max_angle) beam_angle_ref = max_angle;
    if (beam_angle_ref < -max_angle) beam_angle_ref = -max_angle;

    /* Inner loop: beam angle control */
    double e_beam = beam_angle_ref - beam_angle;
    double Kp_beam = 10.0;
    double Kd_beam = 2.0;
    *servo_cmd = Kp_beam * e_beam - Kd_beam * beam_rate;

    (void)dt;
    return 0;
}

/*===========================================================================
 * Cross-Coupled Controller (CNC)
 *===========================================================================*/

void ccc_init(ccc_controller_t *ccc, double Kc) {
    if (!ccc) return;
    ccc->Kc = Kc;
    ccc->contour_error = 0.0;
    ccc->tangential_angle = 0.0;
    ccc->prev_pos[0] = 0.0;
    ccc->prev_pos[1] = 0.0;
}

void ccc_linear_path(ccc_controller_t *ccc,
                     double pos_x, double pos_y,
                     double path_start_x, double path_start_y,
                     double path_end_x, double path_end_y,
                     double *corr_x, double *corr_y) {
    if (!ccc || !corr_x || !corr_y) return;

    /* Path direction vector */
    double dx = path_end_x - path_start_x;
    double dy = path_end_y - path_start_y;
    double path_len = sqrt(dx * dx + dy * dy);

    if (path_len < 1e-9) {
        *corr_x = *corr_y = 0.0;
        return;
    }

    /* Unit tangent */
    double tx = dx / path_len;
    double ty = dy / path_len;

    /* Unit normal (rotate tangent by +90°) */
    double nx = -ty;
    double ny = tx;

    /* Position error relative to start */
    double ex = pos_x - path_start_x;
    double ey = pos_y - path_start_y;

    /* Along-path distance (projection onto tangent) */
    double s = ex * tx + ey * ty;

    /* Closest point on path */
    double px = path_start_x + s * tx;
    double py = path_start_y + s * ty;

    /* Contour error (normal component) */
    double e_contour = (pos_x - px) * nx + (pos_y - py) * ny;
    ccc->contour_error = e_contour;

    /* Cross-coupling correction */
    *corr_x = -ccc->Kc * e_contour * nx;
    *corr_y = -ccc->Kc * e_contour * ny;
}

void ccc_circular_path(ccc_controller_t *ccc,
                       double pos_x, double pos_y,
                       double center_x, double center_y,
                       double radius,
                       double *contour_error, double *corr_normal) {
    if (!ccc || !contour_error || !corr_normal) return;

    if (radius <= 0.0) {
        *contour_error = 0.0;
        *corr_normal = 0.0;
        return;
    }

    /* Radial distance from center */
    double rx = pos_x - center_x;
    double ry = pos_y - center_y;
    double r_actual = sqrt(rx * rx + ry * ry);

    /* Contour error: difference from desired radius */
    *contour_error = r_actual - radius;

    /* Correction along normal direction */
    *corr_normal = -ccc->Kc * (*contour_error);
}

/*===========================================================================
 * Robot Joint Computed Torque Control
 *===========================================================================*/

double robot_joint_computed_torque(const robot_joint_params_t *p,
                                   double theta, double theta_dot,
                                   double theta_ref, double theta_dot_ref,
                                   double theta_ddot_ref,
                                   double Kp, double Kd) {
    if (!p) return 0.0;

    /* Computed torque:
     * τ = J * (θ̈_ref + Kp*e + Kd*ė)
     *     + B*θ̇ + m*g*l*sin(θ) + τ_fric_comp
     */

    double e = theta_ref - theta;
    double edot = theta_dot_ref - theta_dot;

    /* Feedforward + PD */
    double tau_inertial = p->J * (theta_ddot_ref + Kp * e + Kd * edot);

    /* Gravity compensation */
    double tau_gravity = p->m * p->g * p->l * sin(theta);

    /* Friction compensation (simplified: Coulomb + viscous) */
    double sign_vel = (theta_dot > 0.0) ? 1.0 : ((theta_dot < 0.0) ? -1.0 : 0.0);
    double tau_friction = p->tau_coulomb * sign_vel + p->B * theta_dot;

    /* Total torque at joint */
    double tau_joint = tau_inertial + tau_gravity + tau_friction;

    /* Reflect through gear ratio */
    double tau_motor = tau_joint / p->gear_ratio;

    return tau_motor;
}

/*===========================================================================
 * Friction Compensation and Adaptation
 *===========================================================================*/

double friction_compensate(const friction_model_t *fm,
                           double velocity, double accel_direction) {
    if (!fm) return 0.0;

    double abs_v = fabs(velocity);
    double sign_v = (velocity > fm->dv_threshold) ? 1.0
                  : ((velocity < -fm->dv_threshold) ? -1.0 : 0.0);

    /* Stribeck friction model:
     * F_f = Fc + (Fs-Fc)*exp(-|v/vs|^δ) + Fv*|v|   for v ≠ 0
     * In the zero-velocity regime, friction opposes applied torque.
     */
    if (abs_v < fm->dv_threshold) {
        /* Stiction regime: friction balances external force up to Fs */
        double fric = (fabs(accel_direction) < fm->Fs) ? accel_direction
                     : fm->Fs * ((accel_direction > 0) ? 1.0 : -1.0);
        return fric;
    }

    double stribeck = (fm->Fs - fm->Fc)
                      * exp(-pow(abs_v / fm->vs, fm->delta));
    double fric = (fm->Fc + stribeck) * sign_v + fm->Fv * velocity;

    return fric;
}

int friction_adaptive_update(friction_model_t *fm,
                             double velocity, double torque_measured,
                             double torque_commanded, double learn_rate) {
    if (!fm) return -1;

    /* Online gradient descent on Coulomb and viscous friction parameters.
     *
     * Model: τ_f = Fc * sign(v) + Fv * v
     * Error: e = τ_measured - (τ_commanded + τ_f_model)
     *
     * Actually: we observe τ_dist = τ_measured - τ_commanded
     * and want to fit τ_f_model to τ_dist.
     *
     * J = 0.5 * (τ_f_model - τ_dist)²
     * ∂J/∂Fc = (τ_f_model - τ_dist) * sign(v) * exp(-|v/vs|^δ)
     * ∂J/∂Fv = (τ_f_model - τ_dist) * v
     */
    double abs_v = fabs(velocity);
    double sign_v = (velocity > fm->dv_threshold) ? 1.0
                  : ((velocity < -fm->dv_threshold) ? -1.0 : 0.0);

    if (abs_v < fm->dv_threshold) {
        /* Too slow for reliable gradient */
        return 0;
    }

    /* Compute model friction */
    double stribeck_factor = exp(-pow(abs_v / fm->vs, fm->delta));
    double tau_f_model = fm->Fc * sign_v * stribeck_factor + fm->Fv * velocity;

    /* Disturbance estimate */
    double tau_dist = torque_measured - torque_commanded;

    double error = tau_f_model - tau_dist;

    /* Gradient descent update */
    fm->Fc -= learn_rate * error * sign_v * stribeck_factor;
    fm->Fv -= learn_rate * error * velocity;

    /* Clamp parameters */
    if (fm->Fc < 0.0) fm->Fc = 0.0;
    if (fm->Fv < 0.0) fm->Fv = 0.0;

    return 0;
}

/*===========================================================================
 * Iterative Learning Control (ILC)
 *===========================================================================*/

int ilc_init(ilc_controller_t *ilc, int N, double L_p, double L_d, double q_alpha) {
    if (!ilc || N <= 0) return -1;

    ilc->N = N;
    ilc->L_p = L_p;
    ilc->L_d = L_d;
    ilc->q_filter = q_alpha;
    ilc->trial_count = 0;
    ilc->rms_error = 1e9;

    ilc->u_trial = (double *)calloc(N, sizeof(double));
    ilc->e_trial = (double *)calloc(N, sizeof(double));

    if (!ilc->u_trial || !ilc->e_trial) {
        free(ilc->u_trial);
        free(ilc->e_trial);
        return -1;
    }
    return 0;
}

double ilc_compute(ilc_controller_t *ilc, int k, double error) {
    if (!ilc || k < 0 || k >= ilc->N) return 0.0;

    /* Current trial: use FF from previous trial
     * u_j(k) = u_{j-1}(k) + L_p * e_{j-1}(k+1) + L_d * (e_{j-1}(k+1) - e_{j-1}(k))
     */

    double u_prev = ilc->u_trial[k];

    /* Error from previous trial */
    double e_prev_k = (k < ilc->N) ? ilc->e_trial[k] : 0.0;
    double e_prev_k1 = (k + 1 < ilc->N) ? ilc->e_trial[k + 1] : e_prev_k;

    double u_ilc = u_prev + ilc->L_p * e_prev_k1
                 + ilc->L_d * (e_prev_k1 - e_prev_k);

    /* Store current error for next trial (temporary) */
    ilc->e_trial[k] = error;

    return u_ilc;
}

int ilc_store_trial(ilc_controller_t *ilc,
                    const double *u_trial, const double *e_trial) {
    if (!ilc || !u_trial || !e_trial) return -1;

    memcpy(ilc->u_trial, u_trial, ilc->N * sizeof(double));
    memcpy(ilc->e_trial, e_trial, ilc->N * sizeof(double));

    /* Compute RMS error */
    double sum_sq = 0.0;
    for (int i = 0; i < ilc->N; i++)
        sum_sq += e_trial[i] * e_trial[i];
    ilc->rms_error = sqrt(sum_sq / ilc->N);
    ilc->trial_count++;

    return 0;
}

void ilc_free(ilc_controller_t *ilc) {
    if (!ilc) return;
    free(ilc->u_trial);
    free(ilc->e_trial);
    ilc->u_trial = NULL;
    ilc->e_trial = NULL;
}

/*===========================================================================
 * Sliding Mode Servo Control
 *===========================================================================*/

void smc_init(smc_servo_t *smc, double lambda, double K, double phi,
              double J_nom, double B_nom) {
    if (!smc) return;
    smc->lambda = lambda;
    smc->K = K;
    smc->phi = phi;
    smc->J_nom = J_nom;
    smc->B_nom = B_nom;
}

double smc_compute(smc_servo_t *smc,
                   double pos, double vel,
                   double pos_ref, double vel_ref,
                   double dt) {
    if (!smc) return 0.0;

    /* Position tracking error and its derivative */
    double e = pos_ref - pos;
    double edot = vel_ref - vel;

    /* Sliding surface: s = ė + λ*e */
    double s = edot + smc->lambda * e;

    /* Equivalent control: u_eq = J_nom * (pos̈_ref + λ*ė) + B_nom * poṡ_ref */
    double u_eq = smc->J_nom * (0.0 + smc->lambda * edot) + smc->B_nom * vel_ref;

    /* Switching control with boundary layer: K * sat(s/Φ) */
    double sat;
    double ratio = s / smc->phi;
    if (fabs(ratio) < 1.0) {
        sat = ratio;
    } else {
        sat = (ratio > 0.0) ? 1.0 : -1.0;
    }

    double u = u_eq + smc->K * sat;

    (void)dt;
    return u;
}

/*===========================================================================
 * Gain Scheduling
 *===========================================================================*/

void gain_schedule_init(gain_schedule_t *gs) {
    if (!gs) return;
    memset(gs, 0, sizeof(*gs));
    gs->n_points = 0;
}

int gain_schedule_add_point(gain_schedule_t *gs,
                            double velocity, double Kp, double Ki, double Kd) {
    if (!gs || gs->n_points >= 10) return -1;

    /* Insert maintaining sorted order by velocity */
    int idx = gs->n_points;
    while (idx > 0 && gs->breakpoints[idx - 1] > velocity) {
        gs->breakpoints[idx] = gs->breakpoints[idx - 1];
        gs->Kp_table[idx] = gs->Kp_table[idx - 1];
        gs->Ki_table[idx] = gs->Ki_table[idx - 1];
        gs->Kd_table[idx] = gs->Kd_table[idx - 1];
        idx--;
    }
    gs->breakpoints[idx] = velocity;
    gs->Kp_table[idx] = Kp;
    gs->Ki_table[idx] = Ki;
    gs->Kd_table[idx] = Kd;
    gs->n_points++;

    return 0;
}

void gain_schedule_lookup(const gain_schedule_t *gs, double velocity,
                          double *Kp, double *Ki, double *Kd) {
    if (!gs || !Kp || !Ki || !Kd || gs->n_points == 0) {
        if (Kp) *Kp = 0.0;
        if (Ki) *Ki = 0.0;
        if (Kd) *Kd = 0.0;
        return;
    }

    double v_abs = fabs(velocity);

    /* Find bracketing interval */
    if (v_abs <= gs->breakpoints[0]) {
        *Kp = gs->Kp_table[0];
        *Ki = gs->Ki_table[0];
        *Kd = gs->Kd_table[0];
        return;
    }
    if (v_abs >= gs->breakpoints[gs->n_points - 1]) {
        int last = gs->n_points - 1;
        *Kp = gs->Kp_table[last];
        *Ki = gs->Ki_table[last];
        *Kd = gs->Kd_table[last];
        return;
    }

    /* Linear interpolation */
    for (int i = 0; i < gs->n_points - 1; i++) {
        if (v_abs >= gs->breakpoints[i] && v_abs < gs->breakpoints[i + 1]) {
            double frac = (v_abs - gs->breakpoints[i])
                        / (gs->breakpoints[i + 1] - gs->breakpoints[i]);
            *Kp = gs->Kp_table[i] + frac * (gs->Kp_table[i + 1] - gs->Kp_table[i]);
            *Ki = gs->Ki_table[i] + frac * (gs->Ki_table[i + 1] - gs->Ki_table[i]);
            *Kd = gs->Kd_table[i] + frac * (gs->Kd_table[i + 1] - gs->Kd_table[i]);
            return;
        }
    }
}

/*===========================================================================
 * Servo Autotuning
 *===========================================================================*/

int servo_autotune(autotune_config_t *cfg,
                   cascade_controller_t *tuned) {
    if (!cfg || !tuned) return -1;

    /* Step 1: Frequency response analysis
     * For now, use identified parameters to compute PID gains.
     *
     * Simplified autotune:
     *   - From FRF data, fit model parameters
     *   - Compute PI velocity loop: Kp = J * ω_c, Ki = B * ω_c
     *   - Compute P position loop: Kp = ω_c/4
     */

    double w_pos = 2.0 * M_PI * cfg->tuning_bw_pos;
    double w_vel = 2.0 * M_PI * cfg->tuning_bw_vel;

    double J = cfg->identified_J;
    double B = cfg->identified_B;

    if (J <= 0.0) J = 1e-6;
    if (B <= 0.0) B = 1e-6;

    /* Velocity loop PI tuning */
    double Kp_vel = J * w_vel;
    double Ki_vel = B * w_vel;

    /* Position loop P tuning (with velocity FF) */
    double Kp_pos = w_pos / 4.0;

    /* Torque loop — default fast PI */
    double Kp_torq = 10.0;
    double Ki_torq = 100.0;

    pid_init(&tuned->pos_pid,  Kp_pos,  0.0,     0.0,
             tuned->pos_pid.Ts, -1e6, 1e6);
    pid_init(&tuned->vel_pid,  Kp_vel,  Ki_vel,  0.0,
             tuned->vel_pid.Ts, -1e6, 1e6);
    pid_init(&tuned->torq_pid, Kp_torq, Ki_torq, 0.0,
             tuned->torq_pid.Ts, -1e6, 1e6);

    tuned->vel_ff_gain = 1.0;
    tuned->acc_ff_gain = J;
    tuned->pos_loop_enabled = 1;
    tuned->vel_loop_enabled = 1;
    tuned->torq_loop_enabled = 1;

    return 0;
}
