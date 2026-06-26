/*
 * servo_control.c — Servo Control Algorithm Implementations
 *
 * Implements: PID (parallel, DOM, I-PD), cascaded three-loop control,
 *             ZN/Cohen-Coon/IMC tuning, stability margins, LQR/LQI,
 *             notch filter, disturbance observer, feedforward
 *
 * Each function is an independent knowledge point with theorem reference.
 */

#include "servo_control.h"
#include "servo_model.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * Utility: clamp and sign
 *===========================================================================*/

static double clamp(double x, double lo, double hi) {
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/*===========================================================================
 * PID Controller Implementation
 *===========================================================================*/

void pid_init(pid_controller_t *pid, double Kp, double Ki, double Kd,
              double Ts, double out_min, double out_max) {
    if (!pid) return;
    pid->Kp = Kp;
    pid->Ki = Ki;
    pid->Kd = Kd;
    pid->N  = (Kd > 0.0 && Ts > 0.0) ? 10.0 * Kd / Ts : 100.0;
    pid->Td_alpha = 0.0;
    pid->b = 1.0;
    pid->Ts = Ts;
    pid->out_min = out_min;
    pid->out_max = out_max;
    pid->integ_min = out_min;
    pid->integ_max = out_max;
    pid->deriv_prev = 0.0;
    pid->integ_accum = 0.0;
    pid->error_prev = 0.0;
    pid->anti_windup = 0;   /* clamp */
    pid->backcalc_gain = 1.0;
}

void pid_reset(pid_controller_t *pid) {
    if (!pid) return;
    pid->integ_accum = 0.0;
    pid->error_prev = 0.0;
    pid->deriv_prev = 0.0;
}

double pid_update(pid_controller_t *pid, double setpoint, double measurement) {
    if (!pid) return 0.0;

    double error = setpoint - measurement;
    double Ts = pid->Ts;

    /* Proportional with setpoint weighting */
    double P = pid->Kp * (pid->b * setpoint - measurement);

    /* Integral with anti-windup clamping */
    double I = pid->integ_accum + pid->Ki * Ts * error;

    /* Derivative with low-pass filter (backward Euler discretization)
     * D(s) = Kd*s / (1 + s*Td/N)  →  D[k] tracks filtered derivative
     */
    double alpha = pid->N * Ts;
    double deriv_unfiltered = (error - pid->error_prev) / Ts;
    double D;
    if (pid->N > 0.0 && alpha > 0.0) {
        D = (pid->Kd * deriv_unfiltered + pid->deriv_prev * pid->N)
            / (1.0 + alpha);
    } else {
        D = pid->Kd * deriv_unfiltered;
    }
    pid->deriv_prev = D;

    /* Total output */
    double u_unsat = P + I + D;

    /* Saturation */
    double u = clamp(u_unsat, pid->out_min, pid->out_max);

    /* Anti-windup */
    if (pid->anti_windup == 0) {
        /* Clamping integrator */
        if (fabs(u - u_unsat) > 1e-12) {
            /* Output saturated: hold integrator */
            I = pid->integ_accum;
        }
    } else if (pid->anti_windup == 1) {
        /* Back-calculation */
        I = pid->integ_accum + pid->Ki * Ts * error
            + pid->backcalc_gain * (u - u_unsat);
    } else {
        /* Conditional integration: only integrate when not saturated */
        if (fabs(u - u_unsat) < 1e-12) {
            I = pid->integ_accum + pid->Ki * Ts * error;
        } else {
            I = pid->integ_accum;
        }
    }

    pid->integ_accum = I;
    pid->error_prev = error;

    return u;
}

double pid_update_dom(pid_controller_t *pid, double setpoint, double measurement) {
    if (!pid) return 0.0;

    /* Derivative-on-measurement: avoids derivative kick on setpoint change */
    double error = setpoint - measurement;
    double Ts = pid->Ts;

    double P = pid->Kp * error;

    /* Integral */
    double I = pid->integ_accum + pid->Ki * Ts * error;

    /* Derivative on measurement: D = -Kd * d(measurement)/dt */
    double deriv_meas = (measurement - pid->deriv_prev) / Ts;
    double D;
    double alpha = pid->N * Ts;
    if (pid->N > 0.0 && alpha > 0.0) {
        D = (-pid->Kd * deriv_meas + pid->deriv_prev * pid->N)
            / (1.0 + alpha);
    } else {
        D = -pid->Kd * deriv_meas;
    }

    /* For next iteration: store measurement for derivative */
    pid->deriv_prev = measurement;

    double u_unsat = P + I + D;
    double u = clamp(u_unsat, pid->out_min, pid->out_max);

    if (fabs(u - u_unsat) > 1e-12) {
        I = pid->integ_accum;
    }
    pid->integ_accum = I;
    pid->error_prev = error;

    return u;
}

double pid_update_ipd(pid_controller_t *pid, double setpoint, double measurement) {
    if (!pid) return 0.0;

    /* I-PD structure: setpoint only enters through integral path.
     *
     * u = Ki*∫e dt - Kp*y - Kd*dy/dt
     *
     * This gives zero overshoot for step changes (common in industrial servos).
     *
     * Reference: Åström & Hägglund, "Advanced PID Control", Ch.3.4
     */
    double error = setpoint - measurement;
    double Ts = pid->Ts;

    /* Integral acts on error */
    double I = pid->integ_accum + pid->Ki * Ts * error;

    /* P and D act on measurement only */
    double P = -pid->Kp * measurement;

    double deriv_meas = (measurement - pid->deriv_prev) / Ts;
    double D;
    double alpha = pid->N * Ts;
    if (pid->N > 0.0 && alpha > 0.0) {
        D = (-pid->Kd * deriv_meas + pid->deriv_prev * pid->N)
            / (1.0 + alpha);
    } else {
        D = -pid->Kd * deriv_meas;
    }

    pid->deriv_prev = measurement;

    double u_unsat = P + I + D;
    double u = clamp(u_unsat, pid->out_min, pid->out_max);

    if (fabs(u - u_unsat) > 1e-12) {
        I = pid->integ_accum;
    }
    pid->integ_accum = I;
    pid->error_prev = error;

    return u;
}

/*===========================================================================
 * Cascaded Three-Loop Servo Control
 *===========================================================================*/

void cascade_init(cascade_controller_t *csc, double Ts_pos,
                  double Ts_vel, double Ts_torq) {
    if (!csc) return;
    memset(csc, 0, sizeof(*csc));

    pid_init(&csc->pos_pid,  1.0, 0.0, 0.0, Ts_pos,  -1e6, 1e6);
    pid_init(&csc->vel_pid,  1.0, 0.0, 0.0, Ts_vel,  -1e6, 1e6);
    pid_init(&csc->torq_pid, 1.0, 0.0, 0.0, Ts_torq, -1e6, 1e6);

    csc->pos_loop_enabled = 1;
    csc->vel_loop_enabled = 1;
    csc->torq_loop_enabled = 1;
    csc->vel_ff_gain      = 1.0;
    csc->acc_ff_gain      = 0.0;
    csc->torq_ff_gain     = 1.0;
    csc->pos_error_limit  = 1.0;
    csc->use_pdf          = 0;
}

double cascade_update(cascade_controller_t *csc,
                      double pos_ref, double pos_meas,
                      double vel_ref_ff, double vel_meas,
                      double torq_meas) {
    if (!csc) return 0.0;

    double vel_ref = 0.0;
    double torq_ref = 0.0;

    /* Position loop → velocity reference */
    if (csc->pos_loop_enabled) {
        if (csc->use_pdf) {
            vel_ref = pid_update_ipd(&csc->pos_pid, pos_ref, pos_meas);
        } else {
            vel_ref = pid_update(&csc->pos_pid, pos_ref, pos_meas);
        }
        /* Following error limit */
        double pos_err = pos_ref - pos_meas;
        if (fabs(pos_err) > csc->pos_error_limit) {
            /* Saturate velocity reference */
            vel_ref = clamp(vel_ref, -1e4, 1e4);
        }
    }

    /* Velocity feedforward */
    vel_ref += csc->vel_ff_gain * vel_ref_ff;

    /* Velocity loop → torque reference */
    if (csc->vel_loop_enabled) {
        torq_ref = pid_update(&csc->vel_pid, vel_ref, vel_meas);
    } else {
        torq_ref = vel_ref; /* pass-through if velocity loop disabled */
    }

    /* Torque loop → voltage/current command */
    double cmd = torq_ref;
    if (csc->torq_loop_enabled) {
        cmd = pid_update(&csc->torq_pid, torq_ref, torq_meas);
    }

    return cmd;
}

void cascade_auto_tune(cascade_controller_t *csc,
                       const dc_motor_params_t *motor,
                       double desired_bw_torque_hz,
                       double desired_bw_vel_hz,
                       double desired_bw_pos_hz) {
    if (!csc || !motor) return;

    double R = motor->R, L = motor->L;
    double Kt = motor->Kt, J = motor->J, B = motor->B;
    (void)motor->Ke; /* Ke used implicitly in torque constant approximation */

    /* --- Torque (current) loop ---
     * Plant: 1/(Ls+R) → PI controller
     * Desired bandwidth ω_c,t = 2π * desired_bw_torque_hz
     * Kp = L * ω_c,  Ki = R * ω_c   (pole-zero cancellation)
     */
    double wc_t = 2.0 * M_PI * desired_bw_torque_hz;
    if (L > 0.0 && R > 0.0) {
        pid_init(&csc->torq_pid, L * wc_t, R * wc_t, 0.0,
                 csc->torq_pid.Ts, -motor->I_peak, motor->I_peak);
    }

    /* --- Velocity loop ---
     * Plant: Kt/(Js+B) ≈ Kt/(Js) with equivalent torque loop as 1st-order lag
     * PI: Kp_vel = (J*wc_v) / Kt,  Ki_vel = (B*wc_v) / Kt
     * where wc_v = 2π * desired_bw_vel_hz
     */
    double wc_v = 2.0 * M_PI * desired_bw_vel_hz;
    if (Kt > 0.0 && J > 0.0) {
        double Kp_v = J * wc_v / Kt;
        double Ki_v = B * wc_v / Kt;
        pid_init(&csc->vel_pid, Kp_v, Ki_v, 0.0,
                 csc->vel_pid.Ts, -motor->T_peak, motor->T_peak);
    }

    /* --- Position loop ---
     * With velocity loop closed, equivalent plant ≈ 1 / (τ_v*s + 1) * 1/s
     * P-only position controller: Kp_pos = 1/(4*τ_v) = wc_v/4
     */
    double wc_p = 2.0 * M_PI * desired_bw_pos_hz;
    if (desired_bw_vel_hz > 0.0) {
        pid_init(&csc->pos_pid, wc_v / 4.0, 0.0, 0.0,
                 csc->pos_pid.Ts, -motor->omega_max, motor->omega_max);
    } else {
        pid_init(&csc->pos_pid, wc_p, 0.0, 0.0,
                 csc->pos_pid.Ts, -motor->omega_max, motor->omega_max);
    }

    /* Feedforward gains */
    csc->vel_ff_gain = 1.0;
    csc->acc_ff_gain = J / Kt;
    csc->torq_ff_gain = 1.0;
}

/*===========================================================================
 * PID Tuning Rules
 *===========================================================================*/

void zn_tune(double Ku, double Tu, zn_type_t type,
             double *Kp, double *Ki, double *Kd, double Ts) {
    if (!Kp || !Ki || !Kd) return;

    switch (type) {
    case ZN_TYPE_P:
        *Kp = 0.5 * Ku;
        *Ki = 0.0;
        *Kd = 0.0;
        break;
    case ZN_TYPE_PI:
        *Kp = 0.45 * Ku;
        *Ki = (*Kp) / (Tu / 1.2);  /* Ti = Tu/1.2 */
        *Kd = 0.0;
        break;
    case ZN_TYPE_PID:
        *Kp = 0.6 * Ku;
        *Ki = (*Kp) / (Tu / 2.0);   /* Ti = Tu/2 */
        *Kd = (*Kp) * (Tu / 8.0);   /* Td = Tu/8 */
        break;
    default:
        *Kp = *Ki = *Kd = 0.0;
        break;
    }
    (void)Ts; /* Ts not used in standard ZN (continuous-time parameters) */
}

void cohen_coon_tune(double K_process, double tau_process, double theta_deadtime,
                     double Ts, double *Kp, double *Ki, double *Kd) {
    if (!Kp || !Ki || !Kd || tau_process <= 0.0) return;

    /* FOPDT: G(s) = K * exp(-θ*s) / (τ*s + 1)
     *
     * Cohen-Coon PID tuning formulas:
     *   Kc = (1/K) * (τ/θ) * (4/3 + θ/(4*τ))
     *   Ti = θ * (32 + 6*θ/τ) / (13 + 8*θ/τ)
     *   Td = θ * 4 / (11 + 2*θ/τ)
     *
     * Reference: Cohen & Coon (1953), Trans. ASME
     */
    double r = theta_deadtime / tau_process;

    if (r < 1e-6) {
        /* Negligible dead time — use simple tuning */
        *Kp = 1.0 / K_process;
        *Ki = (*Kp) / tau_process;
        *Kd = 0.0;
        return;
    }

    double Kc = (1.0 / K_process) * (1.0 / r) * (4.0 / 3.0 + r / 4.0);
    double Ti = theta_deadtime * (32.0 + 6.0 * r) / (13.0 + 8.0 * r);
    double Td = theta_deadtime * 4.0 / (11.0 + 2.0 * r);

    *Kp = Kc;
    *Ki = Kc / Ti;
    *Kd = Kc * Td;
    (void)Ts;
}

void imc_pid_tune(double K_process, double tau_process,
                  double lambda_cl, double Ts,
                  double *Kp, double *Ki, double *Kd) {
    if (!Kp || !Ki || !Kd) return;

    /* IMC PID for FOPDT: G(s) ≈ K/(τ*s+1)
     *
     * Q(s) = (τ*s+1) / (K*(λ*s+1))   // IMC controller
     * C(s) = Q/(1-GQ) = (τ*s+1) / (K*λ*s)
     *       = (τ/(K*λ)) + (1/(K*λ))*(1/s)
     *
     * So: Kp = τ/(K*λ), Ki = 1/(K*λ)
     *
     * Reference: Rivera, Morari & Skogestad (1986), IEC Proc. Des. Dev.
     */
    if (lambda_cl <= 0.0) return;

    *Kp = tau_process / (K_process * lambda_cl);
    *Ki = 1.0 / (K_process * lambda_cl);
    *Kd = 0.0;
    (void)Ts;
}

int fit_fopdt(const double *t, const double *y, int n_points,
              double step_amplitude, double y0,
              double *K, double *tau, double *theta) {
    if (!t || !y || !K || !tau || !theta || n_points < 5) return -1;

    /* Fit FOPDT from step response:
     *   1. Find steady-state value → K = (y_ss - y0) / step_amplitude
     *   2. Find time when response reaches 63.2% of steady state → τ
     *   3. Find apparent dead time → θ (time until first response)
     */

    /* Steady-state gain */
    double y_ss = y[n_points - 1];
    *K = (y_ss - y0) / step_amplitude;
    if (fabs(*K) < 1e-12) return -1;

    /* Find θ: time when y first exceeds threshold (e.g., 1% of final) */
    double threshold = y0 + 0.01 * (y_ss - y0);
    *theta = 0.0;
    for (int i = 0; i < n_points; i++) {
        if ((y_ss > y0 && y[i] > threshold) ||
            (y_ss < y0 && y[i] < threshold)) {
            *theta = t[i];
            break;
        }
    }

    /* Find τ: time when y reaches 63.2% of final value */
    double target = y0 + 0.632 * (y_ss - y0);
    double t_63 = t[n_points - 1];
    for (int i = 0; i < n_points; i++) {
        if ((y_ss > y0 && y[i] >= target) ||
            (y_ss < y0 && y[i] <= target)) {
            t_63 = t[i];
            break;
        }
    }
    *tau = t_63 - *theta;
    if (*tau <= 0.0) *tau = (t[n_points - 1] - t[0]) / 5.0;

    return 0;
}

/*===========================================================================
 * Stability Margin Computation
 *===========================================================================*/

int compute_margins(const double *omega, const double *mag_db,
                    const double *phase_deg, int n_points,
                    double *gm_db, double *pm_deg,
                    double *omega_pc, double *omega_gc) {
    if (!omega || !mag_db || !phase_deg || n_points < 2) return -1;

    *gm_db = 1e9;
    *pm_deg = 1e9;
    *omega_pc = 0.0;
    *omega_gc = 0.0;
    int found_pc = 0, found_gc = 0;

    for (int i = 0; i < n_points; i++) {
        /* Phase crossover: phase = -180° (or 180° wrap) */
        double ph = phase_deg[i];
        /* Normalize phase to [-360, 0] */
        while (ph > 0.0) ph -= 360.0;
        while (ph < -360.0) ph += 360.0;

        if (!found_pc && fabs(ph + 180.0) < 5.0) {
            *gm_db = -mag_db[i];   /* GM = -|GH(jω_pc)| in dB */
            *omega_pc = omega[i];
            found_pc = 1;
        }

        /* Gain crossover: |GH| = 0 dB */
        if (!found_gc) {
            if (i > 0 && mag_db[i - 1] >= 0.0 && mag_db[i] <= 0.0) {
                double frac = mag_db[i - 1] / (mag_db[i - 1] - mag_db[i]);
                *omega_gc = omega[i - 1] + frac * (omega[i] - omega[i - 1]);
                *pm_deg = 180.0 + phase_deg[i - 1]
                        + frac * (phase_deg[i] - phase_deg[i - 1]);
                found_gc = 1;
            } else if (fabs(mag_db[i]) < 0.5 && !found_gc) {
                *omega_gc = omega[i];
                *pm_deg = 180.0 + phase_deg[i];
                found_gc = 1;
            }
        }
    }

    return (found_pc || found_gc) ? 0 : -1;
}

double bode_sensitivity_integral(const double *omega, const double *S_mag,
                                 int n_points) {
    if (!omega || !S_mag || n_points < 2) return 0.0;

    /* ∫₀^∞ ln|S(jω)| dω ≈ Σ ln|S(ω_i)| * Δω_i  (trapezoidal) */
    double integral = 0.0;
    for (int i = 1; i < n_points; i++) {
        double dw = omega[i] - omega[i - 1];
        double ln_S_avg = 0.5 * (log(S_mag[i - 1] + 1e-12)
                                 + log(S_mag[i] + 1e-12));
        integral += ln_S_avg * dw;
    }
    return integral;
}

/*===========================================================================
 * LQR Optimal Servo Control
 *===========================================================================*/

static void mat_transpose(int rows, int cols, const double *A, double *AT) {
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            AT[j * rows + i] = A[i * cols + j];
}

static void mat_mult(int m, int n, int p,
                     const double *A, const double *B, double *C) {
    /* C[m×p] = A[m×n] * B[n×p] */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < p; j++) {
            C[i * p + j] = 0.0;
            for (int k = 0; k < n; k++) {
                C[i * p + j] += A[i * n + k] * B[k * p + j];
            }
        }
    }
}

static int solve_lyapunov_iter(int n, const double *A, const double *Q,
                                double *P, int max_iter) {
    /* Solve A^T*P + P*A + Q = 0 using iterative method:
     * P_{k+1} = P_k + α*(A^T*P_k + P_k*A + Q)
     *
     * For small problems only (n ≤ 10). Returns 0 on convergence.
     */
    memset(P, 0, n * n * sizeof(double));
    double alpha = 0.01;
    for (int iter = 0; iter < max_iter; iter++) {
        int converged = 1;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double residual = Q[i * n + j];
                for (int k = 0; k < n; k++) {
                    residual += A[k * n + i] * P[k * n + j]; /* A^T*P */
                    residual += P[i * n + k] * A[k * n + j]; /* P*A */
                }
                P[i * n + j] += alpha * residual;
                if (fabs(residual) > 1e-8) converged = 0;
            }
        }
        if (converged) return 0;
    }
    return -1;
}

int lqr_solve(int n, int m, const double *A, const double *B,
              const double *Q, const double *R,
              double *P, double *K, int max_iter) {
    if (!A || !B || !Q || !R || !P || !K || n <= 0 || m <= 0) return -1;

    int n2 = n * n;
    double *AT = (double *)malloc(n2 * sizeof(double));
    double *BK = (double *)malloc(n * n * sizeof(double));
    double *Acl = (double *)malloc(n2 * sizeof(double));
    double *Rinv = (double *)malloc(m * m * sizeof(double));
    double *BT = (double *)malloc(m * n * sizeof(double));
    double *temp = (double *)malloc(n * m * sizeof(double));
    double *Qeff = (double *)malloc(n2 * sizeof(double));

    if (!AT || !BK || !Acl || !Rinv || !BT || !temp || !Qeff) {
        free(AT); free(BK); free(Acl); free(Rinv); free(BT); free(temp); free(Qeff);
        return -1;
    }

    /* R^{-1} (assume scalar for simplicity, or diagonal) */
    memset(Rinv, 0, m * m * sizeof(double));
    for (int i = 0; i < m; i++) {
        if (fabs(R[i * m + i]) > 1e-12)
            Rinv[i * m + i] = 1.0 / R[i * m + i];
    }

    mat_transpose(n, m, B, BT);

    /* Initialize P = I (positive definite) and K = 0 */
    memset(P, 0, n2 * sizeof(double));
    for (int i = 0; i < n; i++) P[i * n + i] = 1.0;
    memset(K, 0, m * n * sizeof(double));

    /* Compute initial K from P */
    mat_mult(m, n, n, BT, P, temp);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < m; k++)
                K[i * n + j] += Rinv[i * m + k] * temp[k * n + j];

    /* Kleinman iteration */
    for (int iter = 0; iter < max_iter; iter++) {
        /* K = R^{-1} * B^T * P */
        mat_mult(m, n, n, BT, P, temp);  /* temp = B^T*P [m×n] */
        memset(K, 0, m * n * sizeof(double));
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++)
                for (int k = 0; k < m; k++)
                    K[i * n + j] += Rinv[i * m + k] * temp[k * n + j];

        /* A_cl = A - B*K */
        mat_mult(n, m, n, B, K, BK);
        for (int i = 0; i < n2; i++)
            Acl[i] = A[i] - BK[i];

        /* Q_eff = Q + K^T*R*K */
        memcpy(Qeff, Q, n2 * sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int k = 0; k < m; k++)
                    for (int l = 0; l < m; l++)
                        Qeff[i * n + j] += K[k * n + i] * R[k * m + l] * K[l * n + j];

        /* Solve Acl^T*P + P*Acl + Qeff = 0 */
        double P_prev[100];
        memcpy(P_prev, P, n2 * sizeof(double));
        if (solve_lyapunov_iter(n, Acl, Qeff, P, max_iter) == 0) {
            /* Check convergence */
            double norm_diff = 0.0;
            for (int i = 0; i < n2; i++)
                norm_diff += fabs(P[i] - P_prev[i]);
            if (norm_diff < 1e-6) break;
        }
    }

    free(AT); free(BK); free(Acl); free(Rinv); free(BT); free(temp); free(Qeff);
    return 0;
}

int lqi_solve(int n, int m, int p,
              const double *A, const double *B, const double *C,
              const double *Q, const double *R, const double *Qi,
              double *K_x, double *K_i, int max_iter) {
    if (!A || !B || !C || !K_x || !K_i || n <= 0 || m <= 0 || p <= 0) return -1;

    /* Augmented system:
     * z = [x; ξ] where dξ/dt = r - y = r - C*x
     *
     * A_aug = [ A      0  ]
     *         [-C      0  ]
     *
     * B_aug = [ B ]
     *         [ 0 ]
     *
     * Q_aug = [ Q     0  ]
     *         [ 0     Qi ]
     */

    int na = n + p;
    int na2 = na * na;
    double *A_aug = (double *)calloc(na2, sizeof(double));
    double *B_aug = (double *)calloc(na * m, sizeof(double));
    double *Q_aug = (double *)calloc(na2, sizeof(double));
    double *P_aug = (double *)calloc(na2, sizeof(double));
    double *K_aug = (double *)calloc(m * na, sizeof(double));

    if (!A_aug || !B_aug || !Q_aug || !P_aug || !K_aug) {
        free(A_aug); free(B_aug); free(Q_aug); free(P_aug); free(K_aug);
        return -1;
    }

    /* A_aug top-left: A */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A_aug[i * na + j] = A[i * n + j];

    /* A_aug bottom-left: -C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            A_aug[(n + i) * na + j] = -C[i * n + j];

    /* B_aug top: B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            B_aug[i * m + j] = B[i * m + j];

    /* Q_aug top-left: Q */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Q_aug[i * na + j] = (Q) ? Q[i * n + j] : 0.0;

    /* Q_aug bottom-right: Qi */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < p; j++)
            Q_aug[(n + i) * na + (n + j)] = (Qi) ? Qi[i * p + j] : 1.0;

    int ret = lqr_solve(na, m, A_aug, B_aug, Q_aug, R, P_aug, K_aug, max_iter);

    /* Extract K_x [m×n] and K_i [m×p] */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++)
            K_x[i * n + j] = K_aug[i * na + j];
        for (int j = 0; j < p; j++)
            K_i[i * p + j] = K_aug[i * na + n + j];
    }

    free(A_aug); free(B_aug); free(Q_aug); free(P_aug); free(K_aug);
    return ret;
}

/*===========================================================================
 * Notch Filter (Bi-quad)
 *===========================================================================*/

void notch_filter_design(notch_filter_t *nf, double omega_n,
                         double zeta_z, double zeta_p, double Ts) {
    if (!nf || omega_n <= 0.0 || Ts <= 0.0) return;

    nf->omega_n = omega_n;
    nf->zeta_z = zeta_z;
    nf->zeta_p = zeta_p;

    /* Continuous-time: H(s) = (s² + 2ζ_z*ω_n*s + ω_n²) / (s² + 2ζ_p*ω_n*s + ω_n²)
     *
     * Bilinear transform s → (2/Ts)*(z-1)/(z+1)
     *
     * Resulting coefficients (simplified):
     */
    double w = omega_n;
    double Tz = zeta_z;
    double Tp = zeta_p;
    double Ts2 = Ts * Ts;

    double den_c = 4.0 + 4.0 * Tp * w * Ts + w * w * Ts2;
    if (fabs(den_c) < 1e-12) den_c = 1e-12;

    nf->b0 = (4.0 + 4.0 * Tz * w * Ts + w * w * Ts2) / den_c;
    nf->b1 = (2.0 * w * w * Ts2 - 8.0) / den_c;
    nf->b2 = (4.0 - 4.0 * Tz * w * Ts + w * w * Ts2) / den_c;
    nf->a1 = (2.0 * w * w * Ts2 - 8.0) / den_c;
    nf->a2 = (4.0 - 4.0 * Tp * w * Ts + w * w * Ts2) / den_c;

    nf->x1 = nf->x2 = 0.0;
    nf->y1 = nf->y2 = 0.0;
}

double notch_filter_apply(notch_filter_t *nf, double input) {
    if (!nf) return input;

    /* Direct Form II Transposed */
    double y = nf->b0 * input + nf->x1;
    nf->x1 = nf->b1 * input - nf->a1 * y + nf->x2;
    nf->x2 = nf->b2 * input - nf->a2 * y;

    return y;
}

void notch_filter_reset(notch_filter_t *nf) {
    if (!nf) return;
    nf->x1 = nf->x2 = 0.0;
    nf->y1 = nf->y2 = 0.0;
}

/*===========================================================================
 * Disturbance Observer (DOB)
 *===========================================================================*/

void dob_init(dob_observer_t *dob, double J_nom, double Kt_nom,
              double tau_dob, int order, double dt) {
    if (!dob) return;
    dob->J_nom = J_nom;
    dob->Kt_nom = Kt_nom;
    dob->tau_dob = tau_dob;
    dob->filter_order = order;
    dob->omega_cutoff = 1.0 / tau_dob;
    dob->dt = dt;
    dob->dist_est = 0.0;
    dob->prev_current = 0.0;
    dob->prev_velocity = 0.0;
    dob->state[0] = 0.0;
    dob->state[1] = 0.0;
}

double dob_update(dob_observer_t *dob, double current, double velocity) {
    if (!dob) return 0.0;
    if (dob->Kt_nom <= 0.0 || dob->J_nom <= 0.0) return 0.0;

    /* Estimated disturbance (before filtering):
     * τ_dist_raw = Kt * i - J * dω/dt
     */
    double accel = (velocity - dob->prev_velocity) / dob->dt;
    double tau_motor = dob->Kt_nom * current;
    double tau_dist_raw = tau_motor - dob->J_nom * accel;

    /* Q-filter: single-pole low-pass 1/(τ_dob*s + 1)
     * Discrete: y[k] = α*y[k-1] + (1-α)*u[k]
     * α = τ_dob / (τ_dob + dt)
     */
    double alpha = dob->tau_dob / (dob->tau_dob + dob->dt);
    if (dob->filter_order == 1) {
        dob->dist_est = alpha * dob->dist_est + (1.0 - alpha) * tau_dist_raw;
    } else {
        /* Second-order Q-filter */
        dob->state[0] = alpha * dob->state[0] + (1.0 - alpha) * tau_dist_raw;
        dob->state[1] = alpha * dob->state[1] + (1.0 - alpha) * dob->state[0];
        dob->dist_est = dob->state[1];
    }

    dob->prev_current = current;
    dob->prev_velocity = velocity;

    return dob->dist_est;
}

/*===========================================================================
 * Feedforward
 *===========================================================================*/

double vel_feedforward(double pos_ref, double pos_ref_prev, double dt) {
    if (dt <= 0.0) return 0.0;
    return (pos_ref - pos_ref_prev) / dt;
}

double torque_feedforward(double vel_ref, double vel_ref_prev,
                          double J_total, double B, double tau_coulomb,
                          double dt) {
    if (dt <= 0.0) return 0.0;
    double acc_ref = (vel_ref - vel_ref_prev) / dt;
    double sign_vel = (vel_ref > 0.0) ? 1.0 : ((vel_ref < 0.0) ? -1.0 : 0.0);
    return J_total * acc_ref + B * vel_ref + tau_coulomb * sign_vel;
}

double model_feedforward(double pos_ref, double vel_ref, double acc_ref,
                         const dc_motor_params_t *motor) {
    if (!motor) return 0.0;
    (void)pos_ref; /* Position reference used only in friction sign internally */

    /* τ = J*α + B*ω + τ_c*sign(ω)
     * V = (L*dI/dt + R*I + Ke*ω) where I ≈ τ/Kt
     */
    double sign_vel = (vel_ref > 0.0) ? 1.0 : ((vel_ref < 0.0) ? -1.0 : 0.0);
    double tau_ff = motor->J * acc_ref + motor->B * vel_ref
                    + motor->tau_coulomb * sign_vel;
    double I_ff = tau_ff / motor->Kt;
    double V_ff = motor->R * I_ff + motor->Ke * vel_ref;

    return V_ff;
}
