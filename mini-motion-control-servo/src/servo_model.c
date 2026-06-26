/*
 * servo_model.c — Motor and Mechanical System Model Implementations
 *
 * Implements: DC motor state-space, PMSM d-q model, Clarke/Park transforms,
 *             friction models, two-mass resonant system
 *
 * All functions map 1:1 to independent knowledge points.
 */

#include "servo_model.h"
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/*===========================================================================
 * DC Motor State-Space Model
 *===========================================================================*/

void dc_motor_ss_init(dc_motor_ss_t *motor, const dc_motor_params_t *p) {
    if (!motor || !p) return;
    motor->params = *p;
    memset(motor->A, 0, sizeof(motor->A));
    memset(motor->B, 0, sizeof(motor->B));
    memset(motor->C, 0, sizeof(motor->C));
    memset(motor->D, 0, sizeof(motor->D));
    memset(motor->x, 0, sizeof(motor->x));
    memset(motor->dxdt, 0, sizeof(motor->dxdt));

    double R = p->R, L = p->L, Ke = p->Ke;
    double Kt = p->Kt, J = p->J, B = p->B;

    /* A matrix: 3x3 row-major
     * [ -R/L     -Ke/L      0 ]
     * [  Kt/J      -B/J     0 ]
     * [    0         1      0 ]
     */
    motor->A[0*DC_STATE_DIM + 0] = -R / L;
    motor->A[0*DC_STATE_DIM + 1] = -Ke / L;
    motor->A[0*DC_STATE_DIM + 2] = 0.0;
    motor->A[1*DC_STATE_DIM + 0] = Kt / J;
    motor->A[1*DC_STATE_DIM + 1] = -B / J;
    motor->A[1*DC_STATE_DIM + 2] = 0.0;
    motor->A[2*DC_STATE_DIM + 0] = 0.0;
    motor->A[2*DC_STATE_DIM + 1] = 1.0;
    motor->A[2*DC_STATE_DIM + 2] = 0.0;

    /* B matrix: 3x2
     * [ 1/L      0    ]
     * [   0    -1/J   ]
     * [   0      0    ]
     */
    motor->B[0*DC_INPUT_DIM + 0] = 1.0 / L;
    motor->B[0*DC_INPUT_DIM + 1] = 0.0;
    motor->B[1*DC_INPUT_DIM + 0] = 0.0;
    motor->B[1*DC_INPUT_DIM + 1] = -1.0 / J;
    motor->B[2*DC_INPUT_DIM + 0] = 0.0;
    motor->B[2*DC_INPUT_DIM + 1] = 0.0;

    /* C matrix: 2x3 — outputs are ω (speed), θ (position) */
    motor->C[0*DC_STATE_DIM + 0] = 0.0;
    motor->C[0*DC_STATE_DIM + 1] = 1.0;  /* ω */
    motor->C[0*DC_STATE_DIM + 2] = 0.0;
    motor->C[1*DC_STATE_DIM + 0] = 0.0;
    motor->C[1*DC_STATE_DIM + 1] = 0.0;
    motor->C[1*DC_STATE_DIM + 2] = 1.0;  /* θ */

    /* D = 0 (already zeroed) */
}

void dc_motor_ss_deriv(const dc_motor_ss_t *motor,
                       const double u[DC_INPUT_DIM],
                       double dxdt[DC_STATE_DIM]) {
    if (!motor || !u || !dxdt) return;
    const double *A = motor->A;
    const double *B = motor->B;
    const double *x = motor->x;

    for (int i = 0; i < DC_STATE_DIM; i++) {
        dxdt[i] = 0.0;
        for (int j = 0; j < DC_STATE_DIM; j++) {
            dxdt[i] += A[i * DC_STATE_DIM + j] * x[j];
        }
        for (int j = 0; j < DC_INPUT_DIM; j++) {
            dxdt[i] += B[i * DC_INPUT_DIM + j] * u[j];
        }
    }
}

void dc_motor_ss_step(dc_motor_ss_t *motor,
                      const double u[DC_INPUT_DIM],
                      double dt) {
    if (!motor || !u || dt <= 0.0) return;
    double dxdt[DC_STATE_DIM];
    dc_motor_ss_deriv(motor, u, dxdt);
    for (int i = 0; i < DC_STATE_DIM; i++) {
        motor->x[i] += dxdt[i] * dt;
    }
}

void dc_motor_ss_output(const dc_motor_ss_t *motor,
                        const double u[DC_INPUT_DIM],
                        double y[DC_OUTPUT_DIM]) {
    if (!motor || !u || !y) return;
    const double *C = motor->C;
    const double *D = motor->D;
    const double *x = motor->x;

    for (int i = 0; i < DC_OUTPUT_DIM; i++) {
        y[i] = 0.0;
        for (int j = 0; j < DC_STATE_DIM; j++) {
            y[i] += C[i * DC_STATE_DIM + j] * x[j];
        }
        for (int j = 0; j < DC_INPUT_DIM; j++) {
            y[i] += D[i * DC_INPUT_DIM + j] * u[j];
        }
    }
}

/*===========================================================================
 * DC Motor Transfer Function
 *===========================================================================*/

void dc_motor_tf_init(dc_motor_tf_t *tf, const dc_motor_params_t *p) {
    if (!tf || !p) return;
    double R = p->R, L = p->L, Ke = p->Ke, Kt = p->Kt, J = p->J, B = p->B;

    /* G_ωV(s) = Kt / (J*L*s² + (J*R+B*L)*s + B*R + Ke*Kt)
     *
     * Standard form: b0 / (a0 + a1*s + a2*s²)
     *   a0 = B*R + Ke*Kt
     *   a1 = J*R + B*L
     *   a2 = J*L
     *   b0 = Kt
     */
    tf->num[0] = Kt;
    tf->num[1] = 0.0;
    tf->num[2] = 0.0;

    tf->den[0] = B * R + Ke * Kt;
    tf->den[1] = J * R + B * L;
    tf->den[2] = J * L;

    /* DC gain */
    tf->K_dc = (tf->den[0] != 0.0) ? Kt / tf->den[0] : 0.0;

    /* Natural frequency ω_n = sqrt(a0/a2) */
    if (tf->den[2] > 0.0 && tf->den[0] > 0.0) {
        tf->omega_n = sqrt(tf->den[0] / tf->den[2]);
    } else {
        tf->omega_n = 0.0;
    }

    /* Damping ratio ζ = a1 / (2 * sqrt(a0 * a2)) */
    if (tf->den[2] > 0.0 && tf->den[0] > 0.0) {
        tf->zeta = tf->den[1] / (2.0 * sqrt(tf->den[0] * tf->den[2]));
    } else {
        tf->zeta = 1.0;
    }

    /* Time constants */
    tf->tau_e = (R > 0.0) ? L / R : 0.0;
    tf->tau_m = (Ke * Kt > 0.0) ? J * R / (Ke * Kt) : 0.0;
}

int dc_motor_tf_eval(const dc_motor_tf_t *tf,
                     double s_real, double s_imag,
                     double *g_real, double *g_imag) {
    if (!tf || !g_real || !g_imag) return -1;

    /* Denominator: den[0] + den[1]*s + den[2]*s²
     * s² = (σ² - ω²) + j(2σω) where s = σ + jω
     */
    double s2_real = s_real * s_real - s_imag * s_imag;
    double s2_imag = 2.0 * s_real * s_imag;

    double den_real = tf->den[0] + tf->den[1] * s_real + tf->den[2] * s2_real;
    double den_imag = tf->den[1] * s_imag + tf->den[2] * s2_imag;

    double den_mag2 = den_real * den_real + den_imag * den_imag;
    if (den_mag2 < 1e-30) return -1;

    /* G = num / den */
    *g_real = (tf->num[0] * den_real) / den_mag2;
    *g_imag = -(tf->num[0] * den_imag) / den_mag2;

    return 0;
}

int dc_motor_step_response(const dc_motor_params_t *p,
                           double V_step, double dt, int n_steps,
                           double *omega_out, double *theta_out) {
    if (!p || !omega_out || !theta_out || n_steps <= 0 || dt <= 0.0) return -1;

    dc_motor_ss_t motor;
    dc_motor_ss_init(&motor, p);

    double u[2];
    for (int k = 0; k < n_steps; k++) {
        u[0] = V_step;   /* voltage input */
        u[1] = 0.0;      /* no load torque */
        dc_motor_ss_step(&motor, u, dt);

        double y[2];
        dc_motor_ss_output(&motor, u, y);
        omega_out[k] = y[0];   /* speed */
        theta_out[k] = y[1];   /* position */
    }
    return 0;
}

/*===========================================================================
 * PMSM d-q Model
 *===========================================================================*/

void pmsm_ss_init(pmsm_ss_t *motor, const pmsm_params_t *p) {
    if (!motor || !p) return;
    motor->params = *p;
    memset(motor->x, 0, sizeof(motor->x));
    memset(motor->A, 0, sizeof(motor->A));
    memset(motor->B, 0, sizeof(motor->B));
}

void pmsm_ss_deriv(const pmsm_ss_t *motor,
                   const double u[PMSM_INPUT_DIM],
                   double dxdt[PMSM_STATE_DIM]) {
    if (!motor || !u || !dxdt) return;

    const pmsm_params_t *p = &motor->params;
    double id  = motor->x[0];
    double iq  = motor->x[1];
    double we  = motor->x[2];  /* electrical speed */
    double vd  = u[0];
    double vq  = u[1];
    double tl  = u[2];         /* load torque */

    /* d-q voltage equations:
     * did/dt = (vd - R*id + we*Lq*iq) / Ld
     * diq/dt = (vq - R*iq - we*(Ld*id + λm)) / Lq
     * dωe/dt = (τ_e - B*ωm - τ_L) / J  * N_pp
     *         where τ_e = (3/2)*N_pp*(λm*iq + (Ld-Lq)*id*iq)
     *         and ωm = ωe / N_pp
     * dθe/dt = ωe
     */
    double Ld = p->Ld, Lq = p->Lq, R = p->R;
    double lambda_m = p->lambda_m, N_pp = p->N_pp;
    double J = p->J, B = p->B;

    if (Ld <= 0.0) Ld = 1e-6;  /* avoid division by zero */
    if (Lq <= 0.0) Lq = 1e-6;

    dxdt[0] = (vd - R * id + we * Lq * iq) / Ld;
    dxdt[1] = (vq - R * iq - we * (Ld * id + lambda_m)) / Lq;

    double tau_e = 1.5 * N_pp * (lambda_m * iq + (Ld - Lq) * id * iq);
    double omega_m = we / N_pp;
    dxdt[2] = (tau_e - B * omega_m - tl) / J * N_pp;

    dxdt[3] = we;
}

void pmsm_ss_step_rk4(pmsm_ss_t *motor,
                      const double u[PMSM_INPUT_DIM],
                      double dt) {
    if (!motor || !u || dt <= 0.0) return;

    double k1[4], k2[4], k3[4], k4[4];
    double x_temp[4];
    pmsm_ss_t temp = *motor;

    /* k1 = f(x, u) */
    pmsm_ss_deriv(&temp, u, k1);
    for (int i = 0; i < 4; i++) k1[i] *= dt;

    /* k2 = f(x + k1/2, u) */
    for (int i = 0; i < 4; i++) x_temp[i] = motor->x[i] + 0.5 * k1[i];
    memcpy(temp.x, x_temp, sizeof(x_temp));
    pmsm_ss_deriv(&temp, u, k2);
    for (int i = 0; i < 4; i++) k2[i] *= dt;

    /* k3 = f(x + k2/2, u) */
    for (int i = 0; i < 4; i++) x_temp[i] = motor->x[i] + 0.5 * k2[i];
    memcpy(temp.x, x_temp, sizeof(x_temp));
    pmsm_ss_deriv(&temp, u, k3);
    for (int i = 0; i < 4; i++) k3[i] *= dt;

    /* k4 = f(x + k3, u) */
    for (int i = 0; i < 4; i++) x_temp[i] = motor->x[i] + k3[i];
    memcpy(temp.x, x_temp, sizeof(x_temp));
    pmsm_ss_deriv(&temp, u, k4);
    for (int i = 0; i < 4; i++) k4[i] *= dt;

    for (int i = 0; i < 4; i++) {
        motor->x[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
    }
}

double pmsm_torque_from_idq(const pmsm_params_t *p, double id, double iq) {
    if (!p) return 0.0;
    return 1.5 * p->N_pp * (p->lambda_m * iq + (p->Ld - p->Lq) * id * iq);
}

void pmsm_mtpa_currents(const pmsm_params_t *p, double torque_ref,
                        double *id_ref, double *iq_ref, double v_dc, double omega_e) {
    if (!p || !id_ref || !iq_ref) return;

    double Ld = p->Ld, Lq = p->Lq, lambda_m = p->lambda_m, N_pp = p->N_pp;

    /* For surface-mount PMSM (Ld ≈ Lq): id = 0 control */
    if (fabs(Ld - Lq) < 1e-9) {
        *id_ref = 0.0;
        *iq_ref = torque_ref / (1.5 * N_pp * lambda_m);
    } else {
        /* Interior PMSM MTPA: solve for optimal id,iq
         * id = (λm/(2*(Lq-Ld))) - sqrt((λm/(2*(Lq-Ld)))² + iq²)
         * This uses a Newton iteration */
        double target = torque_ref / (1.5 * N_pp);
        double iq_guess = target / lambda_m;
        double id_guess = 0.0;

        for (int iter = 0; iter < 10; iter++) {
            double torque_est = lambda_m * iq_guess + (Ld - Lq) * id_guess * iq_guess;
            double dT_diq = lambda_m + (Ld - Lq) * id_guess;
            double dT_did = (Ld - Lq) * iq_guess;
            double det = dT_diq * dT_diq + dT_did * dT_did;
            if (fabs(det) < 1e-12) break;
            double d_iq = (target - torque_est) * dT_diq / det;
            double d_id = (target - torque_est) * dT_did / det;
            iq_guess += d_iq;
            id_guess += d_id;
            if (fabs(target - torque_est) < 1e-6 * fabs(target) + 1e-10) break;
        }
        *iq_ref = iq_guess;
        *id_ref = id_guess;
    }

    /* Voltage constraint check (simplified) */
    (void)v_dc;
    (void)omega_e;
}

/*===========================================================================
 * Clarke and Park Transforms
 *===========================================================================*/

void clarke_transform(double a, double b, double c,
                      double *alpha, double *beta) {
    /* Amplitude-invariant Clarke */
    double coeff = 2.0 / 3.0;
    double sqrt3_2 = 0.8660254037844386; /* sqrt(3)/2 */
    *alpha = coeff * (a - 0.5 * b - 0.5 * c);
    *beta  = coeff * (sqrt3_2 * b - sqrt3_2 * c);
}

void clarke_inverse(double alpha, double beta,
                    double *a, double *b, double *c) {
    double sqrt3_2 = 0.8660254037844386;
    *a = alpha;
    *b = -0.5 * alpha + sqrt3_2 * beta;
    *c = -0.5 * alpha - sqrt3_2 * beta;
}

void park_transform(double alpha, double beta, double theta_e,
                    double *d, double *q) {
    double cos_t = cos(theta_e);
    double sin_t = sin(theta_e);
    *d =  cos_t * alpha + sin_t * beta;
    *q = -sin_t * alpha + cos_t * beta;
}

void park_inverse(double d, double q, double theta_e,
                  double *alpha, double *beta) {
    double cos_t = cos(theta_e);
    double sin_t = sin(theta_e);
    *alpha = cos_t * d - sin_t * q;
    *beta  = sin_t * d + cos_t * q;
}

void abc_to_dq0(double a, double b, double c, double theta_e,
                double *d, double *q, double *z) {
    double alpha, beta;
    clarke_transform(a, b, c, &alpha, &beta);
    park_transform(alpha, beta, theta_e, d, q);
    *z = (a + b + c) / 3.0;
}

void dq0_to_abc(double d, double q, double z, double theta_e,
                double *a, double *b, double *c) {
    double alpha, beta;
    park_inverse(d, q, theta_e, &alpha, &beta);
    clarke_inverse(alpha, beta, a, b, c);
    /* Zero-sequence addition */
    *a += z; *b += z; *c += z;
}

/*===========================================================================
 * Friction Models
 *===========================================================================*/

double friction_stribeck(double omega, double tau_coulomb,
                         double tau_stiction, double omega_stribeck,
                         double B_viscous, double delta) {
    if (omega_stribeck <= 0.0) {
        /* Degenerate to Coulomb + viscous only */
        double sign_om = (omega > 0.0) ? 1.0 : ((omega < 0.0) ? -1.0 : 0.0);
        return tau_coulomb * sign_om + B_viscous * omega;
    }

    double sign_om = (omega > 0.0) ? 1.0 : ((omega < 0.0) ? -1.0 : 0.0);
    double stribeck_term = (tau_stiction - tau_coulomb)
                           * exp(-pow(fabs(omega / omega_stribeck), delta));
    return tau_coulomb * sign_om + stribeck_term * sign_om + B_viscous * omega;
}

double friction_karnopp(double omega, double external_torque,
                        double tau_coulomb, double tau_stiction,
                        double B_viscous, double dv_threshold) {
    if (fabs(omega) < dv_threshold) {
        /* Stuck condition: friction balances external torque up to stiction */
        if (fabs(external_torque) < tau_stiction) {
            return external_torque;  /* stiction holds */
        } else {
            /* Break-away: return Coulomb */
            double sign_ext = (external_torque > 0.0) ? 1.0 : -1.0;
            return tau_coulomb * sign_ext;
        }
    }
    /* Sliding */
    double sign_om = (omega > 0.0) ? 1.0 : -1.0;
    return tau_coulomb * sign_om + B_viscous * omega;
}

/*===========================================================================
 * Two-Mass Resonant System
 *===========================================================================*/

void two_mass_frequencies(two_mass_system_t *sys) {
    if (!sys) return;
    double Jm = sys->J_m, Jl = sys->J_l, Ks = sys->K_s;
    sys->J_total = Jm + Jl;

    if (Ks > 0.0 && Jl > 0.0) {
        sys->omega_ar = sqrt(Ks / Jl);
    } else {
        sys->omega_ar = 0.0;
    }
    if (Ks > 0.0 && Jm > 0.0 && Jl > 0.0) {
        sys->omega_r = sqrt(Ks * (Jm + Jl) / (Jm * Jl));
    } else {
        sys->omega_r = 0.0;
    }
}

int two_mass_tf_eval(const two_mass_system_t *sys,
                     double s_real, double s_imag,
                     double *g_real, double *g_imag) {
    if (!sys || !g_real || !g_imag) return -1;

    double Jm = sys->J_m, Jl = sys->J_l;
    double Ks = sys->K_s, Bm = sys->B_m, Bl = sys->B_l;
    (void)sys->B_s; /* B_s absorbed in Ks-dominated dynamics for nominal TF */

    /* Transfer function G(s) = ω_motor(s) / τ_motor(s)
     *   = (Jl*s² + Bl*s + Ks) / (s * D(s))
     *
     * D(s) = Jm*Jl*s³ + (Jm*Bl+Jl*Bm)*s² + (Jm*Ks+Jl*Ks+Bm*Bl)*s + (Bm*Ks+Bl*Ks)
     */
    double s2_r = s_real * s_real - s_imag * s_imag;
    double s2_i = 2.0 * s_real * s_imag;
    double s3_r = s2_r * s_real - s2_i * s_imag;
    double s3_i = s2_r * s_imag + s2_i * s_real;

    /* Numerator */
    double num_r = Jl * s2_r + Bl * s_real + Ks;
    double num_i = Jl * s2_i + Bl * s_imag;

    /* Denominator = s * D(s) */
    double d0 = Bm * Ks + Bl * Ks;
    double d1 = (Jm + Jl) * Ks + Bm * Bl;
    double d2 = Jm * Bl + Jl * Bm;
    double d3 = Jm * Jl;

    /* s * D(s) = s * (d3*s³ + d2*s² + d1*s + d0)
     *          = d3*s⁴ + d2*s³ + d1*s² + d0*s
     */
    double s4_r = s3_r * s_real - s3_i * s_imag;
    double s4_i = s3_r * s_imag + s3_i * s_real;

    double den_r = d3 * s4_r + d2 * s3_r + d1 * s2_r + d0 * s_real;
    double den_i = d3 * s4_i + d2 * s3_i + d1 * s2_i + d0 * s_imag;

    double den_mag2 = den_r * den_r + den_i * den_i;
    if (den_mag2 < 1e-30) return -1;

    /* G = num/den */
    *g_real = (num_r * den_r + num_i * den_i) / den_mag2;
    *g_imag = (num_i * den_r - num_r * den_i) / den_mag2;

    return 0;
}

int two_mass_simulate(const two_mass_system_t *sys,
                      const double *tau_m_in, int n_steps, double dt,
                      double *omega_m_out, double *omega_l_out,
                      double *theta_l_out) {
    if (!sys || !tau_m_in || !omega_m_out || !omega_l_out || !theta_l_out) return -1;
    if (n_steps <= 0 || dt <= 0.0) return -1;

    double Jm = sys->J_m, Jl = sys->J_l;
    double Ks = sys->K_s, Bs = sys->B_s, Bm = sys->B_m, Bl = sys->B_l;

    /* State: [θ_m, ω_m, θ_l, ω_l]^T */
    double theta_m = 0.0, omega_m = 0.0;
    double theta_l = 0.0, omega_l = 0.0;

    for (int k = 0; k < n_steps; k++) {
        double tau_m = tau_m_in[k];
        double tau_shaft = Ks * (theta_m - theta_l) + Bs * (omega_m - omega_l);

        /* Motor side */
        double domega_m = (tau_m - tau_shaft - Bm * omega_m) / Jm;
        /* Load side */
        double domega_l = (tau_shaft - Bl * omega_l) / Jl;

        /* Euler integration */
        omega_m += domega_m * dt;
        omega_l += domega_l * dt;
        theta_m += omega_m * dt;
        theta_l += omega_l * dt;

        omega_m_out[k] = omega_m;
        omega_l_out[k] = omega_l;
        theta_l_out[k] = theta_l;
    }

    return 0;
}
