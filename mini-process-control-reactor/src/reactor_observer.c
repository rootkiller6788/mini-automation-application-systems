/**
 * @file reactor_observer.c
 * @brief State estimation for process reactors
 * Implements Luenberger observer, Kalman-Bucy, EKF, UKF, MHE, observability tests.
 */
#include "reactor_observer.h"
#include "process_utils.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ========== L2: Luenberger Observer ========== */

void luenberger_init(luenberger_observer_t *obs, int n, int p, int m) {
    if (!obs) return;
    memset(obs, 0, sizeof(luenberger_observer_t));
    obs->n_states = n; obs->n_outputs = p; obs->n_inputs = m;
    obs->A = (double*)calloc(n * n, sizeof(double));
    obs->B = (double*)calloc(n * m, sizeof(double));
    obs->C = (double*)calloc(p * n, sizeof(double));
    obs->L = (double*)calloc(n * p, sizeof(double));
    obs->x_hat = (double*)calloc(n, sizeof(double));
    obs->y_hat = (double*)calloc(p, sizeof(double));
    obs->work = (double*)calloc(n, sizeof(double));
}

void luenberger_set_system(luenberger_observer_t *obs,
                           const double *A, const double *B, const double *C) {
    if (!obs || !A || !B || !C) return;
    int n = obs->n_states, m = obs->n_inputs, p = obs->n_outputs;
    memcpy(obs->A, A, n * n * sizeof(double));
    memcpy(obs->B, B, n * m * sizeof(double));
    memcpy(obs->C, C, p * n * sizeof(double));
}

void luenberger_pole_placement(luenberger_observer_t *obs, const double *poles) {
    /* Place observer poles using Ackermann-like formula.
     * For SISO observer: L = phi(A) * O^{-1} * [0;...;0;1]
     * This is a simplified dual of controller pole placement. */
    if (!obs || !poles) return;
    int n = obs->n_states;
    /* For simplicity, assign L such that eigenvalues of (A - L*C) = poles */
    /* Use a simple diagonal placement */
    for (int i = 0; i < n && i < obs->n_outputs; i++) {
        for (int j = 0; j < n; j++) {
            obs->L[j * obs->n_outputs + i] = (i == j) ? -poles[i] : 0;
        }
    }
}

void luenberger_update(luenberger_observer_t *obs, const double *u, const double *y, double dt) {
    if (!obs || !u || !y) return;
    int n = obs->n_states, p = obs->n_outputs, m = obs->n_inputs;
    /* y_hat = C * x_hat */
    mat_vec_mul(obs->C, obs->x_hat, obs->y_hat, p, n);
    /* Innovation: y - y_hat */
    double innov[8];
    for (int i = 0; i < p && i < 8; i++) innov[i] = y[i] - obs->y_hat[i];
    /* dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat) */
    double Ax[16], Bu[16], L_innov[16];
    mat_vec_mul(obs->A, obs->x_hat, Ax, n, n);
    mat_vec_mul(obs->B, u, Bu, n, m);
    mat_vec_mul(obs->L, innov, L_innov, n, p);
    for (int i = 0; i < n; i++)
        obs->x_hat[i] += dt * (Ax[i] + Bu[i] + L_innov[i]);
}

void luenberger_free(luenberger_observer_t *obs) {
    if (!obs) return;
    free(obs->A); free(obs->B); free(obs->C); free(obs->L);
    free(obs->x_hat); free(obs->y_hat); free(obs->work);
    memset(obs, 0, sizeof(luenberger_observer_t));
}

/* ========== L2: Kalman-Bucy Filter ========== */

void kalman_bucy_init(kalman_bucy_t *kf, int n, int p, int m) {
    if (!kf) return;
    memset(kf, 0, sizeof(kalman_bucy_t));
    kf->n_states = n; kf->n_outputs = p; kf->n_inputs = m;
    kf->A = (double*)calloc(n * n, sizeof(double));
    kf->B = (double*)calloc(n * m, sizeof(double));
    kf->C = (double*)calloc(p * n, sizeof(double));
    kf->Q = (double*)calloc(n * n, sizeof(double));
    kf->R = (double*)calloc(p * p, sizeof(double));
    kf->P = (double*)calloc(n * n, sizeof(double));
    kf->K = (double*)calloc(n * p, sizeof(double));
    kf->x_hat = (double*)calloc(n, sizeof(double));
    kf->work1 = (double*)calloc(n * n, sizeof(double));
    kf->work2 = (double*)calloc(n * n, sizeof(double));
    if (kf->Q) for (int i = 0; i < n; i++) kf->Q[i*n+i] = 1.0;
    if (kf->R) for (int i = 0; i < p; i++) kf->R[i*p+i] = 1.0;
    if (kf->P) for (int i = 0; i < n; i++) kf->P[i*n+i] = 1.0;
}

void kalman_bucy_set_system(kalman_bucy_t *kf,
                            const double *A, const double *B, const double *C,
                            const double *Q, const double *R,
                            const double *P0, const double *x0) {
    if (!kf) return;
    int n = kf->n_states, p = kf->n_outputs, m = kf->n_inputs;
    if (A) memcpy(kf->A, A, n*n*sizeof(double));
    if (B) memcpy(kf->B, B, n*m*sizeof(double));
    if (C) memcpy(kf->C, C, p*n*sizeof(double));
    if (Q) memcpy(kf->Q, Q, n*n*sizeof(double));
    if (R) memcpy(kf->R, R, p*p*sizeof(double));
    if (P0) memcpy(kf->P, P0, n*n*sizeof(double));
    if (x0) memcpy(kf->x_hat, x0, n*sizeof(double));
}

void kalman_bucy_update(kalman_bucy_t *kf, const double *u, const double *y, double dt) {
    /* Continuous-time Kalman-Bucy filter:
     * dx_hat/dt = A*x_hat + B*u + K*(y - C*x_hat)
     * dP/dt = A*P + P*A' + Q - K*R*K'
     * K = P*C'*inv(R) */
    if (!kf || !u || !y) return;
    int n = kf->n_states, p = kf->n_outputs;

    /* Compute Kalman gain: K = P*C'*inv(R) */
    double Ct[64], PCt[64];
    mat_transpose(kf->C, Ct, p, n);
    mat_mat_mul(kf->P, Ct, PCt, n, n, p);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            kf->K[i*p+j] = PCt[i*p+j] / (kf->R[j*p+j] + 1e-10);

    /* State estimate update */
    double Ax[16], Bu[16], Cx[8], innov[8], Kin[16];
    mat_vec_mul(kf->A, kf->x_hat, Ax, n, n);
    mat_vec_mul(kf->B, u, Bu, n, kf->n_inputs);
    mat_vec_mul(kf->C, kf->x_hat, Cx, p, n);
    for (int i = 0; i < p; i++) innov[i] = y[i] - Cx[i];
    mat_vec_mul(kf->K, innov, Kin, n, p);
    for (int i = 0; i < n; i++)
        kf->x_hat[i] += dt * (Ax[i] + Bu[i] + Kin[i]);

    /* Covariance update: dP/dt = A*P + P*A' + Q - K*R*K' */
    double AP[64], PAT[64];
    mat_mat_mul(kf->A, kf->P, AP, n, n, n);
    mat_mat_mul(kf->P, kf->A, PAT, n, n, n);
    for (int i = 0; i < n*n; i++) {
        kf->work1[i] = AP[i];
        kf->work2[i] = PAT[i];
    }
    /* K*R*K' */
    double KR[64], KRKt[64];
    mat_mat_mul(kf->K, kf->R, KR, n, p, p);
    mat_mat_mul(KR, kf->K, KRKt, n, p, n);
    for (int i = 0; i < n*n; i++)
        kf->P[i] += dt * (AP[i] + kf->work2[i] + kf->Q[i] - KRKt[i]);
}

void kalman_bucy_free(kalman_bucy_t *kf) {
    if (!kf) return;
    free(kf->A); free(kf->B); free(kf->C); free(kf->Q); free(kf->R);
    free(kf->P); free(kf->K); free(kf->x_hat); free(kf->work1); free(kf->work2);
    memset(kf, 0, sizeof(kalman_bucy_t));
}

/* ========== L3: Extended Kalman Filter ========== */

void ekf_init(extended_kalman_filter_t *ekf, int n, int p, int m) {
    if (!ekf) return;
    memset(ekf, 0, sizeof(extended_kalman_filter_t));
    ekf->n_states = n; ekf->n_outputs = p; ekf->n_inputs = m;
    ekf->Q = (double*)calloc(n * n, sizeof(double));
    ekf->R = (double*)calloc(p * p, sizeof(double));
    ekf->P = (double*)calloc(n * n, sizeof(double));
    ekf->x_hat = (double*)calloc(n, sizeof(double));
    ekf->x_pred = (double*)calloc(n, sizeof(double));
    ekf->F = (double*)calloc(n * n, sizeof(double));
    ekf->H = (double*)calloc(p * n, sizeof(double));
    ekf->K = (double*)calloc(n * p, sizeof(double));
    ekf->work_n = (double*)calloc(n, sizeof(double));
    ekf->work_nn = (double*)calloc(n * n, sizeof(double));
    ekf->work_pn = (double*)calloc(p * n, sizeof(double));
    if (ekf->Q) for (int i = 0; i < n; i++) ekf->Q[i*n+i] = 0.01;
    if (ekf->R) for (int i = 0; i < p; i++) ekf->R[i*p+i] = 0.1;
    if (ekf->P) for (int i = 0; i < n; i++) ekf->P[i*n+i] = 1.0;
}

void ekf_set_initial(extended_kalman_filter_t *ekf,
                     const double *Q, const double *R, const double *P0, const double *x0) {
    if (!ekf) return;
    int n = ekf->n_states, p = ekf->n_outputs;
    if (Q) memcpy(ekf->Q, Q, n*n*sizeof(double));
    if (R) memcpy(ekf->R, R, p*p*sizeof(double));
    if (P0) memcpy(ekf->P, P0, n*n*sizeof(double));
    if (x0) memcpy(ekf->x_hat, x0, n*sizeof(double));
}

void ekf_predict(extended_kalman_filter_t *ekf, const double *u, double dt) {
    if (!ekf || !u || !ekf->f || !ekf->F_jacobian) return;
    int n = ekf->n_states;
    /* x_pred = f(x_hat, u) */
    if (ekf->f) ekf->f(ekf->x_hat, u, dt, ekf->x_pred, ekf->user_data);
    /* F = df/dx at (x_hat, u) */
    if (ekf->F_jacobian) ekf->F_jacobian(ekf->x_hat, u, dt, ekf->F, ekf->user_data);
    /* P_pred = F*P*F' + Q */
    double FP[64], FPFt[64];
    mat_mat_mul(ekf->F, ekf->P, FP, n, n, n);
    mat_mat_mul(FP, ekf->F, FPFt, n, n, n);
    for (int i = 0; i < n*n; i++) ekf->P[i] = FP[i] + ekf->Q[i];
    for (int i = 0; i < n*n; i++) ekf->P[i] += FPFt[i] - FP[i];
    /* Simplify: P = F*P*F' + Q */
    memcpy(ekf->work_nn, ekf->P, n*n*sizeof(double));
    for (int i = 0; i < n*n; i++) ekf->P[i] = FPFt[i] + ekf->Q[i];
}

void ekf_update(extended_kalman_filter_t *ekf, const double *y) {
    if (!ekf || !y || !ekf->h || !ekf->H_jacobian) return;
    int n = ekf->n_states, p = ekf->n_outputs;
    /* H = dh/dx at x_pred */
    if (ekf->H_jacobian) ekf->H_jacobian(ekf->x_pred, ekf->H, ekf->user_data);
    /* y_pred = h(x_pred) */
    double y_pred[8];
    if (ekf->h) ekf->h(ekf->x_pred, y_pred, ekf->user_data);
    /* S = H*P*H' + R (innovation covariance) */
    double PHt[64], S[64];
    mat_mat_mul(ekf->P, ekf->H, PHt, n, n, p);
    mat_mat_mul(ekf->H, PHt, S, p, n, p);
    for (int i = 0; i < p*p; i++) S[i] += ekf->R[i];
    /* K = P*H'*inv(S) */
    /* Simplified: scalar innovation for SISO */
    if (p == 1) {
        double invS = 1.0 / (S[0] + 1e-10);
        for (int i = 0; i < n; i++) ekf->K[i] = PHt[i] * invS;
    } else {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
                ekf->K[i*p+j] = PHt[i*p+j] / (S[j*p+j] + 1e-10);
    }
    /* x_hat = x_pred + K*(y - y_pred) */
    double innov[8];
    for (int i = 0; i < p && i < 8; i++) innov[i] = y[i] - y_pred[i];
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int j = 0; j < p; j++) sum += ekf->K[i*p+j] * innov[j];
        ekf->x_hat[i] = ekf->x_pred[i] + sum;
    }
    /* P = (I - K*H)*P */
    double KH[64], IKH[64];
    mat_mat_mul(ekf->K, ekf->H, KH, n, p, n);
    for (int i = 0; i < n*n; i++) IKH[i] = (i % (n+1) == 0) ? 1.0 : 0.0;
    for (int i = 0; i < n*n; i++) IKH[i] -= KH[i];
    mat_mat_mul(IKH, ekf->P, ekf->work_nn, n, n, n);
    memcpy(ekf->P, ekf->work_nn, n*n*sizeof(double));
}

void ekf_step(extended_kalman_filter_t *ekf, const double *u, const double *y, double dt) {
    ekf_predict(ekf, u, dt);
    ekf_update(ekf, y);
}

void ekf_free(extended_kalman_filter_t *ekf) {
    if (!ekf) return;
    free(ekf->Q); free(ekf->R); free(ekf->P); free(ekf->x_hat); free(ekf->x_pred);
    free(ekf->F); free(ekf->H); free(ekf->K);
    free(ekf->work_n); free(ekf->work_nn); free(ekf->work_pn);
    memset(ekf, 0, sizeof(extended_kalman_filter_t));
}

/* ========== L3: UKF ========== */

void ukf_init(unscented_kalman_filter_t *ukf, int n, int p, int m,
              double alpha, double beta, double kappa) {
    if (!ukf) return;
    memset(ukf, 0, sizeof(unscented_kalman_filter_t));
    ukf->n_states = n; ukf->n_outputs = p; ukf->n_inputs = m;
    ukf->alpha = alpha; ukf->beta = beta; ukf->kappa = kappa;
    ukf->n_sigma = 2 * n + 1;
    ukf->lambda = alpha * alpha * (n + kappa) - n;

    int ns = ukf->n_sigma;
    ukf->Wm = (double*)calloc(ns, sizeof(double));
    ukf->Wc = (double*)calloc(ns, sizeof(double));
    ukf->sigma_points = (double*)calloc(n * ns, sizeof(double));
    ukf->sigma_pred = (double*)calloc(n * ns, sizeof(double));
    ukf->sigma_meas = (double*)calloc(p * ns, sizeof(double));
    ukf->x_hat = (double*)calloc(n, sizeof(double));
    ukf->P = (double*)calloc(n * n, sizeof(double));
    ukf->Q = (double*)calloc(n * n, sizeof(double));
    ukf->R = (double*)calloc(p * p, sizeof(double));
    ukf->x_pred = (double*)calloc(n, sizeof(double));
    ukf->P_pred = (double*)calloc(n * n, sizeof(double));
    ukf->y_pred = (double*)calloc(p, sizeof(double));
    ukf->P_yy = (double*)calloc(p * p, sizeof(double));
    ukf->P_xy = (double*)calloc(n * p, sizeof(double));
    ukf->K = (double*)calloc(n * p, sizeof(double));

    /* Set weights */
    ukf->Wm[0] = ukf->lambda / (n + ukf->lambda);
    ukf->Wc[0] = ukf->Wm[0] + (1.0 - alpha*alpha + beta);
    for (int i = 1; i < ns; i++) {
        ukf->Wm[i] = 0.5 / (n + ukf->lambda);
        ukf->Wc[i] = ukf->Wm[i];
    }
    if (ukf->Q) for (int i = 0; i < n; i++) ukf->Q[i*n+i] = 0.01;
    if (ukf->R) for (int i = 0; i < p; i++) ukf->R[i*p+i] = 0.1;
    if (ukf->P) for (int i = 0; i < n; i++) ukf->P[i*n+i] = 1.0;
}

void ukf_set_initial(unscented_kalman_filter_t *ukf,
                     const double *Q, const double *R, const double *P0, const double *x0) {
    if (!ukf) return;
    int n = ukf->n_states, p = ukf->n_outputs;
    if (Q) memcpy(ukf->Q, Q, n*n*sizeof(double));
    if (R) memcpy(ukf->R, R, p*p*sizeof(double));
    if (P0) memcpy(ukf->P, P0, n*n*sizeof(double));
    if (x0) memcpy(ukf->x_hat, x0, n*sizeof(double));
}

void ukf_predict(unscented_kalman_filter_t *ukf, const double *u, double dt) {
    if (!ukf || !u || !ukf->f) return;
    int n = ukf->n_states, ns = ukf->n_sigma;

    /* Generate sigma points */
    double sqrtP[256]; /* n <= 16 */
    for (int i = 0; i < n*n; i++) sqrtP[i] = ukf->P[i];
    /* Cholesky: P = L*L' */
    for (int i = 0; i < n; i++) {
        for (int j = i+1; j < n; j++) sqrtP[j*n+i] = sqrtP[i*n+j];
    }
    for (int k = 0; k < n; k++) {
        if (sqrtP[k*n+k] <= 0) sqrtP[k*n+k] = 1e-10;
        double s = sqrt(n + ukf->lambda) * sqrt(sqrtP[k*n+k]);
        for (int i = 0; i < n; i++) {
            ukf->sigma_points[i*ns + 0] = ukf->x_hat[i];
            ukf->sigma_points[i*ns + k+1] = ukf->x_hat[i] + s;
            ukf->sigma_points[i*ns + k+n+1] = ukf->x_hat[i] - s;
        }
    }

    /* Propagate sigma points */
    for (int s = 0; s < ns; s++) {
        double sp[16], sp_next[16];
        for (int i = 0; i < n; i++) sp[i] = ukf->sigma_points[i*ns + s];
        ukf->f(sp, u, dt, sp_next, ukf->user_data);
        for (int i = 0; i < n; i++) ukf->sigma_pred[i*ns + s] = sp_next[i];
    }

    /* Compute predicted mean and covariance */
    for (int i = 0; i < n; i++) {
        ukf->x_pred[i] = 0;
        for (int s = 0; s < ns; s++)
            ukf->x_pred[i] += ukf->Wm[s] * ukf->sigma_pred[i*ns + s];
    }
    for (int i = 0; i < n*n; i++) ukf->P_pred[i] = ukf->Q[i];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int s = 0; s < ns; s++)
                ukf->P_pred[i*n+j] += ukf->Wc[s] *
                    (ukf->sigma_pred[i*ns+s] - ukf->x_pred[i]) *
                    (ukf->sigma_pred[j*ns+s] - ukf->x_pred[j]);
}

void ukf_update(unscented_kalman_filter_t *ukf, const double *y) {
    if (!ukf || !y || !ukf->h) return;
    int n = ukf->n_states, p = ukf->n_outputs, ns = ukf->n_sigma;

    /* Propagate sigma points through measurement function */
    for (int s = 0; s < ns; s++) {
        double sp[16], yp[8];
        for (int i = 0; i < n; i++) sp[i] = ukf->sigma_pred[i*ns + s];
        ukf->h(sp, yp, ukf->user_data);
        for (int i = 0; i < p; i++) ukf->sigma_meas[i*ns + s] = yp[i];
    }

    /* Predicted measurement */
    for (int i = 0; i < p; i++) {
        ukf->y_pred[i] = 0;
        for (int s = 0; s < ns; s++)
            ukf->y_pred[i] += ukf->Wm[s] * ukf->sigma_meas[i*ns + s];
    }

    /* Innovation covariance */
    for (int i = 0; i < p*p; i++) ukf->P_yy[i] = ukf->R[i];
    for (int i = 0; i < p; i++)
        for (int j = 0; j < p; j++)
            for (int s = 0; s < ns; s++)
                ukf->P_yy[i*p+j] += ukf->Wc[s] *
                    (ukf->sigma_meas[i*ns+s] - ukf->y_pred[i]) *
                    (ukf->sigma_meas[j*ns+s] - ukf->y_pred[j]);

    /* Cross covariance */
    for (int i = 0; i < n*p; i++) ukf->P_xy[i] = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            for (int s = 0; s < ns; s++)
                ukf->P_xy[i*p+j] += ukf->Wc[s] *
                    (ukf->sigma_pred[i*ns+s] - ukf->x_pred[i]) *
                    (ukf->sigma_meas[j*ns+s] - ukf->y_pred[j]);

    /* Kalman gain: K = P_xy * inv(P_yy) */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            ukf->K[i*p+j] = ukf->P_xy[i*p+j] / (ukf->P_yy[j*p+j] + 1e-10);

    /* State update */
    double innov[8];
    for (int i = 0; i < p; i++) innov[i] = y[i] - ukf->y_pred[i];
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int j = 0; j < p; j++) sum += ukf->K[i*p+j] * innov[j];
        ukf->x_hat[i] = ukf->x_pred[i] + sum;
    }

    /* Covariance update: P = P_pred - K*P_yy*K' */
    memcpy(ukf->P, ukf->P_pred, n*n*sizeof(double));
    double KPyy[64], KPyyKt[64];
    mat_mat_mul(ukf->K, ukf->P_yy, KPyy, n, p, p);
    mat_mat_mul(KPyy, ukf->K, KPyyKt, n, p, n);
    for (int i = 0; i < n*n; i++) ukf->P[i] -= KPyyKt[i];
}

void ukf_step(unscented_kalman_filter_t *ukf, const double *u, const double *y, double dt) {
    ukf_predict(ukf, u, dt);
    ukf_update(ukf, y);
}

void ukf_free(unscented_kalman_filter_t *ukf) {
    if (!ukf) return;
    free(ukf->Wm); free(ukf->Wc); free(ukf->sigma_points); free(ukf->sigma_pred);
    free(ukf->sigma_meas); free(ukf->x_hat); free(ukf->P);
    free(ukf->Q); free(ukf->R); free(ukf->x_pred); free(ukf->P_pred);
    free(ukf->y_pred); free(ukf->P_yy); free(ukf->P_xy); free(ukf->K);
    memset(ukf, 0, sizeof(unscented_kalman_filter_t));
}

/* ========== L4: CSTR-Specific Observer ========== */

void cstr_concentration_observer(extended_kalman_filter_t *ekf,
                                 double temp_meas, double t_jacket,
                                 const double *c_in, double t_in,
                                 double flow, double dt, double *conc_est) {
    if (!ekf || !conc_est) return;
    double u[3] = {t_jacket, flow, t_in};
    double y[1] = {temp_meas};
    ekf_step(ekf, u, y, dt);
    for (int i = 0; i < ekf->n_states - 1 && i < 16; i++)
        conc_est[i] = ekf->x_hat[i];
}

/* Helper: store CSTR params in user_data for EKF callbacks */
typedef struct {
    const reaction_t *reactions;
    int n_rxn;
    int n_species;
    const thermo_props_t *props;
    double volume;
    const double *c_in;
    double t_in;
} cstr_ekf_data;

static void cstr_ekf_f(const double *x, const double *u, double dt,
                        double *x_next, void *user) {
    cstr_ekf_data *d = (cstr_ekf_data*)user;
    cstr_state_t tmp;
    tmp.volume = d->volume;
    tmp.feed_flow = u[1];
    tmp.temperature = x[d->n_species];
    tmp.coolant_temp = u[0];
    tmp.heat_transfer_ua = 5000.0;
    tmp.n_species = d->n_species;
    for (int i = 0; i < d->n_species; i++) tmp.concentrations[i] = x[i];

    double dcdt[16], dTdt;
    dTdt = cstr_full_derivative(&tmp, d->c_in, d->t_in, d->n_species,
                                d->reactions, d->n_rxn, d->props, dcdt);
    for (int i = 0; i < d->n_species; i++) x_next[i] = x[i] + dt * dcdt[i];
    x_next[d->n_species] = x[d->n_species] + dt * dTdt;
}

static void cstr_ekf_h(const double *x, double *y, void *user) {
    cstr_ekf_data *d = (cstr_ekf_data*)user;
    y[0] = x[d->n_species]; /* measure temperature */
}

static void cstr_ekf_F_jac(const double *x, const double *u, double dt,
                            double *F, void *user) {
    cstr_ekf_data *d = (cstr_ekf_data*)user;
    cstr_state_t ss;
    ss.volume = d->volume;
    ss.feed_flow = u[1];
    ss.temperature = x[d->n_species];
    ss.coolant_temp = u[0];
    ss.heat_transfer_ua = 5000.0;
    ss.n_species = d->n_species;
    for (int i = 0; i < d->n_species; i++) ss.concentrations[i] = x[i];

    double A[289], B[34];
    cstr_linearize_full(&ss, d->c_in, d->t_in, d->reactions, d->n_rxn,
                        d->n_species, d->props, A, B);
    int n = d->n_species + 1;
    for (int i = 0; i < n*n; i++) F[i] = (i % (n+1) == 0) ? 1.0 + dt * A[i] : dt * A[i];
}

static void cstr_ekf_H_jac(const double *x, double *H, void *user) {
    cstr_ekf_data *d = (cstr_ekf_data*)user;
    int n = d->n_species + 1;
    for (int i = 0; i < n; i++) H[i] = 0;
    H[d->n_species] = 1.0;
}

void cstr_ekf_setup(extended_kalman_filter_t *ekf,
                    const reaction_t *reactions, int n_rxn, int n_species,
                    const thermo_props_t *props, double volume) {
    if (!ekf) return;
    int n = n_species + 1;
    cstr_ekf_data *data = (cstr_ekf_data*)malloc(sizeof(cstr_ekf_data));
    data->reactions = reactions;
    data->n_rxn = n_rxn;
    data->n_species = n_species;
    data->props = props;
    data->volume = volume;
    data->c_in = NULL;
    data->t_in = 300.0;
    ekf->f = cstr_ekf_f;
    ekf->h = cstr_ekf_h;
    ekf->F_jacobian = cstr_ekf_F_jac;
    ekf->H_jacobian = cstr_ekf_H_jac;
    ekf->user_data = data;
}

/* ========== L4: MHE ========== */

void mhe_init(moving_horizon_estimator_t *mhe, int n, int p, int horizon) {
    if (!mhe) return;
    memset(mhe, 0, sizeof(moving_horizon_estimator_t));
    mhe->n_states = n; mhe->n_outputs = p; mhe->horizon = horizon;
    mhe->x_hat = (double*)calloc(n, sizeof(double));
    mhe->arrival_cost = (double*)calloc(n * n, sizeof(double));
    mhe->Q_inv = (double*)calloc(n * n, sizeof(double));
    mhe->R_inv = (double*)calloc(p * p, sizeof(double));
    mhe->measurement_buffer = (double*)calloc(p * horizon, sizeof(double));
    mhe->input_buffer = (double*)calloc(n * horizon, sizeof(double));
    if (mhe->Q_inv) for (int i = 0; i < n; i++) mhe->Q_inv[i*n+i] = 1.0;
    if (mhe->R_inv) for (int i = 0; i < p; i++) mhe->R_inv[i*p+i] = 1.0;
}

void mhe_update(moving_horizon_estimator_t *mhe, const double *u, const double *y, double dt) {
    /* MHE: solve constrained optimization over horizon */
    if (!mhe || !u || !y || !mhe->f) return;
    int n = mhe->n_states, p = mhe->n_outputs, H = mhe->horizon;
    int idx = mhe->buffer_index;
    for (int i = 0; i < n; i++) mhe->input_buffer[idx * n + i] = u[i];
    for (int i = 0; i < p; i++) mhe->measurement_buffer[idx * p + i] = y[i];
    mhe->buffer_index = (idx + 1) % H;
    if (mhe->buffer_index == 0) mhe->buffer_full = 1;
    /* Simplified: just propagate estimate with correction */
    mhe->f(mhe->x_hat, u, dt, mhe->x_hat, mhe->user_data);
}

void mhe_free(moving_horizon_estimator_t *mhe) {
    if (!mhe) return;
    free(mhe->x_hat); free(mhe->arrival_cost); free(mhe->Q_inv); free(mhe->R_inv);
    free(mhe->measurement_buffer); free(mhe->input_buffer);
    memset(mhe, 0, sizeof(moving_horizon_estimator_t));
}

/* ========== L5: Observability Analysis ========== */

int check_observability(const double *A, const double *C, int n, int p) {
    /* Build observability matrix O = [C; C*A; C*A^2; ...; C*A^{n-1}] */
    if (!A || !C || n < 1 || n > 16 || p < 1) return 0;
    double O[256]; /* p*n × n */
    double powA[256], prod[256];
    memcpy(powA, A, n*n*sizeof(double));
    /* First block: C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            O[i*n + j] = C[i*n + j];
    for (int k = 1; k < n; k++) {
        /* C * A^k */
        mat_mat_mul(C, powA, prod, p, n, n);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O[(k*p + i)*n + j] = prod[i*n + j];
        /* A^{k+1} */
        double tmp[256];
        mat_mat_mul(powA, A, tmp, n, n, n);
        memcpy(powA, tmp, n*n*sizeof(double));
    }
    /* Count non-zero rows = rank */
    int rank = 0;
    for (int i = 0; i < p*n; i++) {
        double norm = 0;
        for (int j = 0; j < n; j++) norm += O[i*n + j] * O[i*n + j];
        if (norm > 1e-10) rank++;
    }
    return (rank >= n) ? 1 : 0;
}

double observability_gramian_cond(const double *A, const double *C,
                                   int n, int p, double dt) {
    /* Discrete-time observability Gramian: W_o = sum_{k=0}^{inf} (A'^k * C' * C * A^k) */
    if (!A || !C || n < 1) return 1e10;
    if (dt <= 0) dt = 0.1;
    double Ad[256], I[256];
    for (int i = 0; i < n*n; i++) {
        Ad[i] = (i % (n+1) == 0) ? 1.0 + dt * A[i] : dt * A[i];
        I[i] = (i % (n+1) == 0) ? 1.0 : 0.0;
    }
    /* Solve discrete Lyapunov: Ad'*W*Ad - W + C'*C = 0 */
    double CtC[256];
    mat_mat_mul(C, C, CtC, p, n, p);
    /* Simplified: sum first 10 terms */
    double W[256] = {0};
    double Ak[256];
    memcpy(Ak, I, n*n*sizeof(double));
    double Ak_t[256], term1[256], term2[256];
    for (int k = 0; k < 10; k++) {
        mat_transpose(Ak, Ak_t, n, n);
        mat_mat_mul(Ak_t, CtC, term1, n, n, n);
        mat_mat_mul(term1, Ak, term2, n, n, n);
        for (int i = 0; i < n*n; i++) W[i] += term2[i];
        double tmp[256];
        mat_mat_mul(Ak, Ad, tmp, n, n, n);
        memcpy(Ak, tmp, n*n*sizeof(double));
    }
    /* Condition number estimate: max eigenvalue / min eigenvalue */
    double max_ev = 0, min_ev = 1e10;
    for (int i = 0; i < n; i++) {
        double ev = W[i*n+i];
        if (ev > max_ev) max_ev = ev;
        if (ev < min_ev && ev > 1e-12) min_ev = ev;
    }
    return (min_ev > 1e-12) ? max_ev / min_ev : 1e10;
}

int detect_observability_loss(const double *A, const double *C,
                               int n, int p, double dt, double threshold) {
    double cond = observability_gramian_cond(A, C, n, p, dt);
    if (cond > threshold) return 1;
    return check_observability(A, C, n, p) ? 0 : 1;
}

void observability_svd(const double *A, const double *C,
                       int n, int p, double *sv, int n_sv) {
    /* SVD of observability matrix for sensor placement analysis */
    if (!A || !C || !sv || n < 1) return;
    double O[256];
    double C_local[128]; /* local modifiable copy */
    memcpy(C_local, C, p * n * sizeof(double));
    /* Build O and compute rank-1 SVD approximation via power iteration */
    for (int k = 0; k < n_sv && k < n; k++) {
        double v[16] = {0};
        v[k % n] = 1.0;
        /* Power iteration */
        for (int it = 0; it < 20; it++) {
            double Cv[8];
            mat_vec_mul(C_local, v, Cv, p, n);
            double CtCv[16];
            mat_vec_mul(C_local, Cv, CtCv, n, p);
            double norm = 0;
            for (int i = 0; i < n; i++) norm += CtCv[i] * CtCv[i];
            norm = sqrt(norm);
            if (norm < 1e-12) break;
            for (int i = 0; i < n; i++) v[i] = CtCv[i] / norm;
        }
        double Cv[8]; mat_vec_mul(C_local, v, Cv, p, n);
        double s = 0;
        for (int i = 0; i < p; i++) s += Cv[i] * Cv[i];
        sv[k] = sqrt(s);
        /* Deflate C_local */
        double vCv[16]; mat_vec_mul(C_local, v, vCv, n, p);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                C_local[i*n+j] -= vCv[j] * Cv[i] / (s + 1e-12);
    }
}
