/**
 * @file process_utils.h
 * @brief Numerical utilities for process control computation
 *
 * Covers L3: numerical linear algebra for reactor simulation
 * Covers L5: ODE integrators, optimization, matrix operations
 *
 * Course: MIT 6.241, Stanford ENGR207B, ETH 151-0555
 */

#ifndef PROCESS_UTILS_H
#define PROCESS_UTILS_H

#include <stddef.h>

/* ==========================================================================
 * L3: Linear Algebra Operations
 * ========================================================================== */

/** Matrix-vector multiply: y = A*x (row-major, A is m×n) */
void mat_vec_mul(const double *A, const double *x, double *y, int m, int n);

/** Matrix-matrix multiply: C = A*B (all row-major, A:m×k, B:k×n, C:m×n) */
void mat_mat_mul(const double *A, const double *B, double *C,
                 int m, int k, int n);

/** Matrix transpose: B = A^T (A:m×n, B:n×m) */
void mat_transpose(const double *A, double *B, int m, int n);

/** Matrix addition: C = A + B */
void mat_add(const double *A, const double *B, double *C, int m, int n);

/** Matrix subtraction: C = A - B */
void mat_sub(const double *A, const double *B, double *C, int m, int n);

/** Matrix scaling: B = alpha * A */
void mat_scale(const double *A, double alpha, double *B, int m, int n);

/** Matrix identity: set A to identity matrix (n×n) */
void mat_identity(double *A, int n);

/** Matrix copy: B = A */
void mat_copy(const double *A, double *B, int m, int n);

/** Vector copy: y = x */
void vec_copy(const double *x, double *y, int n);

/** Vector norm L2: ||x||_2 = sqrt(sum x_i^2) */
double vec_norm_l2(const double *x, int n);

/** Vector norm L-infinity: ||x||_oo = max(|x_i|) */
double vec_norm_linf(const double *x, int n);

/** Vector dot product: sum(x_i * y_i) */
double vec_dot(const double *x, const double *y, int n);

/** Vector scale + add: y = alpha*x + y (BLAS axpy) */
void vec_axpy(double alpha, const double *x, double *y, int n);

/** Solve linear system Ax = b by LU decomposition (no pivoting) */
int solve_lu(const double *A, const double *b, double *x, int n);

/** Solve linear system with partial pivoting */
int solve_lu_pivot(double *A, double *b, double *x, int n);

/** Cholesky decomposition: A = L*L^T (A must be symmetric positive definite) */
int cholesky_decompose(const double *A, double *L, int n);

/** Solve using Cholesky factor (forward+backward substitution) */
void cholesky_solve(const double *L, const double *b, double *x, int n);

/** Matrix determinant (via LU) */
double mat_det(const double *A, int n);

/** Matrix condition number estimate (1-norm) */
double mat_cond_est(const double *A, int n);

/** Eigenvalues of symmetric 2×2 matrix (closed form) */
void eigen_sym_2x2(const double *A, double *lambda1, double *lambda2);

/** Eigenvalues of symmetric 3×3 matrix (analytical via cubic) */
int eigen_sym_3x3(const double *A, double *eigenvalues);

/** QR decomposition (Householder) */
void qr_decompose(double *A, double *Q, double *R, int m, int n);

/** Singular value decomposition (Jacobi method, n <= 16) */
int svd_jacobi(double *A, int m, int n, double *U, double *S, double *Vt);

/** Compute rank of matrix via SVD tolerance */
int mat_rank(const double *A, int m, int n, double tol);

/** Matrix exponential via Padé approximation (scaling+squaring) */
void mat_exp(const double *A, double *expA, int n);

/** Discrete-time system: A_d = exp(A*dt), B_d = int_0^dt exp(A*s)*B ds */
void discretize_system(const double *A, const double *B, int n_states,
                       int n_inputs, double dt, double *Ad, double *Bd);

/** Solve continuous-time Lyapunov: A*P + P*A^T + Q = 0 */
int solve_lyapunov(const double *A, const double *Q, double *P, int n);

/** Solve discrete-time Lyapunov: A*P*A^T - P + Q = 0 */
int solve_dlyapunov(const double *A, const double *Q, double *P, int n);

/** Solve algebraic Riccati equation (ARE): A^T*P + P*A - P*B*R^{-1}*B^T*P + Q = 0 */
int solve_are(const double *A, const double *B, const double *Q,
              const double *R, double *P, int n_states, int n_inputs);

/** Compute LQR gain: K = R^{-1} * B^T * P */
void lqr_gain(const double *B, const double *R, const double *P,
              double *K, int n_states, int n_inputs);

/* ==========================================================================
 * L5: ODE Integration and Numerical Methods
 * ========================================================================== */

/** ODE right-hand side function type: dx/dt = f(t, x, params) */
typedef void (*ode_func_t)(double t, const double *x, double *dxdt,
                           void *params);

/** Forward Euler: x_{k+1} = x_k + dt * f(t_k, x_k) */
void ode_euler_step(ode_func_t f, double t, const double *x, double *x_next,
                    double dt, void *params, int n);

/** RK4 (classical Runge-Kutta 4th order) */
void ode_rk4_step(ode_func_t f, double t, const double *x, double *x_next,
                  double dt, void *params, int n);

/** RK45 (Dormand-Prince 5(4)) adaptive step */
int ode_rk45_step(ode_func_t f, double *t, double *x, double *dt,
                  double *x_out, double *err_out, void *params, int n,
                  double abstol, double reltol);

/** Backward Euler (implicit) for stiff ODEs */
int ode_backward_euler_step(ode_func_t f, double t, const double *x,
                            double *x_next, double dt, void *params, int n);

/** Rosenbrock method (semi-implicit, good for stiff reactor ODEs) */
void ode_rosenbrock_step(ode_func_t f, double t, const double *x,
                         double *x_next, double dt, void *params, int n);

/** Integrate ODE over interval using fixed-step RK4 */
int ode_integrate_rk4(ode_func_t f, double t0, double tf,
                      const double *x0, double *x_out, int n_steps,
                      void *params, int n);

/** Integrate ODE with adaptive RK45 */
int ode_integrate_rk45(ode_func_t f, double t0, double tf,
                       double *x, double *dt, void *params, int n,
                       double abstol, double reltol, int max_steps);

/* ==========================================================================
 * L5: Optimization Methods
 * ========================================================================== */

/** Golden-section search for univariate minimization */
double golden_section_search(double (*func)(double, void*), double a, double b,
                             void *params, double tol, int max_iter);

/** Newton-Raphson root finding */
double newton_raphson(double (*func)(double, void*),
                      double (*deriv)(double, void*),
                      double x0, void *params, double tol, int max_iter);

/** Multivariate Newton's method for f(x) = 0 */
int newton_multivariate(void (*f)(const double*, double*, void*),
                        void (*jac)(const double*, double*, void*),
                        double *x, int n, void *params,
                        double tol, int max_iter);

/** Nelder-Mead simplex (derivative-free multivariate optimization) */
int nelder_mead(double (*func)(const double*, void*), double *x, int n,
                void *params, double tol, int max_iter);

/** Quadratic programming (active-set for small QP) */
int qp_active_set(const double *H, const double *f,
                  const double *A, const double *b,
                  double *x, int n_vars, int n_constraints, int max_iter);

/** Simple QP solver for MPC: minimize 0.5*x'Hx + f'x s.t. lb <= x <= ub */
int qp_box_constrained(const double *H, const double *f,
                       const double *lb, const double *ub,
                       double *x, int n, int max_iter);

/* ==========================================================================
 * L5: Interpolation and Signal Processing
 * ========================================================================== */

/** Linear interpolation */
double interp_linear(double x, const double *x_table, const double *y_table,
                     int n_points);

/** Cubic spline interpolation */
double interp_cubic_spline(double x, const double *x_table,
                           const double *y_table, int n_points,
                           const double *y2);

/** Compute cubic spline second derivatives (natural spline) */
void spline_natural(const double *x, const double *y, int n, double *y2);

/** Exponential moving average filter */
double ema_filter(double new_value, double prev_filtered, double alpha);

/** Butterworth lowpass filter (2nd order, bilinear transform) */
typedef struct {
    double b0, b1, b2;     /**< Feedforward coefficients */
    double a1, a2;         /**< Feedback coefficients */
    double x1, x2;         /**< Input history */
    double y1, y2;         /**< Output history */
} butterworth_lp_t;

/** Initialize 2nd-order Butterworth lowpass */
void butterworth_lp_init(butterworth_lp_t *filt, double cutoff_hz,
                         double sample_rate_hz);

/** Apply Butterworth filter to single sample */
double butterworth_lp_apply(butterworth_lp_t *filt, double input);

/** Compute signal-to-noise ratio */
double compute_snr(const double *signal, const double *noisy, int n);

/** Deadband filter */
double deadband_filter(double value, double prev_output, double deadband);

/** Rate limiter */
double rate_limiter(double desired, double prev_output, double max_rate,
                    double dt);

#endif /* PROCESS_UTILS_H */
