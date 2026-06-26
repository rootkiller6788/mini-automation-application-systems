/**
 * @file reactor_observer.h
 * @brief State estimation and observers for process reactors
 *
 * Covers L2: observability, state estimation
 * Covers L3: Kalman filter, extended Kalman filter, Luenberger observer
 * Covers L7: soft sensing for reactor concentration estimation
 *
 * In many reactors, concentrations cannot be measured online.
 * Observers estimate unmeasured states from temperature measurements.
 *
 * Course: MIT 6.241, Stanford ENGR207B, ETH 151-0555, Tsinghua 现代控制理论
 */

#ifndef REACTOR_OBSERVER_H
#define REACTOR_OBSERVER_H

#include "reactor_model.h"

/* ==========================================================================
 * L1: Observer Structures
 * ========================================================================== */

/** Luenberger observer for linear(ized) systems */
typedef struct {
    int n_states;
    int n_outputs;
    int n_inputs;
    double *A;            /**< System matrix (n×n, row-major) */
    double *B;            /**< Input matrix (n×m) */
    double *C;            /**< Output matrix (p×n) */
    double *L;            /**< Observer gain (n×p) */
    double *x_hat;        /**< Estimated state */
    double *y_hat;        /**< Estimated output */
    double *work;         /**< Temporary workspace (n) */
} luenberger_observer_t;

/** Continuous-time Kalman-Bucy filter */
typedef struct {
    int n_states;
    int n_outputs;
    int n_inputs;
    double *A;            /**< System matrix */
    double *B;            /**< Input matrix */
    double *C;            /**< Output matrix */
    double *Q;            /**< Process noise covariance */
    double *R;            /**< Measurement noise covariance */
    double *P;            /**< Error covariance matrix */
    double *K;            /**< Kalman gain */
    double *x_hat;        /**< State estimate */
    double *work1;        /**< Workspace */
    double *work2;        /**< Workspace */
} kalman_bucy_t;

/** Extended Kalman Filter for nonlinear reactor */
typedef struct {
    int n_states;
    int n_outputs;
    int n_inputs;
    double *Q;            /**< Process noise covariance */
    double *R;            /**< Measurement noise covariance */
    double *P;            /**< Error covariance */
    double *x_hat;        /**< State estimate */
    double *x_pred;       /**< Predicted state */
    double *F;            /**< Linearized state transition (n×n) */
    double *H;            /**< Linearized measurement (p×n) */
    double *K;            /**< Kalman gain (n×p) */
    double *work_n;       /**< Workspace size n */
    double *work_nn;      /**< Workspace size n×n */
    double *work_pn;      /**< Workspace size p×n */

    /** Nonlinear state transition function f(x,u,dt) */
    void (*f)(const double *x, const double *u, double dt,
              double *x_next, void *user_data);
    /** Nonlinear measurement function h(x) */
    void (*h)(const double *x, double *y, void *user_data);
    /** Jacobian of f w.r.t. x */
    void (*F_jacobian)(const double *x, const double *u, double dt,
                       double *F_out, void *user_data);
    /** Jacobian of h w.r.t. x */
    void (*H_jacobian)(const double *x, double *H_out, void *user_data);
    void *user_data;
} extended_kalman_filter_t;

/** Unscented Kalman Filter (UKF) for highly nonlinear systems */
typedef struct {
    int n_states;
    int n_outputs;
    int n_inputs;
    int n_sigma;          /**< 2*n_states + 1 */
    double alpha;         /**< Sigma point spread parameter */
    double beta;          /**< Prior knowledge (2 for Gaussian) */
    double kappa;         /**< Secondary scaling (0 or 3-n_states) */
    double lambda;        /**< Composite scaling */
    double *Wm;           /**< Sigma point weights (mean) */
    double *Wc;           /**< Sigma point weights (covariance) */
    double *sigma_points; /**< Sigma points matrix n×(2n+1) */
    double *sigma_pred;   /**< Predicted sigma points */
    double *sigma_meas;   /**< Measurement sigma points */
    double *x_hat;        /**< State estimate */
    double *P;            /**< Error covariance */
    double *Q;            /**< Process noise covariance */
    double *R;            /**< Measurement noise covariance */
    double *x_pred;       /**< Predicted state mean */
    double *P_pred;       /**< Predicted covariance */
    double *y_pred;       /**< Predicted measurement mean */
    double *P_yy;         /**< Innovation covariance */
    double *P_xy;         /**< Cross covariance */
    double *K;            /**< Kalman gain */

    void (*f)(const double *x, const double *u, double dt,
              double *x_next, void *user_data);
    void (*h)(const double *x, double *y, void *user_data);
    void *user_data;
} unscented_kalman_filter_t;

/** Moving Horizon Estimator (MHE) for constrained estimation */
typedef struct {
    int n_states;
    int n_outputs;
    int horizon;          /**< Estimation horizon length */
    double *x_hat;        /**< Current state estimate */
    double *arrival_cost; /**< Arrival cost matrix (n×n) */
    double *Q_inv;        /**< Inverse process noise covariance */
    double *R_inv;        /**< Inverse measurement noise covariance */
    double *measurement_buffer;
    double *input_buffer;
    int buffer_index;
    int buffer_full;

    void (*f)(const double *x, const double *u, double dt,
              double *x_next, void *user_data);
    void (*h)(const double *x, double *y, void *user_data);
    void *user_data;
} moving_horizon_estimator_t;

/* ==========================================================================
 * L2: Observer Initialization and Lifecycle
 * ========================================================================== */

/** Initialize Luenberger observer */
void luenberger_init(luenberger_observer_t *obs, int n_states,
                     int n_outputs, int n_inputs);

/** Set Luenberger observer system matrices */
void luenberger_set_system(luenberger_observer_t *obs,
                           const double *A, const double *B, const double *C);

/** Compute observer gain by pole placement */
void luenberger_pole_placement(luenberger_observer_t *obs,
                               const double *poles);

/** Luenberger observer update: dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat) */
void luenberger_update(luenberger_observer_t *obs,
                       const double *u, const double *y, double dt);

/** Free Luenberger observer */
void luenberger_free(luenberger_observer_t *obs);

/** Initialize Kalman-Bucy filter */
void kalman_bucy_init(kalman_bucy_t *kf, int n_states, int n_outputs,
                      int n_inputs);

/** Set Kalman-Bucy system and noise matrices */
void kalman_bucy_set_system(kalman_bucy_t *kf,
                            const double *A, const double *B, const double *C,
                            const double *Q, const double *R,
                            const double *P0, const double *x0);

/** Kalman-Bucy filter continuous update */
void kalman_bucy_update(kalman_bucy_t *kf, const double *u,
                        const double *y, double dt);

/** Free Kalman-Bucy filter */
void kalman_bucy_free(kalman_bucy_t *kf);

/* ==========================================================================
 * L3: EKF and UKF for Nonlinear Reactors
 * ========================================================================== */

/** Initialize EKF */
void ekf_init(extended_kalman_filter_t *ekf, int n_states,
              int n_outputs, int n_inputs);

/** Set EKF noise covariances and initial state */
void ekf_set_initial(extended_kalman_filter_t *ekf,
                     const double *Q, const double *R,
                     const double *P0, const double *x0);

/** EKF predict step */
void ekf_predict(extended_kalman_filter_t *ekf, const double *u, double dt);

/** EKF update step (incorporate measurement) */
void ekf_update(extended_kalman_filter_t *ekf, const double *y);

/** EKF combined predict + update */
void ekf_step(extended_kalman_filter_t *ekf, const double *u,
              const double *y, double dt);

/** Free EKF */
void ekf_free(extended_kalman_filter_t *ekf);

/** Initialize UKF */
void ukf_init(unscented_kalman_filter_t *ukf, int n_states,
              int n_outputs, int n_inputs,
              double alpha, double beta, double kappa);

/** Set UKF noise and initial state */
void ukf_set_initial(unscented_kalman_filter_t *ukf,
                     const double *Q, const double *R,
                     const double *P0, const double *x0);

/** UKF predict step */
void ukf_predict(unscented_kalman_filter_t *ukf, const double *u, double dt);

/** UKF update step */
void ukf_update(unscented_kalman_filter_t *ukf, const double *y);

/** UKF combined step */
void ukf_step(unscented_kalman_filter_t *ukf, const double *u,
              const double *y, double dt);

/** Free UKF */
void ukf_free(unscented_kalman_filter_t *ukf);

/* ==========================================================================
 * L4: CSTR-Specific Observers
 * ========================================================================== */

/**
 * @brief CSTR concentration observer from temperature measurement
 *
 * For an exothermic CSTR where only temperature is measured,
 * estimate unmeasured reactant concentration using EKF.
 *
 * @param ekf       Pre-configured EKF (set up for CSTR)
 * @param temp_meas Temperature measurement (K)
 * @param t_jacket  Jacket temperature input (K)
 * @param c_in      Inlet concentrations
 * @param t_in      Inlet temperature (K)
 * @param flow      Feed flow rate (m³/s)
 * @param dt        Time step (s)
 * @param conc_est  Output: estimated concentrations
 */
void cstr_concentration_observer(extended_kalman_filter_t *ekf,
                                 double temp_meas, double t_jacket,
                                 const double *c_in, double t_in,
                                 double flow, double dt, double *conc_est);

/**
 * @brief CSTR EKF setup helper: configures transition and measurement functions
 */
void cstr_ekf_setup(extended_kalman_filter_t *ekf,
                    const reaction_t *reactions, int n_rxn, int n_species,
                    const thermo_props_t *props, double volume);

/** Initialize MHE */
void mhe_init(moving_horizon_estimator_t *mhe, int n_states,
              int n_outputs, int horizon);

/** MHE update with new measurement */
void mhe_update(moving_horizon_estimator_t *mhe, const double *u,
                const double *y, double dt);

/** Free MHE */
void mhe_free(moving_horizon_estimator_t *mhe);

/* ==========================================================================
 * L5: Observability Analysis
 * ========================================================================== */

/** Check observability of linear (A,C) pair via rank test */
int check_observability(const double *A, const double *C,
                        int n_states, int n_outputs);

/** Condition number of observability Gramian */
double observability_gramian_cond(const double *A, const double *C,
                                  int n_states, int n_outputs, double dt);

/** Detect loss of observability via condition number threshold */
int detect_observability_loss(const double *A, const double *C,
                              int n_states, int n_outputs,
                              double dt, double threshold);

/** Singular value decomposition of observability matrix (for sensor placement) */
void observability_svd(const double *A, const double *C,
                       int n_states, int n_outputs,
                       double *singular_values, int n_sv);

#endif /* REACTOR_OBSERVER_H */
