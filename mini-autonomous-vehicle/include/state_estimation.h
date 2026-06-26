/**
 * @file state_estimation.h
 * @brief State estimation and sensor fusion for autonomous vehicles
 *
 * L1 -- Definitions: State vector, measurement vector, process noise,
 *       measurement noise, covariance matrix, innovation
 * L2 -- Core Concepts: Observability, filter consistency, bias estimation,
 *       IMU preintegration, GPS-IMU fusion, dead reckoning
 * L3 -- Mathematical Structures: Gaussian probability, Bayes filter,
 *       Sigma-point transform (UT), Lie group SE(3) for IMU
 * L4 -- Fundamental Laws: Kalman filter optimality (minimum variance),
 *       observability Gramian, information filter duality
 * L5 -- Computational Methods: Kalman predict/update, Extended Kalman,
 *       Unscented Kalman (UKF), Particle filter, covariance propagation
 * L6 -- Canonical Systems: GPS+IMU for autonomous driving (Stanford),
 *       visual-inertial odometry (ETH), lidar localization (Berkeley)
 *
 * Course alignment:
 *   MIT 6.241 Dynamic Systems -- state estimation
 *   Stanford ENGR207B Linear Systems -- Kalman filter
 *   Berkeley ME232 -- sensor fusion
 *   Caltech CDS 240 -- optimal estimation
 *   ETH 151-0555 -- linear estimation
 *   Cambridge 3F2 -- estimation and filtering
 *   Georgia Tech AE 6530 -- navigation filters
 *   Purdue ME 675 -- stochastic estimation
 *   Tsinghua -- multisensor fusion
 *
 * Textbook: Simon, "Optimal State Estimation" (2006)
 *           Thrun, Burgard, Fox, "Probabilistic Robotics" (2005)
 *           Bar-Shalom, Li, Kirubarajan, "Estimation with Applications" (2001)
 */

#ifndef STATE_ESTIMATION_H
#define STATE_ESTIMATION_H

#include "vehicle_model.h"
#include "path_planning.h"
#include <stddef.h>

#define SE_MAX_STATE 12
#define SE_MAX_MEAS 12
#define SE_MAX_PARTICLES 4096
#define SE_EPS 1e-10

/* ==========================================================================
 * L1: Estimation types
 * ========================================================================== */

/** General state estimation state vector. */
typedef struct {
    double  x[SE_MAX_STATE];        /**< state vector */
    double  P[SE_MAX_STATE * SE_MAX_STATE]; /**< covariance matrix, row-major */
    int     dim;                    /**< state dimension */
} EstimateState;

/** General measurement vector. */
typedef struct {
    double  z[SE_MAX_MEAS];         /**< measurement vector */
    double  R[SE_MAX_MEAS * SE_MAX_MEAS]; /**< measurement noise covariance */
    int     dim;                    /**< measurement dimension */
} MeasurementVector;

/** Linear system model: x_{k+1} = A x_k + B u_k + w_k. */
typedef struct {
    double A[SE_MAX_STATE * SE_MAX_STATE];
    double B[SE_MAX_STATE * SE_MAX_MEAS];
    double Q[SE_MAX_STATE * SE_MAX_STATE];
    int    state_dim;
    int    input_dim;
} LinearSystemModel;

/** Nonlinear system model: x_{k+1} = f(x_k, u_k) + w_k. */
typedef void (*StateTransitionFunc)(const double *x, const double *u, int n, int m, double *x_next);
typedef void (*MeasurementFunc)(const double *x, int n, double *z, int m);

/** IMU measurement (accelerometer + gyroscope). */
typedef struct {
    double ax;   /**< x acceleration, body frame (m/s^2) */
    double ay;   /**< y acceleration, body frame (m/s^2) */
    double az;   /**< z acceleration, body frame (m/s^2) */
    double wx;   /**< roll rate (rad/s) */
    double wy;   /**< pitch rate (rad/s) */
    double wz;   /**< yaw rate (rad/s) */
    double dt;   /**< time since last IMU sample (s) */
} IMUMeasurement;

/** GPS measurement in global coordinates. */
typedef struct {
    double latitude;   /**< latitude (deg) */
    double longitude;  /**< longitude (deg) */
    double altitude;   /**< altitude (m) */
    double speed;      /**< ground speed (m/s) */
    double course;     /**< course over ground (rad) */
    double hdop;       /**< horizontal dilution of precision */
    int    fix_quality; /**< 0=none, 1=GPS, 2=DGPS, 4=RTK fixed */
} GPSMeasurement;

/** Full vehicle navigation state. */
typedef struct {
    double x;           /**< east position (m) */
    double y;           /**< north position (m) */
    double z;           /**< altitude (m) */
    double vx;          /**< east velocity (m/s) */
    double vy;          /**< north velocity (m/s) */
    double vz;          /**< vertical velocity (m/s) */
    double roll;        /**< roll angle (rad) */
    double pitch;       /**< pitch angle (rad) */
    double yaw;         /**< yaw angle (rad) */
    double gyro_bias_x; /**< gyroscope bias x (rad/s) */
    double gyro_bias_y; /**< gyroscope bias y (rad/s) */
    double gyro_bias_z; /**< gyroscope bias z (rad/s) */
} NavState15;

/* ==========================================================================
 * L2: Core estimation operations
 * ========================================================================== */

/** Initialize estimate with mean and covariance. */
void estimate_init(EstimateState *est, int dim,
                   const double *x0, const double *P0);

/** Extract sub-block from covariance matrix. */
void covariance_subblock(const EstimateState *est,
                         int start_row, int start_col, int n,
                         double *sub_P);

/** Compute Mahalanobis distance for outlier rejection. */
double mahalanobis_distance(const double *z, const double *z_pred,
                            const double *S, int m);

/** Innovation (measurement residual): nu = z - h(x_pred). */
void compute_innovation(const double *z, const double *z_pred,
                        int m, double *nu);

/** Innovation covariance: S = H*P*H' + R. */
void innovation_covariance(const double *H, const double *P,
                           const double *R, int m, int n, double *S);

/** Normalized innovation squared (NIS) for filter consistency test. */
double nis_test(const double *nu, const double *S, int m);

/** Covariance intersection for decentralized fusion. */
void covariance_intersection(const double *Pa, const double *xa,
                             const double *Pb, const double *xb,
                             int n, double omega, double *P_fused, double *x_fused);

/* ==========================================================================
 * L3: Matrix operations for estimation
 * ========================================================================== */

/** Matrix-vector multiply: y = A*x (A is n x m, row-major). */
void se_mat_vec_mul(const double *A, const double *x, int n, int m, double *y);

/** Matrix-matrix multiply: C = A*B (row-major). */
void se_mat_mat_mul(const double *A, const double *B,
                    int n, int k, int m, double *C);

/** Matrix transpose multiply: C = A'*B. */
void se_mat_transpose_mul(const double *A, const double *B,
                          int k, int n, int m, double *C);

/** Matrix addition: C = A + B. */
void se_mat_add(const double *A, const double *B, int n, int m, double *C);

/** Matrix subtraction: C = A - B. */
void se_mat_sub(const double *A, const double *B, int n, int m, double *C);

/** Cholesky decomposition: A = L*L'. Returns 0 on success. */
int se_cholesky(const double *A, int n, double *L);

/** Forward substitution: solve L*y = b for y (L is lower triangular). */
void se_forward_sub(const double *L, const double *b, int n, double *y);

/** Back substitution: solve U*x = y for x (U is upper triangular). */
void se_back_sub(const double *U, const double *y, int n, double *x);

/** Matrix inverse using Cholesky for symmetric positive definite matrices. */
int se_spd_inverse(const double *A, int n, double *A_inv);

/** Compute determinant of SPD matrix from Cholesky decomposition. */
double se_spd_det_from_cholesky(const double *L, int n);

/* ==========================================================================
 * L4: Kalman Filter (linear optimal estimation)
 * ========================================================================== */

/**
 * Linear Kalman filter predict step.
 *
 * x_pred = A*x + B*u
 * P_pred = A*P*A' + Q
 *
 * Theorem (Kalman 1960): The Kalman filter is the minimum-variance
 * unbiased estimator for linear Gaussian systems.
 */
void kalman_predict(EstimateState *est, const LinearSystemModel *model,
                    const double *u);

/**
 * Linear Kalman filter update step.
 *
 * K = P_pred*H'*(H*P_pred*H' + R)^{-1}
 * x = x_pred + K*(z - H*x_pred)
 * P = (I - K*H)*P_pred
 *
 * Uses Joseph form for numerical stability.
 */
int kalman_update(EstimateState *est, const double *H,
                  const MeasurementVector *meas);

/**
 * Full Kalman filter step (predict + update).
 */
int kalman_filter_step(EstimateState *est, const LinearSystemModel *model,
                       const double *u, const double *H,
                       const MeasurementVector *meas);

/**
 * Steady-state Kalman gain computation.
 * Solves DARE for constant-gain filter.
 */
int kalman_steady_gain(const LinearSystemModel *model, const double *H,
                       const MeasurementVector *meas, int n, int m,
                       double *K_steady);

/**
 * Information filter (inverse covariance form).
 * Useful for decentralized fusion and initialization with no prior.
 */
void information_filter_predict(EstimateState *est,
                                const LinearSystemModel *model,
                                const double *u,
                                double *Y, double *y_info);

void information_filter_update(double *Y, double *y_info, int n,
                               const double *H, const MeasurementVector *meas,
                               EstimateState *est);

/* ==========================================================================
 * L5: Extended Kalman Filter (EKF)
 * ========================================================================== */

/**
 * EKF predict step for nonlinear dynamics.
 *
 * x_pred = f(x, u)
 * P_pred = F*P*F' + Q
 * where F = Jacobian of f wrt x at current estimate.
 */
void ekf_predict(EstimateState *est, StateTransitionFunc f,
                 const double *u, int n, int m,
                 const double *Q,
                 void (*jacobian_f)(const double*, const double*, int, int, double*));

/**
 * EKF update step with nonlinear measurement model.
 *
 * K = P_pred*H'*(H*P_pred*H' + R)^{-1}
 * x = x_pred + K*(z - h(x_pred))
 * P = (I - K*H)*P_pred
 * where H = Jacobian of h wrt x at predicted state.
 */
int ekf_update(EstimateState *est, MeasurementFunc h,
               const MeasurementVector *meas, int n,
               void (*jacobian_h)(const double*, int, int, double*));

/**
 * EKF full step with IMU prediction and GPS update.
 */
int ekf_imu_gps_step(EstimateState *est, const IMUMeasurement *imu,
                     const GPSMeasurement *gps,
                     const double *imu_noise, const double *gps_noise,
                     double dt);

/**
 * Iterated EKF: re-linearizes measurement around updated estimate.
 * Reduces linearization error for highly nonlinear measurements.
 */
int iekf_update(EstimateState *est, MeasurementFunc h,
                const MeasurementVector *meas, int n,
                void (*jacobian_h)(const double*, int, int, double*),
                int max_iter, double tol);

/* ==========================================================================
 * L5: Unscented Kalman Filter (UKF)
 * ========================================================================== */

/**
 * Generate 2n+1 sigma points from mean and covariance.
 * Uses Van der Merwe's scaled sigma point parameterization.
 */
void ukf_sigma_points(const double *x, const double *P, int n,
                      double alpha, double beta, double kappa,
                      double *sigma_points, double *weights_mean,
                      double *weights_cov);

/**
 * UKF predict: propagate sigma points through nonlinear dynamics,
 * recompute mean and covariance.
 */
void ukf_predict(EstimateState *est, StateTransitionFunc f,
                 const double *u, int n, int m, const double *Q,
                 double alpha, double beta, double kappa);

/**
 * UKF update: propagate sigma points through measurement model.
 */
int ukf_update(EstimateState *est, MeasurementFunc h,
               const MeasurementVector *meas, int n,
               double alpha, double beta, double kappa);

/**
 * UKF for vehicle state estimation with IMU + GPS.
 */
int ukf_vehicle_estimation(const IMUMeasurement *imu,
                           const GPSMeasurement *gps,
                           const VehicleParams *vp,
                           NavState15 *nav_state);

/* ==========================================================================
 * L5: Particle Filter
 * ========================================================================== */

typedef struct {
    double  x[SE_MAX_STATE];
    double  weight;
} Particle;

typedef struct {
    Particle particles[SE_MAX_PARTICLES];
    int      num_particles;
    int      state_dim;
} ParticleFilter;

/** Initialize particle filter with Gaussian proposal. */
void pf_init(ParticleFilter *pf, int n, int num_particles,
             const double *x0, const double *P0);

/** Particle filter prediction step (motion model). */
void pf_predict(ParticleFilter *pf, StateTransitionFunc f,
                const double *u, int n, int m,
                const double *Q, double dt);

/** Particle filter update step (measurement likelihood). */
void pf_update(ParticleFilter *pf,
               double (*likelihood)(const double*, const double*, int, int),
               const MeasurementVector *meas, int n);

/** Systematic resampling (lower variance than multinomial). */
void pf_systematic_resample(ParticleFilter *pf);

/** Compute weighted mean estimate from particles. */
void pf_weighted_mean(const ParticleFilter *pf, double *x_mean);

/** Compute weighted covariance from particles. */
void pf_weighted_covariance(const ParticleFilter *pf, const double *x_mean, double *P);

/** Effective sample size for degeneracy detection. */
double pf_effective_sample_size(const ParticleFilter *pf);

/* ==========================================================================
 * L6: Sensor models
 * ========================================================================== */

/** IMU motion model: integrate accelerometer and gyroscope readings. */
void imu_motion_model(const double *state, const IMUMeasurement *imu,
                      int n, double *state_next);

/** GPS measurement model: extracts position from state. */
void gps_measurement_model(const double *state, int n, double *z_hat, int m);

/** GPS measurement Jacobian. */
void gps_jacobian(const double *state, int n, int m, double *H);

/** IMU motion Jacobian for EKF linearization. */
void imu_motion_jacobian(const double *state, const IMUMeasurement *imu,
                         int n, double *F);

/** Odometer/wheel encoder measurement model. */
void wheel_odom_model(const VehicleParams *vp, const VehicleState *state,
                      double *left_dist, double *right_dist);

/** Lidar point cloud to occupancy grid update (probability). */
void lidar_beam_model(double range, double bearing,
                      const OccupancyGrid *grid, double *log_odds);

/** Radar measurement model (range, range-rate, bearing). */
void radar_measurement_model(const double *state, int n, double *z_hat, int m);

/* ==========================================================================
 * Utility functions
 * ========================================================================== */

/** Initialize 15-state navigation filter for autonomous vehicle. */
void nav_state_15_init(NavState15 *ns);

/** Dead reckoning from IMU data only (no GPS correction). */
void dead_reckoning(const IMUMeasurement *imu, NavState15 *ns);

/** GNSS/INS loosely-coupled integration. */
int gnss_ins_loose_couple(const GPSMeasurement *gps, const IMUMeasurement *imu,
                          NavState15 *ns);

/** Estimate vehicle sideslip from kinematic relation. */
double estimate_sideslip_from_kinematics(double vx, double vy, double omega,
                                         double lr);

/** Estimate road bank angle from lateral acceleration. */
double estimate_road_bank(double ay_measured, double vx, double omega);

#endif /* STATE_ESTIMATION_H */