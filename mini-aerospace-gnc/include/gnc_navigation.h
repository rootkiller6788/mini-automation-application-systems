/**
 * @file gnc_navigation.h
 * @brief Aerospace Navigation: Sensor Models, Attitude Determination,
 *        and State Estimation (EKF/UKF)
 *
 * Implements navigation algorithms for aerospace vehicles:
 * attitude determination (TRIAD, QUEST, Davenport q-method),
 * inertial navigation mechanization, GPS measurement models,
 * Extended and Unscented Kalman Filters for multi-sensor fusion.
 *
 * Knowledge Coverage:
 *   L1 - nav_state_t, ekf_params_t, sensor_model_t type definitions
 *   L2 - Navigation as Bayesian state estimation; sensor fusion
 *        principle; complementary filtering concept
 *   L3 - Probability theory: Gaussian distributions, covariance
 *        propagation, Bayes rule for recursive estimation
 *   L4 - Kalman filter optimality (minimum variance unbiased for
 *        linear Gaussian systems); Wahba's problem solution
 *   L5 - EKF predict/update cycle, UKF sigma-point propagation,
 *        TRIAD/QUEST attitude determination, INS mechanization,
 *        GPS pseudorange/residual models
 *   L7 - GPS/INS integration (loose and tight coupling),
 *        star tracker+gyro attitude estimation,
 *        multi-sensor fusion for spacecraft navigation
 *
 * Ref: Groves (2013); Crassidis & Junkins (2012); Simon (2006)
 * School: Stanford AA272, MIT 16.31, Caltech CDS 110, ETH 151-0591
 */

#ifndef GNC_NAVIGATION_H
#define GNC_NAVIGATION_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — Navigation State Vector
 *
 * Typical navigation state for aerospace vehicles:
 *   x = [position(3), velocity(3), attitude_quat(4), gyro_bias(3),
 *        accel_bias(3), clock_bias(1), clock_drift(1)]
 * Total dimension: 18 for full INS/GPS integration.
 *
 * Covariance: 18x18 symmetric positive-definite matrix, stored
 * upper-triangular in packed format.
 * ========================================================================= */

#define NAV_STATE_DIM       18
#define NAV_POS_IDX         0
#define NAV_VEL_IDX         3
#define NAV_ATT_IDX         6
#define NAV_GYRO_BIAS_IDX   10
#define NAV_ACCEL_BIAS_IDX  13
#define NAV_CLK_BIAS_IDX    16
#define NAV_CLK_DRIFT_IDX   17

typedef struct {
    double state[NAV_STATE_DIM];          /* navigation state vector   */
    double covariance[NAV_STATE_DIM * NAV_STATE_DIM]; /* full covariance */
    double epoch;                          /* state epoch (JD)          */
    int    valid;                          /* 1 = converged, 0 = init   */
} nav_state_t;

/* =========================================================================
 * L1 — EKF Parameters
 * ========================================================================= */

typedef struct {
    double process_noise_accel;     /* accelerometer random walk PSD */
    double process_noise_gyro;      /* gyro random walk PSD          */
    double process_noise_clock_bias; /* clock bias process noise     */
    double process_noise_clock_drift; /* clock drift process noise   */
    double initial_pos_uncertainty; /* initial position sigma (m)    */
    double initial_vel_uncertainty; /* initial velocity sigma (m/s)  */
    double initial_att_uncertainty; /* initial attitude sigma (rad)  */
} ekf_params_t;

/* =========================================================================
 * L1 — Measurement Models
 * ========================================================================= */

typedef enum {
    MEAS_GPS_PSEUDORANGE      = 0,
    MEAS_GPS_CARRIER_PHASE    = 1,
    MEAS_GPS_DOPPLER          = 2,
    MEAS_STAR_TRACKER_QUAT    = 3,
    MEAS_GYRO_ANGULAR_RATE    = 4,
    MEAS_ACCEL_SPECIFIC_FORCE = 5,
    MEAS_MAGNETOMETER_VEC     = 6,
    MEAS_SUN_SENSOR_VEC       = 7,
    MEAS_LIDAR_RANGE          = 8,
    MEAS_RADAR_RANGE_RATE     = 9
} measurement_type_t;

typedef struct {
    measurement_type_t type;
    double values[8];
    size_t dim;                    /* measurement dimension */
    double noise_cov[64];         /* measurement noise covariance (packed) */
    double epoch;                  /* measurement epoch (JD) */
} measurement_t;

/* =========================================================================
 * L5 — TRIAD Attitude Determination (Black, 1964)
 *
 * Given two non-collinear reference vectors (e.g., sun + magnetic field)
 * and their body-frame measurements, compute the attitude DCM.
 *
 * Algorithm:
 *   v1_b = measured vector 1 in body frame
 *   v2_b = measured vector 2 in body frame
 *   v1_r = reference vector 1 in ECI
 *   v2_r = reference vector 2 in ECI
 *
 *   Triad in body: t1b=v1_b, t2b=v1_b x v2_b/|...|, t3b=t1b x t2b
 *   Triad in ref:  t1r=v1_r, t2r=v1_r x v2_r/|...|, t3r=t1r x t2r
 *   DCM_body_ref = [t1b t2b t3b] * [t1r t2r t3r]^T
 *
 * Note: v1 measurement is fully trusted; v2 only provides the
 * component orthogonal to v1. QUEST removes this asymmetry.
 *
 * Ref: Black, AIAA J. 2(7):1354-1356 (1964); Wertz (1978) Ch.12
 * ========================================================================= */

dcm_t triad_attitude(vec3_t v1_body, vec3_t v2_body,
                     vec3_t v1_ref, vec3_t v2_ref);

/* =========================================================================
 * L5 — QUEST Algorithm (Shuster & Oh, 1981)
 *
 * Optimal solution to Wahba's problem (1965):
 *   min_{R in SO(3)} sum_i a_i * |w_i_body - R * w_i_ref|^2
 *
 * where a_i are measurement weights, w_i are unit vector measurements.
 *
 * The optimal quaternion is the eigenvector corresponding to the
 * maximum eigenvalue of the Davenport K-matrix:
 *   K = [ sigma    z^T  ]
 *       [   z    S - sigma*I ]
 * where B = sum_i a_i * w_i_body * w_i_ref^T
 *       S = B + B^T
 *       z = [B23-B32, B31-B13, B12-B21]^T
 *       sigma = trace(B)
 *
 * Solved using Newton-Raphson on the characteristic equation
 * (Shuster's method, 1978) which is computationally efficient.
 *
 * Ref: Shuster & Oh, JGCD 4(1):70-77 (1981)
 *      Markley & Crassidis (2014) Ch.5
 * ========================================================================= */

typedef struct {
    double weight;
    vec3_t body_vec;
    vec3_t ref_vec;
} quest_measurement_t;

quaternion_t quest_attitude(const quest_measurement_t *measurements,
                             size_t num_measurements);

/* =========================================================================
 * L5 — INS Mechanization (Strapdown Inertial Navigation)
 *
 * Given gyro (angular rate) and accelerometer (specific force)
 * measurements, propagate the navigation state:
 *
 * Attitude update: q_{k+1} = q_k * delta_q(w*dt)
 * Velocity update: v_{k+1} = v_k + (R(q_k)*a_body + g(r_k))*dt
 * Position update: r_{k+1} = r_k + v_k*dt + 0.5*(R*a+g)*dt^2
 *
 * where R(q) is the DCM from body to navigation frame,
 * a_body is the specific force (accelerometer measurement),
 * g(r) is the gravitational acceleration at position r.
 *
 * Ref: Groves (2013) Ch.5; Titterton & Weston (2004) Ch.11
 * ========================================================================= */

/** Propagate INS state forward by dt seconds using IMU measurements.
 *  Uses quaternion attitude update, sculling, and coning compensation. */
void ins_mechanize(nav_state_t *nav,
                   vec3_t gyro_meas, vec3_t accel_meas,
                   double dt, double mu);

/** Compute gravity vector at ECI position (J2 model). */
vec3_t gravity_eci(vec3_t r_eci, double mu, double J2, double R_eq);

/* =========================================================================
 * L5 — Extended Kalman Filter (EKF)
 *
 * State: x, Covariance: P
 * Process model: x_{k+1} = f(x_k, u_k) + w_k,  w ~ N(0, Q)
 * Measurement model: z_k = h(x_k) + v_k,  v ~ N(0, R)
 *
 * Predict:
 *   x_{k+1|k} = f(x_{k|k}, u_k)
 *   F_k = df/dx evaluated at x_{k|k}
 *   P_{k+1|k} = F_k * P_{k|k} * F_k^T + Q_k
 *
 * Update:
 *   H_k = dh/dx evaluated at x_{k+1|k}
 *   K = P_{k+1|k} * H_k^T * (H_k * P_{k+1|k} * H_k^T + R)^{-1}
 *   x_{k+1|k+1} = x_{k+1|k} + K * (z_k - h(x_{k+1|k}))
 *   P_{k+1|k+1} = (I - K * H_k) * P_{k+1|k}
 *                = (I - K*H)*P*(I - K*H)^T + K*R*K^T  (Joseph form, stable)
 *
 * Ref: Simon, "Optimal State Estimation" (2006) Ch.13
 *      Gelb, "Applied Optimal Estimation" (1974)
 * ========================================================================= */

/** EKF predict step for INS propagation. */
void ekf_predict_ins(nav_state_t *nav, vec3_t gyro, vec3_t accel,
                      double dt, double mu, const ekf_params_t *params);

/** EKF update step with GPS pseudorange measurement.
 *  h(x) = |r_sat - r_user| + c*clock_bias.
 *  Jacobian H = [LOS_vector^T, 0_{1x3}, 0_{1x4}, 0_{1x6}, 1, 0] */
void ekf_update_gps_pseudorange(nav_state_t *nav,
                                 vec3_t r_sat_eci, double pr_meas,
                                 double noise_std);

/** EKF update with attitude measurement (star tracker quaternion).
 *  Innovation = 2 * vec_part(q_meas * conj(q_pred)) */
void ekf_update_attitude_quat(nav_state_t *nav, quaternion_t q_meas,
                               double noise_std_rad);

/** Joseph-form covariance update for numerical stability. */
void ekf_joseph_update(nav_state_t *nav, const double *H,
                        const double *R, const double *innovation,
                        int meas_dim);

/* =========================================================================
 * L5 — GPS Measurement Models
 * ========================================================================= */

/** Predict pseudorange: rho = |r_sat - r_user| + c*dt + tropo + iono */
double gps_pseudorange_model(vec3_t r_user_ecef, vec3_t r_sat_ecef,
                              double clock_bias);

/** GPS satellite position from broadcast ephemeris (simplified model).
 *  Input: GPS week, seconds of week. Output: ECEF position.
 *  Ref: IS-GPS-200 (2021) Table 20-IV */
vec3_t gps_satellite_position(const gps_time_t *gpst, int prn);

/* =========================================================================
 * L5 — Sensor Models (to generate simulated measurements) */

vec3_t gyro_model(vec3_t true_omega, vec3_t bias,
                  double scale_factor_error, double noise_std);
vec3_t accel_model(vec3_t true_accel, vec3_t bias,
                   double scale_factor_error, double noise_std);
quaternion_t star_tracker_model(quaternion_t true_quat, double noise_std_rad);

/* =========================================================================
 * L7 — GPS/INS Tight Coupling
 *
 * Tightly-coupled GPS/INS integration: uses raw pseudorange/
 * pseudorange-rate measurements directly (vs loosely-coupled
 * which uses GPS position/velocity solution).
 *
 * Advantages: works with <4 satellites, better jamming resistance,
 * direct IMU aiding of GPS tracking loops.
 *
 * Ref: Groves (2013) Ch.14; Kaplan & Hegarty (2006) Ch.8
 * ========================================================================= */

/** Perform tight EKF update with all visible GPS measurements. */
void gps_ins_tight_update(nav_state_t *nav,
                           const vec3_t *sat_positions,
                           const double *pseudoranges,
                           const double *pseudorange_rates,
                           size_t num_sats,
                           const double *measurement_noise);

/* =========================================================================
 * L5 — Navigation Performance Metrics
 * ========================================================================= */

double nav_position_error(const nav_state_t *nav, vec3_t true_position);
double nav_velocity_error(const nav_state_t *nav, vec3_t true_velocity);
double nav_attitude_error(const nav_state_t *nav, quaternion_t true_quat);
void   nav_covariance_diagonal(const nav_state_t *nav, double *diag_out,
                                int state_dim);

#ifdef __cplusplus
}
#endif

#endif /* GNC_NAVIGATION_H */
