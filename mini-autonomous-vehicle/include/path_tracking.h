/**
 * @file path_tracking.h
 * @brief Path tracking controllers for autonomous vehicles
 *
 * L1 -- Definitions: Cross-track error, heading error, look-ahead distance,
 *       preview point, tracking error dynamics
 * L2 -- Core Concepts: Feedback linearization for nonholonomic systems,
 *       cascaded control structure, natural frequency / damping trade-off
 * L3 -- Mathematical Structures: Error dynamics in Frenet-Serret frame,
 *       Lyapunov-based controller synthesis, LQR Riccati equation
 * L4 -- Fundamental Laws: Lyapunov stability theorem for tracking,
 *       Brockett necessary condition (smooth pure-state feedback impossible
 *       for nonholonomic systems)
 * L5 -- Computational Methods: Pure Pursuit, Stanley controller,
 *       LQR path tracking, MPC receding horizon, feedforward + feedback
 * L6 -- Canonical Systems: DARPA Grand Challenge tracking (Stanford Stanley),
 *       highway lane keeping, precise parking trajectory following
 *
 * Course alignment:
 *   MIT 6.302 -- feedback design for vehicle control
 *   Stanford ENGR105 -- Stanley controller (DARPA Grand Challenge winner)
 *   Berkeley ME232 -- trajectory tracking
 *   Caltech CDS 212 -- robust path tracking
 *   ETH 151-0555 -- linear quadratic tracking
 *   Cambridge 3F2 -- classical + modern tracking
 *   Georgia Tech AE 6530 -- optimal trajectory tracking
 *   Purdue ME 675 -- MIMO tracking control
 *   Tsinghua -- intelligent vehicle lateral control
 *
 * Textbook: Rajamani, "Vehicle Dynamics and Control" (2012)
 *           Paden et al., "A Survey of Motion Planning and Control" (2016)
 */

#ifndef PATH_TRACKING_H
#define PATH_TRACKING_H

#include "vehicle_model.h"
#include "path_planning.h"
#include <stddef.h>

#define PT_EPS 1e-8
#define PT_MAX_HORIZON 128

/* ==========================================================================
 * L1: Tracking error definitions
 * ========================================================================== */

/**
 * Path tracking error state defined in the vehicle body frame.
 */
typedef struct {
    double cross_track_error;    /**< lateral error (m), positive = path to left */
    double heading_error;        /**< yaw error (rad), path_heading - vehicle_heading */
    double along_track_error;    /**< longitudinal error (m) along path direction */
    double curvature_at_ref;     /**< path curvature at reference point (1/m) */
    double velocity_error;       /**< speed tracking error (m/s) */
} TrackingError;

/**
 * Controller configuration parameters.
 */
typedef struct {
    double lookahead_distance;   /**< pure pursuit lookahead (m) */
    double min_lookahead;        /**< minimum lookahead (m) */
    double max_lookahead;        /**< maximum lookahead (m) */
    double k_cross_track;        /**< cross-track error gain */
    double k_heading;            /**< heading error gain */
    double k_speed;              /**< speed control proportional gain */
    double k_yaw_rate;           /**< yaw rate damping gain */
    double k_curvature_ff;       /**< curvature feedforward gain */
    double dt;                   /**< controller time step (s) */
    double max_steer;            /**< steering angle limit (rad) */
    double max_steer_rate;       /**< steering rate limit (rad/s) */
} TrackingControllerParams;

/**
 * MPC-specific configuration.
 */
typedef struct {
    int    horizon;              /**< prediction horizon steps */
    double dt;                   /**< discretization time step (s) */
    double Q_cross_track;        /**< state cost: cross-track error */
    double Q_heading;            /**< state cost: heading error */
    double Q_velocity;           /**< state cost: velocity error */
    double R_steer;              /**< input cost: steering angle */
    double R_steer_rate;         /**< input cost: steering rate */
    double R_accel;              /**< input cost: acceleration */
    double max_steer;            /**< steering constraint (rad) */
    double max_accel;            /**< acceleration constraint (m/s^2) */
} MPCParams;

/* ==========================================================================
 * L2: Reference point computation
 * ========================================================================== */

/**
 * Find the closest waypoint index to the vehicle position.
 */
int pt_find_closest_waypoint(const Path2D *path, double x, double y);

/**
 * Find the lookahead waypoint at the given distance ahead.
 */
int pt_find_lookahead_waypoint(const Path2D *path, double x, double y,
                                double lookahead_dist);

/**
 * Compute tracking error relative to a path.
 * Returns: cross-track error, heading error, etc.
 */
void pt_compute_tracking_error(const Path2D *path, const VehicleState *state,
                                TrackingError *error);

/**
 * Project vehicle position onto path (find nearest arc-length coordinate).
 */
double pt_project_onto_path(const Path2D *path, double x, double y,
                            double *closest_x, double *closest_y,
                            double *closest_theta, double *closest_kappa);

/**
 * Speed-dependent lookahead distance: L = L_min + gain * v.
 */
double pt_speed_based_lookahead(double min_la, double gain, double speed);

/**
 * Adaptive lookahead adjustment based on curvature preview.
 */
double pt_adaptive_lookahead(double base_la, double curvature_ahead,
                              double max_curvature);

/* ==========================================================================
 * L3: Path tracking controllers (feedforward + feedback)
 * ========================================================================== */

/**
 * Pure Pursuit controller.
 *
 * Approaches: models the vehicle as pursuing a point on the path at a
 * fixed lookahead distance. Proportional to cross-track error.
 *
 * Formula: delta = arctan(2 * L * sin(alpha) / L_d)
 * where alpha = heading error, L = wheelbase, L_d = lookahead distance.
 *
 * Ref: Coulter (1992), "Implementation of the Pure Pursuit Path Tracking Algorithm"
 */
double pure_pursuit_steer(const VehicleParams *vp, const VehicleState *state,
                          const Path2D *path, double lookahead_dist);

/**
 * Stanley controller (Stanford DARPA Grand Challenge winner).
 *
 * Formula: delta = heading_error + arctan(k * cross_track_error / v)
 *
 * Ref: Hoffmann et al. (2007), "Autonomous Automobile Trajectory Tracking
 *      for Off-Road Driving: Controller Design, Experimental Validation and Racing"
 */
double stanley_steer(const VehicleParams *vp, const VehicleState *state,
                     const Path2D *path, double k_cross_track);

/**
 * Generic lateral controller combining feedforward and feedback.
 * delta = delta_ff(curvature) + delta_fb(cross_track, heading)
 */
double lateral_controller(const TrackingError *error,
                          const TrackingControllerParams *params,
                          double speed);

/**
 * Longitudinal (speed) controller using PI control.
 * Returns throttle/brake command.
 */
double speed_controller_pi(double target_speed, double current_speed,
                           double kp, double ki, double dt,
                           double *integral_error, double *prev_throttle);

/**
 * Combined lateral + longitudinal vehicle controller.
 */
VehicleControl pt_combined_controller(const VehicleParams *vp,
                                       const VehicleState *state,
                                       const Path2D *path,
                                       const TrackingControllerParams *params,
                                       double target_speed,
                                       double *integral_speed_err,
                                       double *prev_steer);

/* ==========================================================================
 * L4: LQR path tracking
 * ========================================================================== */

/**
 * LQR lateral tracking controller.
 *
 * Solves the Discrete Algebraic Riccati Equation (DARE):
 *   P = Q + A'PA - A'PB(R + B'PB)^{-1}B'PA
 *
 * State: [cross_track_error, cross_track_error_rate, heading_error, heading_error_rate]
 * Control: steering angle
 *
 * Ref: Levinson et al. (2011), "Towards Fully Autonomous Driving: Systems and Algorithms"
 */
int pt_lqr_gain(const VehicleParams *vp, double vx, double dt,
                double q_cte, double q_cte_rate,
                double q_epsi, double q_epsi_rate,
                double r_steer,
                double K[4]);

/**
 * Apply LQR gain to compute steering command.
 */
double pt_lqr_steer(const TrackingError *error, const double K[4]);

/**
 * LQR with integral action on cross-track error.
 * Augmented state: [cte, cte_dot, epsi, epsi_dot, integral_cte]
 * Returns K[5].
 */
int pt_lqri_gain(const VehicleParams *vp, double vx, double dt,
                 double q_cte, double q_int_cte,
                 double q_epsi, double r_steer,
                 double K[5]);

/* ==========================================================================
 * L5: MPC path tracking
 * ========================================================================== */

/**
 * Linear MPC path tracking controller.
 *
 * Solves a quadratic program over the prediction horizon:
 *   min sum(x'Qx + u'Ru)  subject to x_{k+1} = Ax_k + Bu_k, constraints
 *
 * Uses interior-point method for constrained optimization.
 *
 * Ref: Falcone et al. (2007), "Predictive Active Steering Control for
 *      Autonomous Vehicle Systems"
 *
 * Returns optimal steer_angle.
 */
int pt_mpc_control(const VehicleParams *vp, const VehicleState *state,
                   const Path2D *path, const MPCParams *mpc_params,
                   VehicleControl *control_out);

/**
 * Nonlinear MPC using kinematic bicycle model.
 * SQP-based solution for nonlinear constraints.
 */
int pt_nmpc_control(const VehicleParams *vp, const VehicleState *state,
                    const Path2D *path, const MPCParams *mpc_params,
                    VehicleControl *control_out,
                    int max_sqp_iter, double sqp_tol);

/**
 * Adaptive cruise control (ACC) using linear MPC.
 * Maintains safe following distance to lead vehicle.
 */
int pt_acc_mpc(const VehicleParams *vp, const VehicleState *ego,
               double lead_speed, double lead_distance,
               double desired_time_gap, double desired_speed,
               VehicleControl *control_out);

/* ==========================================================================
 * L5: Backstepping controller
 * ========================================================================== */

/**
 * Backstepping path tracking for kinematic model.
 *
 * Theorem (Krstic, Kanellakopoulos, Kokotovic 1995):
 * Backstepping achieves global asymptotic stability for strict-feedback
 * systems. Applied here to the nonholonomic kinematic model.
 *
 * Step 1: heading virtual control to zero cross-track error
 * Step 2: steer control to track virtual heading
 */
void pt_backstepping_control(const VehicleParams *vp, const VehicleState *state,
                             const Path2D *path,
                             double k1, double k2, double k_delta,
                             double *steer_cmd, double *speed_cmd);

/* ==========================================================================
 * L6: Canonical tracking problems
 * ========================================================================== */

/**
 * Lane keeping assist (LKA) controller.
 * Keeps vehicle centered in lane with gentle corrections.
 */
double lka_steering(const VehicleState *state, double lane_center_y,
                    double lane_width, double lookahead);

/**
 * Emergency lane departure warning metric.
 */
double lane_departure_time(const VehicleState *state, double lane_boundary_y,
                           double half_width);

/**
 * Parking trajectory tracking with low-speed precision.
 */
int parking_tracker(const VehicleParams *vp, const VehicleState *state,
                    const Path2D *parking_path, const TrackingControllerParams *params,
                    VehicleControl *control_out);

/* ==========================================================================
 * Controller utilities
 * ========================================================================== */

void tracking_params_default(TrackingControllerParams *p);
void mpc_params_default(MPCParams *p, double dt);
double saturate(double val, double min_val, double max_val);
double rate_limit(double cmd, double prev_cmd, double max_rate, double dt);
double feedforward_steer_from_curvature(const VehicleParams *vp, double curvature);
double cross_track_error_signed(double veh_x, double veh_y, double veh_theta,
                                double path_x, double path_y, double path_theta);
void tracking_error_print(const TrackingError *e);

#endif /* PATH_TRACKING_H */