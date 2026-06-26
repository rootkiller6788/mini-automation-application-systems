/**
 * @file trajectory_optimization.h
 * @brief Trajectory generation and speed profile optimization
 *
 * L1 -- Definitions: Trajectory vs path, speed profile, jerk, snap,
 *       acceleration envelope, velocity obstacle
 * L2 -- Core Concepts: Time-optimal control, comfort-optimal driving,
 *       minimum-snap trajectories, trapezoidal velocity profile
 * L3 -- Mathematical Structures: Polynomial splines of degree 5/7,
 *       B-spline basis, Bezier curves, time parameterization
 * L4 -- Fundamental Laws: Pontryagin Minimum Principle (bang-bang for
 *       time-optimal), calculus of variations (minimum-jerk)
 * L5 -- Computational Methods: Gradient descent on trajectory cost,
 *       convex optimization speed profiling, Frenet frame optimization,
 *       SQP for nonlinear trajectory optimization
 * L6 -- Canonical Systems: Lane change trajectory, emergency stop profile,
 *       comfortable intersection crossing, highway merging
 *
 * Textbook: LaValle, "Planning Algorithms" (2006)
 *           Werling et al., "Optimal Trajectory for Safe Lane Changes" (2010)
 */

#ifndef TRAJECTORY_OPTIMIZATION_H
#define TRAJECTORY_OPTIMIZATION_H

#include "vehicle_model.h"
#include "path_planning.h"
#include <stddef.h>

#define TO_MAX_WAYPOINTS 512
#define TO_EPS 1e-8

/* ==========================================================================
 * L1: Trajectory types
 * ========================================================================== */

/** A trajectory is a time-stamped path: each waypoint has a timestamp. */
typedef struct {
    double x;
    double y;
    double theta;
    double kappa;
    double v;
    double a;
    double t;
} TrajectoryPoint;

typedef struct {
    TrajectoryPoint points[TO_MAX_WAYPOINTS];
    int             num_points;
    double          total_time;
    double          max_speed;
    double          max_accel;
    double          max_jerk;
} Trajectory;

/** Speed profile: velocity as function of arc length. */
typedef struct {
    double *s;      /**< arc length positions */
    double *v;      /**< corresponding velocities */
    int     n;      /**< number of points */
} SpeedProfile;

/** Jerk profile for comfort metrics. */
typedef struct {
    double *t;
    double *jerk;
    int     n;
} JerkProfile;

/** Frenet frame trajectory representation. */
typedef struct {
    double *s;       /**< longitudinal position along reference */
    double *d;       /**< lateral offset from reference */
    double *s_dot;   /**< longitudinal velocity */
    double *d_dot;   /**< lateral velocity */
    double *s_ddot;  /**< longitudinal acceleration */
    double *d_ddot;  /**< lateral acceleration */
    double *t;       /**< time stamps */
    int     n;
} FrenetTrajectory;

/* ==========================================================================
 * L2: Core trajectory concepts
 * ========================================================================== */

/** Convert path + speed profile to trajectory. */
int path_to_trajectory(const Path2D *path, const SpeedProfile *sp, Trajectory *traj);

/** Compute longitudinal jerk from speed profile. */
void compute_jerk_profile(const SpeedProfile *sp, double dt, JerkProfile *jp);

/** Comfort metric: integral of squared jerk (ISO 2631). */
double comfort_metric_jerk_integral(const Trajectory *traj);

/** Comfort metric: peak jerk. */
double comfort_metric_peak_jerk(const Trajectory *traj);

/** Comfort metric: peak lateral acceleration. */
double comfort_metric_peak_lat_accel(const Trajectory *traj);

/** Comfort metric: combined weighted comfort score. */
double comfort_metric_combined(const Trajectory *traj,
                               double w_jerk, double w_lat_accel,
                               double w_lon_accel);

/** Trajectory duration (time efficiency metric). */
double trajectory_duration(const Trajectory *traj);

/** Trajectory length (path efficiency metric). */
double trajectory_path_length(const Trajectory *traj);

/** Energy consumption estimation for trajectory. */
double trajectory_energy_consumption(const Trajectory *traj,
                                     const VehicleParams *vp);

/** Check if trajectory satisfies kinematic constraints. */
int trajectory_is_kinematically_feasible(const Trajectory *traj,
                                         const VehicleParams *vp);

/** Check if trajectory satisfies dynamic constraints. */
int trajectory_is_dynamically_feasible(const Trajectory *traj,
                                       const VehicleParams *vp);

/** Multi-objective trajectory cost function. */
double trajectory_multi_objective_cost(const Trajectory *traj,
                                       const VehicleParams *vp,
                                       double w_time, double w_comfort,
                                       double w_energy, double w_safety);

/* ==========================================================================
 * L3: Spline-based trajectory generation
 * ========================================================================== */

/**
 * Quintic polynomial trajectory between two states.
 *
 * Boundary conditions: position, velocity, acceleration at t=0 and t=T.
 * x(t) = a0 + a1*t + a2*t^2 + a3*t^3 + a4*t^4 + a5*t^5
 *
 * This is the minimum-jerk trajectory for given boundary conditions.
 * Theorem (Flash & Hogan 1985): The minimum-jerk trajectory between two
 * points is a 5th-order polynomial.
 */
int quintic_trajectory_1d(double x0, double v0, double a0,
                          double x1, double v1, double a1,
                          double T, int n_samples,
                          double *t_out, double *x_out,
                          double *v_out, double *a_out);

/**
 * 2D quintic trajectory: x(t) and y(t) are independent quintics.
 */
int quintic_trajectory_2d(double x0, double y0, double vx0, double vy0,
                          double ax0, double ay0,
                          double x1, double y1, double vx1, double vy1,
                          double ax1, double ay1,
                          double T, int n_samples, Trajectory *traj);

/**
 * Septimic (7th-order) polynomial trajectory.
 * Adds snap (jerk derivative) boundary conditions.
 */
int septimic_trajectory_1d(double x0, double v0, double a0, double j0,
                           double x1, double v1, double a1, double j1,
                           double T, int n_samples,
                           double *t_out, double *x_out,
                           double *v_out, double *a_out, double *j_out);

/**
 * B-spline trajectory: piecewise polynomial with local support.
 * More flexible than single polynomial, finite support -> local changes.
 */
int bspline_trajectory(const double *control_points_x,
                       const double *control_points_y,
                       int n_control, int degree,
                       int n_samples, Trajectory *traj);

/**
 * Bezier curve trajectory.
 */
void bezier_trajectory(const double *ctrl_x, const double *ctrl_y,
                       int n_ctrl, int n_samples, Path2D *curve);

/* ==========================================================================
 * L4: Speed profile optimization
 * ========================================================================== */

/**
 * Trapezoidal speed profile.
 * Accelerate -> constant speed -> decelerate.
 * Time-optimal for given peak velocity and acceleration.
 */
int trapezoidal_speed_profile(double distance, double v_max,
                              double a_max, double v_start, double v_end,
                              int n_samples, SpeedProfile *sp);

/**
 * Double-S (smooth trapezoidal) speed profile.
 * Limits jerk by using sinusoidal jerk profile.
 */
int double_s_speed_profile(double distance, double v_max,
                           double a_max, double j_max,
                           double v_start, double v_end,
                           int n_samples, SpeedProfile *sp);

/**
 * Speed profile from curvature and lateral acceleration limit.
 * v_max(s) = sqrt(a_y_max / |kappa(s)|)
 */
int curvature_based_speed_profile(const Path2D *path,
                                  double max_lat_accel,
                                  SpeedProfile *sp);

/**
 * Forward-backward speed optimization with jerk constraints.
 * Forward pass enforces acceleration limits, backward pass
 * ensures deceleration to stop at goal.
 */
int forward_backward_speed_opt(const Path2D *path,
                               double v_max, double a_max, double d_max,
                               double j_max, SpeedProfile *sp);

/**
 * Convex optimization speed profiling:
 * minimize jerk squared subject to velocity and acceleration bounds.
 */
int convex_speed_optimization(const Path2D *path,
                              double v_max, double a_max,
                              double j_max, SpeedProfile *sp);

/* ==========================================================================
 * L5: Frenet frame trajectory optimization
 * ========================================================================== */

/**
 * Generate trajectory in Frenet frame relative to reference path.
 * Uses quintic polynomials for s(t) and d(t).
 * Ref: Werling et al., ICRA 2010.
 */
int frenet_trajectory_generation(const Path2D *reference_path,
                                 double s0, double s_dot0, double s_ddot0,
                                 double d0, double d_dot0, double d_ddot0,
                                 double T_end, double s_target,
                                 double d_target, int n_samples,
                                 FrenetTrajectory *frenet_out);

/**
 * Convert Frenet trajectory to Cartesian trajectory.
 */
int frenet_to_cartesian(const FrenetTrajectory *ft,
                        const Path2D *reference_path,
                        Trajectory *traj);

/**
 * Frenet optimal trajectory: sample terminal states, select best.
 * Tests multiple (s_end, d_end, T) combinations and picks lowest cost.
 */
int frenet_optimal_trajectory(const Path2D *reference_path,
                              double s0, double s_dot0, double s_ddot0,
                              double d0, double d_dot0, double d_ddot0,
                              const VehicleParams *vp,
                              double min_T, double max_T, double dT,
                              int n_s_samples, int n_d_samples,
                              Trajectory *best_traj);

/* ==========================================================================
 * L6: Canonical driving maneuvers
 * ========================================================================== */

/**
 * Lane change trajectory: smooth merge from current lane to target lane.
 */
void lane_change_trajectory(double start_s, double current_d,
                            double target_d, double v_current,
                            double lane_width, double duration,
                            Path2D *reference, Trajectory *traj);

/**
 * Emergency stop trajectory: minimum-distance stop.
 */
int emergency_stop_trajectory(const VehicleState *current,
                              const VehicleParams *vp,
                              double reaction_time,
                              Trajectory *traj);

/**
 * Intersection crossing trajectory with time gap constraints.
 */
int intersection_trajectory(const VehicleState *current,
                            double intersection_s, double intersection_end_s,
                            double time_window_start, double time_window_end,
                            const VehicleParams *vp,
                            Trajectory *traj);

/**
 * Car following trajectory: maintain gap to lead vehicle.
 */
int car_following_trajectory(const VehicleState *ego,
                             double lead_s, double lead_v,
                             double desired_gap_s,
                             const VehicleParams *vp,
                             Trajectory *traj);

/**
 * Velocity obstacle: check if constant-velocity trajectory collides.
 */
int velocity_obstacle_check(const VehicleState *ego,
                            double obs_x, double obs_y,
                            double obs_vx, double obs_vy,
                            double safety_radius,
                            double time_horizon,
                            double dt);

/* ==========================================================================
 * Utility functions
 * ========================================================================== */

void trajectory_init(Trajectory *traj);
void trajectory_add_point(Trajectory *traj, const TrajectoryPoint *pt);
void speed_profile_init(SpeedProfile *sp);
void speed_profile_free(SpeedProfile *sp);
double speed_profile_get_speed(const SpeedProfile *sp, double s);
double trajectory_interpolate(const Trajectory *traj, double t,
                              TrajectoryPoint *result);
void trajectory_resample(const Trajectory *traj, double dt, Trajectory *out);
void trajectory_print_summary(const Trajectory *traj);

#endif /* TRAJECTORY_OPTIMIZATION_H */