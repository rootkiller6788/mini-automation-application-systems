/*
 * servo_trajectory.h — Motion Trajectory Planning and Interpolation
 *
 * Knowledge Coverage:
 *   L1 (Definitions): Trapezoidal, S-curve, PVT profiles
 *   L2 (Core Concepts): Jerk-limited planning, time-optimal trajectories
 *   L5 (Computational Methods): Polynomial interpolation, spline fitting
 *   L6 (Canonical Systems): Pick-and-place, CNC contouring, robot joint moves
 *
 * Reference: Biagiotti & Melchiorri, "Trajectory Planning for Automatic Machines"
 *            Craig, "Introduction to Robotics" 3rd Ed, Ch.7
 */

#ifndef SERVO_TRAJECTORY_H
#define SERVO_TRAJECTORY_H

#include "servo_types.h"

/*===========================================================================
 * L1/L5: Trapezoidal Velocity Profile
 *===========================================================================*/

/** Plan trapezoidal velocity profile
 *
 *  Given start/target positions and kinematic limits, compute:
 *    - t_acc:  acceleration duration
 *    - t_const: constant velocity duration
 *    - t_dec:  deceleration duration
 *    - t_total: total motion time
 *
 *  Returns 0 on success, -1 if target unreachable (pos never converges)
 *
 *  Reference: Biagiotti & Melchiorri, Ch.2.1
 */
int trap_profile_plan(motion_profile_t *prof);

/** Evaluate trapezoidal profile at time t ∈ [0, t_total]
 *
 *  Returns: pos(t), vel(t), acc(t)
 *
 *  After t_total, pos stays at pos_target with zero velocity.
 */
void trap_profile_eval(const motion_profile_t *prof, double t,
                       double *pos, double *vel, double *acc);

/** Generate full trajectory as arrays of position/velocity/acceleration/time */
int trap_profile_generate(const motion_profile_t *prof, double dt,
                          double *t_arr, double *pos_arr,
                          double *vel_arr, double *acc_arr,
                          int max_points);

/*===========================================================================
 * L2: S-Curve (Jerk-Limited) Profile
 *===========================================================================*/

/** Plan S-curve (7-segment jerk-limited) profile
 *
 *  Segments: 1=jerk+  2=acc const  3=jerk-  4=vel const
 *            5=jerk-  6=dec const  7=jerk+
 *
 *  j_max limits the rate of change of acceleration.
 *
 *  Reference: Biagiotti & Melchiorri, Ch.3.2
 */
int scurve_profile_plan(motion_profile_t *prof);

/** Evaluate S-curve profile at time t */
void scurve_profile_eval(const motion_profile_t *prof, double t,
                         double *pos, double *vel, double *acc, double *jerk);

/** Generate full S-curve trajectory as arrays */
int scurve_profile_generate(const motion_profile_t *prof, double dt,
                            double *t_arr, double *pos_arr,
                            double *vel_arr, double *acc_arr,
                            double *jerk_arr, int max_points);

/*===========================================================================
 * L5: Polynomial Interpolation — Point-to-Point
 *===========================================================================*/

/** Generate 5th-order polynomial trajectory
 *
 *  q(t) = a0 + a1*t + a2*t² + a3*t³ + a4*t⁴ + a5*t⁵
 *
 *  Boundary conditions: q(0)=q0, q'(0)=v0, q''(0)=a0
 *                       q(T)=qf, q'(T)=vf, q''(T)=af
 *
 *  Reference: Craig, "Introduction to Robotics" 3rd Ed, Ch.7.4
 */
typedef struct {
    double a[6];          /* Polynomial coefficients [a0..a5]     */
    double T;             /* Total duration [s]                   */
    double q0, qf;        /* Start/end position                   */
    double v0, vf;        /* Start/end velocity                   */
    double a0_init, af;   /* Start/end acceleration               */
} poly5_trajectory_t;

/** Compute quintic polynomial coefficients */
int poly5_plan(poly5_trajectory_t *traj,
               double q0, double v0, double a0,
               double qf, double vf, double af, double T);

/** Evaluate quintic polynomial at time t */
void poly5_eval(const poly5_trajectory_t *traj, double t,
                double *pos, double *vel, double *acc);

/** 3rd-order polynomial (cubic) with velocity boundary conditions */
int poly3_plan(double *a, double q0, double v0, double qf, double vf, double T);

/*===========================================================================
 * L5: PVT (Position-Velocity-Time) Interpolation
 *===========================================================================*/

/** Cubic Hermite spline segment (PVT)
 *
 *  Given boundary conditions (p0, v0) at t0 and (p1, v1) at t1,
 *  compute the cubic polynomial coefficients.
 *
 *  H(t) = a0 + a1*(t-t0) + a2*(t-t0)² + a3*(t-t0)³
 *
 *  Reference: de Boor, "A Practical Guide to Splines", Ch.4
 */
typedef struct {
    double t0, t1;        /* Time interval                       */
    double p0, v0;        /* Position and velocity at start      */
    double p1, v1;        /* Position and velocity at end        */
    double a[4];          /* Cubic coefficients                  */
} pvt_segment_t;

/** Compute cubic Hermite segment */
void pvt_segment_init(pvt_segment_t *seg,
                      double t0, double p0, double v0,
                      double t1, double p1, double v1);

/** Evaluate PVT segment at time t */
void pvt_segment_eval(const pvt_segment_t *seg, double t,
                      double *pos, double *vel, double *acc);

/** Multi-segment PVT trajectory (piecewise cubic Hermite) */
typedef struct {
    pvt_segment_t *segments;
    int            n_segments;
    int            capacity;
    double         t_total;
} pvt_trajectory_t;

/** Initialize PVT trajectory (allocate capacity) */
int pvt_trajectory_init(pvt_trajectory_t *traj, int capacity);

/** Add a waypoint (position, velocity) at specified time */
int pvt_add_waypoint(pvt_trajectory_t *traj,
                     double t, double pos, double vel);

/** Evaluate multi-segment PVT trajectory at time t */
int pvt_trajectory_eval(const pvt_trajectory_t *traj, double t,
                        double *pos, double *vel, double *acc);

/** Free PVT trajectory memory */
void pvt_trajectory_free(pvt_trajectory_t *traj);

/*===========================================================================
 * L5: Trigonometric Trajectory — Smooth Start/Stop
 *===========================================================================*/

/** Cycloidal (sinusoidal acceleration) trajectory
 *
 *  a(t) = (2πΔq/T²) * sin(2πt/T)
 *  v(t) = (Δq/T) * (1 - cos(2πt/T))
 *  x(t) = (Δq/T) * (t - T/(2π) * sin(2πt/T))
 *
 *  Advantage: zero jerk at boundaries (infinite derivative continuous)
 *
 *  Reference: Biagiotti & Melchiorri, Ch.3.1.1
 */
void cycloidal_eval(double q0, double qf, double T, double t,
                    double *pos, double *vel, double *acc, double *jerk);

/*===========================================================================
 * L5: Multi-Axis Synchronization
 *===========================================================================*/

/** Time-synchronize multiple 1D trajectories (fly-by / point-to-point)
 *
 *  Given N axis positions and velocity limits, compute a common duration
 *  such that all axes finish simultaneously without exceeding limits.
 *
 *  The slowest axis (with the longest minimum duration) dictates T_common.
 *
 *  Reference: Craig, "Introduction to Robotics" 3rd Ed, Ch.7.4
 */
int multi_axis_sync_time(int n_axes,
                         const double *q_start, const double *q_end,
                         const double *v_max, const double *a_max,
                         double *T_common);

#endif /* SERVO_TRAJECTORY_H */
