#ifndef ROBOT_TRAJECTORY_H
#define ROBOT_TRAJECTORY_H
#include "robot_types.h"
/*
 * Robot Trajectory Planning
 * L1: waypoints, segments, velocity profiles
 * L5: cubic/quintic splines, trapezoidal (LSPB), minimum-jerk, cycloidal
 * L6: point-to-point, via-point, time-optimal (bang-bang)
 * Ref: Craig Ch.7, Siciliano Ch.4, Biagiotti & Melchiorri (2008)
 * Courses: Stanford ENGR105, MIT 6.302, ETH 151-0591
 */

/* Cubic: q(t)=a0+a1*t+a2*t^2+a3*t^3, 4 BCs */
int trajectory_cubic(double q0, double qf, double v0, double vf,
                     double tf, double a[4]);

/* Quintic: q(t)=a0+...+a5*t^5, 6 BCs (pos,vel,acc at start/end) */
int trajectory_quintic(double q0, double qf, double v0, double vf,
                       double a0_init, double af, double tf, double a[6]);

/* Evaluate polynomial / derivatives at t */
double poly_evaluate(const double a[6], double t);
double poly_evaluate_dot(const double a[6], double t);
double poly_evaluate_ddot(const double a[6], double t);

/*
 * LSPB: trapezoidal velocity (accel-cruise-decel)
 * Returns q, q_dot, q_ddot at time t
 */
int trajectory_lspb(double q0, double qf, double v_max, double a_max,
                    double tf, double t,
                    double *q_out, double *q_dot_out, double *q_ddot_out);

/* Minimum time for LSPB under v_max, a_max constraints */
double trajectory_lspb_min_time(double q0, double qf,
                                double v_max, double a_max);

/* Multi-point C2 quintic spline through N waypoints */
int trajectory_multi_point(const TrajectoryWaypoint *waypoints, int n_points,
                           PolynomialTrajectory *traj);

/* Evaluate multi-segment trajectory at time t */
int trajectory_evaluate(const PolynomialTrajectory *traj, double t,
                        double q_out[12], double q_dot_out[12],
                        double q_ddot_out[12]);

/* Free trajectory memory */
void trajectory_free(PolynomialTrajectory *traj);

/*
 * Minimum-Jerk: minimize integral of jerk^2.
 * Solution: quintic polynomial (Flash & Hogan 1985).
 * L8: biologically inspired smooth motion.
 */
int trajectory_minimum_jerk(double q0, double qf, double tf, double a[6]);

/*
 * Cycloidal: C-infinity smooth, zero velocity/accel at endpoints.
 * q(t) = q0 + (qf-q0)*(t/tf - sin(2*pi*t/tf)/(2*pi))
 */
int trajectory_cycloidal(double q0, double qf, double tf,
                         double t, double *q, double *q_dot, double *q_ddot);

/*
 * Time-optimal (bang-bang): +a_max then -a_max.
 * Pontryagin minimum principle for double integrator.
 */
int trajectory_time_optimal(double q0, double qf, double v_max, double a_max,
                            double t, double *q, double *q_dot, double *q_ddot);

/* Clip trajectory to joint limits. Returns 1 if clipped. */
int trajectory_clip_limits(double q[12], double q_dot[12], int n,
                           const JointLimits *limits);

#endif
