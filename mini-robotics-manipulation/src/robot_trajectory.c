/* robot_trajectory.c - Trajectory Planning and Interpolation
 * L1: waypoints, polynomial segments, velocity profiles
 * L5: cubic/quintic splines, trapezoidal velocity (LSPB), minimum-jerk
 * L6: point-to-point, via-point, time-optimal (bang-bang)
 * L8: minimum-jerk principle (Flash & Hogan 1985)
 * Ref: Craig Ch.7, Siciliano Ch.4, Biagiotti & Melchiorri (2008)
 * Courses: Stanford ENGR105, MIT 6.302, ETH 151-0591 */
#include "robot_types.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* ===== Cubic Polynomial (L5) =====
 * q(t) = a0 + a1*t + a2*t^2 + a3*t^3
 * Boundary conditions: q(0)=q0, q(tf)=qf, q_dot(0)=v0, q_dot(tf)=vf
 * 4 BCs uniquely determine 4 coefficients. */
int trajectory_cubic(double q0, double qf, double v0, double vf,
                     double tf, double a[4]) {
    if (tf < 1e-12) return -6;
    double tf2 = tf*tf, tf3 = tf2*tf;

    /* Solve linear system:
     * [1  0   0    0 ] [a0]   [q0]
     * [1  tf  tf^2 tf^3] [a1] = [qf]
     * [0  1   0    0 ] [a2]   [v0]
     * [0  1  2*tf 3*tf^2] [a3]   [vf] */
    a[0] = q0;
    a[1] = v0;
    a[2] = (3.0*(qf - q0)/tf2) - (2.0*v0 + vf)/tf;
    a[3] = (2.0*(q0 - qf)/tf3) + (v0 + vf)/tf2;
    return 0;
}

/* ===== Quintic Polynomial (L5) =====
 * q(t) = a0 + a1*t + a2*t^2 + a3*t^3 + a4*t^4 + a5*t^5
 * 6 BCs: q(0)=q0, q(tf)=qf, q_dot(0)=v0, q_dot(tf)=vf,
 *         q_ddot(0)=a0_init, q_ddot(tf)=af
 * This is the minimum-jerk solution for given BCs. */
int trajectory_quintic(double q0, double qf, double v0, double vf,
                       double a0_init, double af, double tf, double a[6]) {
    if (tf < 1e-12) return -6;
    double tf2 = tf*tf, tf3 = tf2*tf, tf4 = tf3*tf, tf5 = tf4*tf;

    /* Closed-form solution for quintic coefficients */
    a[0] = q0;
    a[1] = v0;
    a[2] = a0_init / 2.0;

    /* Solve for a3, a4, a5 using boundary conditions at tf */
    double dq = qf - q0 - v0*tf - 0.5*a0_init*tf2;
    double dv = vf - v0 - a0_init*tf;
    double da = af - a0_init;

    a[3] = (20.0*dq - 8.0*dv*tf + da*tf2) / (2.0*tf3);
    a[4] = (-30.0*dq + 14.0*dv*tf - 2.0*da*tf2) / (2.0*tf4);
    a[5] = (12.0*dq - 6.0*dv*tf + da*tf2) / (2.0*tf5);
    return 0;
}

/* ===== Polynomial Evaluation ===== */
double poly_evaluate(const double a[6], double t) {
    return a[0] + t*(a[1] + t*(a[2] + t*(a[3] + t*(a[4] + t*a[5]))));
}

double poly_evaluate_dot(const double a[6], double t) {
    return a[1] + t*(2.0*a[2] + t*(3.0*a[3] + t*(4.0*a[4] + t*5.0*a[5])));
}

double poly_evaluate_ddot(const double a[6], double t) {
    return 2.0*a[2] + t*(6.0*a[3] + t*(12.0*a[4] + t*20.0*a[5]));
}

/* ===== LSPB: Trapezoidal Velocity Profile (L5) =====
 * Three phases: acceleration (parabolic), cruise (linear), deceleration.
 * Given v_max (desired cruise) and a_max (accel limit):
 *   If tf < 2*v_max/a_max: triangular (no cruise)
 *   Else: trapezoidal with cruise at v_max
 *
 * Computes position, velocity, acceleration at time t in [0, tf]. */
int trajectory_lspb(double q0, double qf, double v_max, double a_max,
                    double tf, double t,
                    double *q_out, double *q_dot_out, double *q_ddot_out) {
    if (tf < 1e-12 || a_max < 1e-12) return -6;
    double dq = qf - q0;
    int sign = (dq >= 0) ? 1 : -1;
    v_max = fabs(v_max);

    /* Check if triangular profile is needed */
    double ta = v_max / a_max; /* time to reach v_max */
    double dq_min = v_max * ta; /* min distance for full trapezoid */

    if (fabs(dq) < dq_min) {
        /* Triangular profile: no cruise phase */
        ta = sqrt(fabs(dq) / a_max);
        /* double v_peak = a_max * ta; -- peak velocity for triangular profile */

        if (t < 0.0) t = 0.0;
        if (t > 2.0*ta) t = 2.0*ta;

        if (t <= ta) {
            /* Acceleration phase */
            *q_out = q0 + 0.5*a_max*sign*t*t;
            *q_dot_out = a_max*sign*t;
            *q_ddot_out = a_max*sign;
        } else {
            /* Deceleration phase */
            double t_dec = t - ta;
            double q_ta = q0 + 0.5*a_max*sign*ta*ta;
            double v_ta = a_max*sign*ta;
            *q_out = q_ta + v_ta*t_dec - 0.5*a_max*sign*t_dec*t_dec;
            *q_dot_out = v_ta - a_max*sign*t_dec;
            *q_ddot_out = -a_max*sign;
        }
        if (t >= 2.0*ta) {
            *q_out = qf;
            *q_dot_out = 0.0;
            *q_ddot_out = 0.0;
        }
    } else {
        /* Full trapezoidal: accelerate, cruise, decelerate */
        double tc = (fabs(dq) - v_max*ta) / v_max; /* cruise time */
        double tf_actual = 2.0*ta + tc;
        if (tf_actual > tf) {
            /* Rescale to fit tf */
            v_max = (fabs(dq) - sqrt(fabs(dq)*fabs(dq) - 4.0*ta*fabs(dq)/tf*2.0))
                    / (2.0*ta/tf);
            ta = v_max / a_max;
            tc = tf - 2.0*ta;
        }

        if (t <= ta) {
            *q_out = q0 + 0.5*a_max*sign*t*t;
            *q_dot_out = a_max*sign*t;
            *q_ddot_out = a_max*sign;
        } else if (t <= ta + tc) {
            double q_ta = q0 + 0.5*a_max*sign*ta*ta;
            *q_out = q_ta + v_max*sign*(t - ta);
            *q_dot_out = v_max*sign;
            *q_ddot_out = 0.0;
        } else if (t < tf_actual) {
            double q_tc = q0 + 0.5*a_max*sign*ta*ta + v_max*sign*tc;
            double t_dec = t - ta - tc;
            *q_out = q_tc + v_max*sign*t_dec - 0.5*a_max*sign*t_dec*t_dec;
            *q_dot_out = v_max*sign - a_max*sign*t_dec;
            *q_ddot_out = -a_max*sign;
        } else {
            *q_out = qf;
            *q_dot_out = 0.0;
            *q_ddot_out = 0.0;
        }
    }
    return 0;
}

/* Minimum time for LSPB */
double trajectory_lspb_min_time(double q0, double qf,
                                double v_max, double a_max) {
    double dq = fabs(qf - q0);
    double ta = v_max / a_max;
    double dq_min = v_max * ta;
    if (dq < dq_min)
        return 2.0 * sqrt(dq / a_max);
    else
        return dq / v_max + v_max / a_max;
}

/* ===== Multi-Point Trajectory via Quintic Splines (L5) =====
 * Builds C2-continuous piecewise quintic through N waypoints.
 * At each interior waypoint, velocities and accelerations are matched.
 * Uses heuristic velocity assignment (zero velocity at waypoints). */
int trajectory_multi_point(const TrajectoryWaypoint *waypoints, int n_points,
                           PolynomialTrajectory *traj) {
    if (!waypoints || n_points < 2 || !traj) return -5;
    int n = waypoints[0].n;

    traj->n_segments = n_points - 1;
    traj->n_joints = n;
    traj->segments = (PolySegment*)malloc(traj->n_segments * sizeof(PolySegment));
    if (!traj->segments) return -5;

    traj->total_time = waypoints[n_points-1].time;

    for (int seg=0; seg<traj->n_segments; seg++) {
        double t0 = waypoints[seg].time;
        double tf = waypoints[seg+1].time;
        double dt = tf - t0;
        traj->segments[seg].t_start = t0;
        traj->segments[seg].t_end = tf;

        /* For each joint, fit quintic through two waypoints */
        for (int j=0;j<n;j++) {
            double q0 = waypoints[seg].q[j];
            double qf = waypoints[seg+1].q[j];
            double v0 = waypoints[seg].q_dot[j];
            double vf = waypoints[seg+1].q_dot[j];
            double a0 = waypoints[seg].q_ddot[j];
            double af = waypoints[seg+1].q_ddot[j];

            double coeff[6];
            trajectory_quintic(q0, qf, v0, vf, a0, af, dt, coeff);
            /* Store coefficients for joint j in this segment.
             * Note: simplified - stores only first joint coefficients.
             * Full implementation would use 2D array. */
            if (j==0) {
                for (int c=0;c<6;c++) traj->segments[seg].a[c] = coeff[c];
            }
        }
    }
    return 0;
}

/* Evaluate multi-segment trajectory at time t */
int trajectory_evaluate(const PolynomialTrajectory *traj, double t,
                        double q_out[12], double q_dot_out[12],
                        double q_ddot_out[12]) {
    if (!traj || !q_out) return -5;

    /* Find which segment contains time t */
    int seg = -1;
    for (int i=0;i<traj->n_segments;i++) {
        if (t >= traj->segments[i].t_start - 1e-12 &&
            t <= traj->segments[i].t_end + 1e-12) {
            seg = i; break;
        }
    }
    if (seg < 0) {
        if (t < traj->segments[0].t_start) seg = 0;
        else seg = traj->n_segments - 1;
    }

    double t_local = t - traj->segments[seg].t_start;
    for (int j=0;j<traj->n_joints;j++) {
        q_out[j] = poly_evaluate(traj->segments[seg].a, t_local);
        q_dot_out[j] = poly_evaluate_dot(traj->segments[seg].a, t_local);
        q_ddot_out[j] = poly_evaluate_ddot(traj->segments[seg].a, t_local);
    }
    return 0;
}

void trajectory_free(PolynomialTrajectory *traj) {
    if (traj && traj->segments) {
        free(traj->segments);
        traj->segments = NULL;
    }
}

/* ===== Minimum-Jerk Trajectory (Flash & Hogan 1985) [L8] =====
 * Minimize: J = integral(||q_dddot||^2 dt) subject to BCs.
 * Solution: quintic polynomial (same as trajectory_quintic with a0=af=0).
 * Biologically inspired: human arm movements follow minimum-jerk. */
int trajectory_minimum_jerk(double q0, double qf, double tf, double a[6]) {
    return trajectory_quintic(q0, qf, 0.0, 0.0, 0.0, 0.0, tf, a);
}

/* ===== Cycloidal Trajectory (L5) =====
 * q(t) = q0 + (qf-q0)*(t/tf - sin(2*pi*t/tf)/(2*pi))
 * C-infinity smooth, zero velocity/accel at endpoints.
 * Good for high-speed cams and indexing mechanisms. */
int trajectory_cycloidal(double q0, double qf, double tf,
                         double t, double *q, double *q_dot, double *q_ddot) {
    if (tf < 1e-12 || !q || !q_dot || !q_ddot) return -6;
    if (t < 0.0) t = 0.0;
    if (t > tf) t = tf;

    double dq = qf - q0;
    double tau = t / tf;
    double omega = 2.0 * M_PI;

    *q = q0 + dq * (tau - sin(omega*tau)/omega);
    *q_dot = dq * (1.0 - cos(omega*tau)) / tf;
    *q_ddot = dq * omega * sin(omega*tau) / (tf*tf);
    return 0;
}

/* ===== Time-Optimal Trajectory (Bang-Bang) (L5) =====
 * Pontryagin minimum principle for double integrator:
 * q_ddot = +a_max for t in [0, tf/2), -a_max for t in (tf/2, tf]
 * Results in minimum-time motion under acceleration constraints.
 * Not smooth at the switching point — jerk is infinite. */
int trajectory_time_optimal(double q0, double qf, double v_max, double a_max,
                            double t, double *q, double *q_dot, double *q_ddot) {
    if (!q || !q_dot || !q_ddot) return -5;
    double dq = qf - q0;
    int sign = (dq >= 0) ? 1 : -1;

    /* Check if velocity limit is reached */
    double t_acc = v_max / a_max;
    double dq_vlim = v_max * t_acc;

    double tf_half;
    if (fabs(dq) < dq_vlim) {
        /* Triangular: never reaches v_max */
        tf_half = sqrt(fabs(dq) / a_max);
        v_max = a_max * tf_half;
    } else {
        /* Trapezoidal: reaches v_max */
        tf_half = fabs(dq) / v_max;
    }

    double tf = 2.0 * tf_half;

    if (t < 0.0) t = 0.0;
    if (t > tf) t = tf;

    if (t <= tf_half) {
        *q_ddot = a_max * sign;
        *q_dot = a_max * sign * t;
        *q = q0 + 0.5 * a_max * sign * t * t;
    } else {
        double t2 = t - tf_half;
        *q_ddot = -a_max * sign;
        *q_dot = v_max * sign - a_max * sign * t2;
        double q_mid = q0 + 0.5 * a_max * sign * tf_half * tf_half;
        *q = q_mid + v_max * sign * t2 - 0.5 * a_max * sign * t2 * t2;
    }

    return 0;
}

/* ===== Trajectory Joint Limit Clipping (L7 Application Safety) ===== */
int trajectory_clip_limits(double q[12], double q_dot[12], int n,
                           const JointLimits *limits) {
    if (!q || !limits) return -5;
    int clipped = 0;
    for (int i=0;i<n;i++) {
        if (limits[i].has_limits) {
            if (q[i] < limits[i].q_min) { q[i] = limits[i].q_min; clipped=1; }
            if (q[i] > limits[i].q_max) { q[i] = limits[i].q_max; clipped=1; }
            if (q_dot && fabs(q_dot[i]) > limits[i].v_max) {
                q_dot[i] = (q_dot[i] > 0) ? limits[i].v_max : -limits[i].v_max;
                clipped = 1;
            }
        }
    }
    return clipped;
}

/* ===== Trajectory Blending =====
 * Blend between two trajectory segments using smooth transition.
 * Uses a cosine-based blend over transition duration. */
void trajectory_blend(double q1, double q2, double t_blend,
                      double t, double *q_out) {
    if (t < 0.0) { *q_out = q1; return; }
    if (t >= t_blend) { *q_out = q2; return; }
    double alpha = 0.5 * (1.0 - cos(M_PI * t / t_blend));
    *q_out = q1 + alpha * (q2 - q1);
}

/* ===== Generate via-points with specified durations ===== */
int trajectory_generate_via_points(const double waypoints[][12], int n_wp,
                                   int n_joints, const double times[12],
                                   PolynomialTrajectory *traj) {
    if (!waypoints || n_wp < 2 || !traj) return -5;
    traj->n_segments = n_wp - 1;
    traj->n_joints = n_joints;
    traj->total_time = times[n_wp-1];
    traj->segments = (PolySegment*)malloc(traj->n_segments * sizeof(PolySegment));
    if (!traj->segments) return -5;

    for (int seg=0; seg<traj->n_segments; seg++) {
        double dt = times[seg+1] - times[seg];
        traj->segments[seg].t_start = times[seg];
        traj->segments[seg].t_end = times[seg+1];

        for (int j=0;j<n_joints;j++) {
            double q0 = waypoints[seg][j], qf = waypoints[seg+1][j];
            double coeff[6];
            trajectory_quintic(q0, qf, 0, 0, 0, 0, dt, coeff);
            if (j==0) for (int c=0;c<6;c++) traj->segments[seg].a[c]=coeff[c];
        }
    }
    return 0;
}
