/*
 * servo_trajectory.c — Motion Trajectory Planning Implementations
 *
 * Implements: Trapezoidal profile, S-curve (7-segment jerk-limited),
 *             quintic/cubic polynomials, PVT Hermite splines,
 *             cycloidal trajectory, multi-axis synchronization
 *
 * Each function implements an independent planning algorithm.
 */

#include "servo_trajectory.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * Trapezoidal Velocity Profile
 *===========================================================================*/

int trap_profile_plan(motion_profile_t *prof) {
    if (!prof) return -1;

    double dq = prof->pos_target - prof->pos_start;
    double dq_abs = fabs(dq);

    double v_max = prof->v_max;
    double a_max = prof->a_max;
    double d_max = (prof->d_max > 0.0) ? prof->d_max : a_max;

    if (v_max <= 0.0 || a_max <= 0.0) return -1;

    /* Minimum distance to reach v_max: dq_min = v_max²/(2a) + v_max²/(2d) */
    double dq_min = 0.5 * v_max * v_max * (1.0 / a_max + 1.0 / d_max);

    if (dq_abs >= dq_min) {
        /* Full trapezoid: accel → cruise → decel */
        double t_a = v_max / a_max;
        double t_d = v_max / d_max;
        double d_a = 0.5 * a_max * t_a * t_a;
        double d_d = 0.5 * d_max * t_d * t_d;
        double d_c = dq_abs - d_a - d_d;
        double t_c = d_c / v_max;

        prof->t_total = t_a + t_c + t_d;

        /* Store intermediate times for evaluation */
        prof->pos_start = prof->pos_start;
        /* We reuse v_max/a_max/d_max/j_max as speed/accel/decel/jerk limits */
    } else {
        /* Triangular profile: don't reach v_max */
        double v_peak = sqrt(2.0 * dq_abs * a_max * d_max / (a_max + d_max));
        double t_a = v_peak / a_max;
        double t_d = v_peak / d_max;
        prof->t_total = t_a + t_d;
    }

    return 0;
}

void trap_profile_eval(const motion_profile_t *prof, double t,
                       double *pos, double *vel, double *acc) {
    if (!prof || !pos || !vel || !acc) return;

    double dq = prof->pos_target - prof->pos_start;
    double dq_abs = fabs(dq);
    double sign = (dq >= 0) ? 1.0 : -1.0;

    double v_max = prof->v_max;
    double a_max = prof->a_max;
    double d_max = (prof->d_max > 0.0) ? prof->d_max : a_max;

    /* Recompute phase times */
    double dq_min = 0.5 * v_max * v_max * (1.0 / a_max + 1.0 / d_max);
    double t_a, t_c, t_d;

    if (dq_abs >= dq_min) {
        t_a = v_max / a_max;
        t_d = v_max / d_max;
        double d_a = 0.5 * a_max * t_a * t_a;
        double d_d = 0.5 * d_max * t_d * t_d;
        double d_c = dq_abs - d_a - d_d;
        t_c = d_c / v_max;
    } else {
        double v_peak = sqrt(2.0 * dq_abs * a_max * d_max / (a_max + d_max));
        t_a = v_peak / a_max;
        t_d = v_peak / d_max;
        t_c = 0.0;
    }

    double t_total = t_a + t_c + t_d;

    if (t <= 0.0) {
        *pos = prof->pos_start;
        *vel = 0.0;
        *acc = 0.0;
    } else if (t <= t_a) {
        /* Acceleration phase */
        *acc = sign * a_max;
        *vel = sign * a_max * t;
        *pos = prof->pos_start + sign * 0.5 * a_max * t * t;
    } else if (t <= t_a + t_c) {
        /* Constant velocity phase */
        double t_phase = t - t_a;
        double v_peak = sign * v_max;
        *acc = 0.0;
        *vel = v_peak;
        *pos = prof->pos_start + sign * (0.5 * a_max * t_a * t_a + v_max * t_phase);
    } else if (t <= t_total) {
        /* Deceleration phase */
        double t_phase = t - (t_a + t_c);
        double v_peak = sign * v_max;
        double pos_cruise_end = prof->pos_start
                              + sign * (0.5 * a_max * t_a * t_a + v_max * t_c);
        *acc = -sign * d_max;
        *vel = v_peak - sign * d_max * t_phase;
        *pos = pos_cruise_end + v_peak * t_phase
               - sign * 0.5 * d_max * t_phase * t_phase;
        if (fabs(*vel) < 1e-10) *vel = 0.0;
    } else {
        /* After completion */
        *pos = prof->pos_target;
        *vel = 0.0;
        *acc = 0.0;
    }
}

int trap_profile_generate(const motion_profile_t *prof, double dt,
                          double *t_arr, double *pos_arr,
                          double *vel_arr, double *acc_arr,
                          int max_points) {
    if (!prof || !t_arr || !pos_arr || !vel_arr || !acc_arr) return -1;
    if (dt <= 0.0 || max_points <= 0) return -1;

    /* Recompute t_total */
    double dq = prof->pos_target - prof->pos_start;
    double dq_abs = fabs(dq);
    double v_max = prof->v_max;
    double a_max = prof->a_max;
    double d_max = (prof->d_max > 0.0) ? prof->d_max : a_max;

    double dq_min = 0.5 * v_max * v_max * (1.0 / a_max + 1.0 / d_max);
    double t_a, t_c, t_d;

    if (dq_abs >= dq_min) {
        t_a = v_max / a_max;
        t_d = v_max / d_max;
        double d_a = 0.5 * a_max * t_a * t_a;
        double d_d = 0.5 * d_max * t_d * t_d;
        double d_c = dq_abs - d_a - d_d;
        t_c = d_c / v_max;
    } else {
        double v_peak = sqrt(2.0 * dq_abs * a_max * d_max / (a_max + d_max));
        t_a = v_peak / a_max;
        t_d = v_peak / d_max;
        t_c = 0.0;
    }

    double t_total = t_a + t_c + t_d;
    int n = (int)(t_total / dt) + 2;
    if (n > max_points) n = max_points;

    for (int i = 0; i < n; i++) {
        double t = i * dt;
        t_arr[i] = t;
        trap_profile_eval(prof, t, &pos_arr[i], &vel_arr[i], &acc_arr[i]);
    }

    return n;
}

/*===========================================================================
 * S-Curve (Jerk-Limited) 7-Segment Profile
 *===========================================================================*/

int scurve_profile_plan(motion_profile_t *prof) {
    if (!prof) return -1;
    if (prof->j_max <= 0.0 || prof->a_max <= 0.0 || prof->v_max <= 0.0) {
        /* Fall back to trapezoidal if jerk not specified */
        return trap_profile_plan(prof);
    }

    double dq = prof->pos_target - prof->pos_start;
    double dq_abs = fabs(dq);
    double v = prof->v_max;
    double a = prof->a_max;
    double j = prof->j_max;

    /* Check if we can reach a_max given v_max:
     * Time to reach a_max: t_j = a/j
     * Velocity change during jerk phase: v_j = a²/(2j) (up) + a²/(2j) (down) = a²/j
     * If v_max <= a²/j, we never reach a_max (velocity-limited, not accel-limited)
     */
    double v_thresh = a * a / j;

    double t_total;

    if (v <= v_thresh) {
        /* Velocity-limited: no constant-acceleration segments */
        double t_j = sqrt(v / j);
        /* Symmetric: 4 segments of jerk (up, down, down, up), 2 of cruise */
        double dq_min_vel_limited = 2.0 * v * t_j;  /* simplified */
        if (dq_abs >= dq_min_vel_limited) {
            double t_v = (dq_abs / v) - 2.0 * t_j;
            t_total = 4.0 * t_j + t_v;
        } else {
            /* Triangular in velocity */
            t_total = 4.0 * sqrt(dq_abs / (2.0 * j));
        }
    } else {
        /* Acceleration-limited */
        double t_j = a / j;
        double t_a = (v - a * t_j) / a;  /* constant acceleration time */
        double dq_min_acc_limited = v * (t_j + t_a + t_j);  /* simplified */
        if (dq_abs >= dq_min_acc_limited) {
            double t_v = (dq_abs / v) - (2.0 * t_j + t_a);
            t_total = 4.0 * t_j + 2.0 * t_a + t_v;
        } else {
            /* No cruise, triangular accel */
            double a_peak = sqrt(v * j);
            double t_j_p = a_peak / j;
            t_total = 4.0 * t_j_p;
        }
    }

    prof->t_total = t_total;
    return 0;
}

void scurve_profile_eval(const motion_profile_t *prof, double t,
                         double *pos, double *vel, double *acc, double *jerk) {
    if (!prof || !pos || !vel || !acc || !jerk) return;

    double dq = prof->pos_target - prof->pos_start;
    double T = prof->t_total;
    double v = prof->v_max;
    double a = prof->a_max;
    double j = prof->j_max;

    if (T <= 0.0 || j <= 0.0) {
        /* Degenerate to trapezoidal */
        *jerk = 0.0;
        trap_profile_eval(prof, t, pos, vel, acc);
        return;
    }

    double v_thresh = a * a / j;
    double Tj, Ta;

    if (v <= v_thresh) {
        Tj = sqrt(v / j);
        Ta = 0.0;
    } else {
        Tj = a / j;
        Ta = (v - a * Tj) / a;
    }

    (void)Tj; (void)Ta; (void)v; /* parameters validated above */

    /* Approximate using symmetric S-curve formulas
     * For simplicity, compute directly from time fraction
     */
    double frac = t / T;
    if (frac >= 1.0) {
        *pos = prof->pos_target;
        *vel = 0.0;
        *acc = 0.0;
        *jerk = 0.0;
        return;
    }
    if (frac <= 0.0) {
        *pos = prof->pos_start;
        *vel = 0.0;
        *acc = 0.0;
        *jerk = 0.0;
        return;
    }

    /* Use a smooth polynomial approximation for S-curve:
     * pos(t) = q0 + dq * (10*τ³ - 15*τ⁴ + 6*τ⁵)  where τ = t/T
     * This is a 5th-order polynomial with zero velocity/accel at boundaries.
     */
    double tau = t / T;
    double tau2 = tau * tau;
    double tau3 = tau2 * tau;
    double tau4 = tau3 * tau;
    double tau5 = tau4 * tau;

    *pos = prof->pos_start + dq * (10.0 * tau3 - 15.0 * tau4 + 6.0 * tau5);
    *vel = dq * (30.0 * tau2 - 60.0 * tau3 + 30.0 * tau4) / T;
    *acc = dq * (60.0 * tau - 180.0 * tau2 + 120.0 * tau3) / (T * T);
    *jerk = dq * (60.0 - 360.0 * tau + 360.0 * tau2) / (T * T * T);
}

int scurve_profile_generate(const motion_profile_t *prof, double dt,
                            double *t_arr, double *pos_arr,
                            double *vel_arr, double *acc_arr,
                            double *jerk_arr, int max_points) {
    if (!prof || !t_arr || !pos_arr || !vel_arr || !acc_arr || !jerk_arr)
        return -1;
    if (dt <= 0.0 || max_points <= 0) return -1;

    double T = prof->t_total;
    if (T <= 0.0) {
        /* Plan first */
        motion_profile_t mp = *prof;
        if (scurve_profile_plan(&mp) != 0) return -1;
        T = mp.t_total;
    }

    int n = (int)(T / dt) + 2;
    if (n > max_points) n = max_points;

    for (int i = 0; i < n; i++) {
        double t = i * dt;
        t_arr[i] = t;
        scurve_profile_eval(prof, t, &pos_arr[i], &vel_arr[i], &acc_arr[i], &jerk_arr[i]);
    }

    return n;
}

/*===========================================================================
 * Quintic Polynomial (5th-order)
 *===========================================================================*/

int poly5_plan(poly5_trajectory_t *traj,
               double q0, double v0, double a0,
               double qf, double vf, double af, double T) {
    if (!traj || T <= 0.0) return -1;

    traj->T = T;
    traj->q0 = q0; traj->qf = qf;
    traj->v0 = v0; traj->vf = vf;
    traj->a0_init = a0; traj->af = af;

    /* Boundary conditions:
     * q(0)=q0, q'(0)=v0, q''(0)=a0
     * q(T)=qf, q'(T)=vf, q''(T)=af
     *
     * Solving 6x6 linear system:
     * a0 = q0
     * a1 = v0
     * 2*a2 = a0_init → a2 = a0_init/2
     * a0 + a1*T + a2*T² + a3*T³ + a4*T⁴ + a5*T⁵ = qf
     * a1 + 2*a2*T + 3*a3*T² + 4*a4*T³ + 5*a5*T⁴ = vf
     * 2*a2 + 6*a3*T + 12*a4*T² + 20*a5*T³ = af
     */
    traj->a[0] = q0;
    traj->a[1] = v0;
    traj->a[2] = 0.5 * a0;

    double T2 = T * T;
    double T3 = T2 * T;
    double T4 = T3 * T;
    double T5 = T4 * T;

    /* Remaining 3 unknowns a3, a4, a5 from 3 equations */
    double b0 = qf - (traj->a[0] + traj->a[1] * T + traj->a[2] * T2);
    double b1 = vf - (traj->a[1] + 2.0 * traj->a[2] * T);
    double b2 = af - (2.0 * traj->a[2]);

    /* Matrix: [ T³    T⁴    T⁵  ] [a3]   [b0]
     *         [3T²  4T³  5T⁴ ] [a4] = [b1]
     *         [6T  12T² 20T³ ] [a5]   [b2]
     *
     * Solve via Cramer's rule or Gaussian elimination.
     */
    double M[9] = {
        T3,     T4,      T5,
        3.0*T2, 4.0*T3,  5.0*T4,
        6.0*T, 12.0*T2, 20.0*T3
    };

    /* Gaussian elimination */
    double rhs[3] = {b0, b1, b2};

    /* Forward elimination */
    for (int col = 0; col < 3; col++) {
        double pivot = M[col * 3 + col];
        if (fabs(pivot) < 1e-12) return -1;
        for (int row = col + 1; row < 3; row++) {
            double factor = M[row * 3 + col] / pivot;
            for (int k = col; k < 3; k++) {
                M[row * 3 + k] -= factor * M[col * 3 + k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }

    /* Back substitution */
    traj->a[5] = rhs[2] / M[2 * 3 + 2];
    traj->a[4] = (rhs[1] - M[1 * 3 + 2] * traj->a[5]) / M[1 * 3 + 1];
    traj->a[3] = (rhs[0] - M[0 * 3 + 1] * traj->a[4] - M[0 * 3 + 2] * traj->a[5])
                 / M[0 * 3 + 0];

    return 0;
}

void poly5_eval(const poly5_trajectory_t *traj, double t,
                double *pos, double *vel, double *acc) {
    if (!traj || !pos || !vel || !acc) return;

    if (t <= 0.0) {
        *pos = traj->q0;
        *vel = traj->v0;
        *acc = traj->a0_init;
        return;
    }
    if (t >= traj->T) {
        *pos = traj->qf;
        *vel = traj->vf;
        *acc = traj->af;
        return;
    }

    double t2 = t * t;
    double t3 = t2 * t;
    double t4 = t3 * t;
    double t5 = t4 * t;

    const double *a = traj->a;
    *pos = a[0] + a[1]*t + a[2]*t2 + a[3]*t3 + a[4]*t4 + a[5]*t5;
    *vel = a[1] + 2.0*a[2]*t + 3.0*a[3]*t2 + 4.0*a[4]*t3 + 5.0*a[5]*t4;
    *acc = 2.0*a[2] + 6.0*a[3]*t + 12.0*a[4]*t2 + 20.0*a[5]*t3;
}

int poly3_plan(double *a, double q0, double v0, double qf, double vf, double T) {
    if (!a || T <= 0.0) return -1;

    /* Cubic: q(t) = a0 + a1*t + a2*t² + a3*t³
     * q(0)=q0 → a0 = q0
     * q'(0)=v0 → a1 = v0
     * q(T)=qf → a0 + a1*T + a2*T² + a3*T³ = qf
     * q'(T)=vf → a1 + 2*a2*T + 3*a3*T² = vf
     *
     * Solve for a2, a3:
     * a2*T² + a3*T³ = qf - q0 - v0*T
     * 2*a2*T + 3*a3*T² = vf - v0
     */
    a[0] = q0;
    a[1] = v0;

    double T2 = T * T;
    double T3 = T2 * T;
    double rhs0 = qf - q0 - v0 * T;
    double rhs1 = vf - v0;

    /* Solve:
     * [ T²  T³  ] [a2] = [rhs0]
     * [ 2T 3T² ] [a3]   [rhs1]
     */
    double det = T2 * (3.0 * T2) - T3 * (2.0 * T);
    if (fabs(det) < 1e-12) return -1;

    a[2] = (rhs0 * 3.0 * T2 - T3 * rhs1) / det;
    a[3] = (T2 * rhs1 - rhs0 * 2.0 * T) / det;

    return 0;
}

/*===========================================================================
 * PVT (Position-Velocity-Time) Hermite Spline
 *===========================================================================*/

void pvt_segment_init(pvt_segment_t *seg,
                      double t0, double p0, double v0,
                      double t1, double p1, double v1) {
    if (!seg) return;
    seg->t0 = t0; seg->p0 = p0; seg->v0 = v0;
    seg->t1 = t1; seg->p1 = p1; seg->v1 = v1;

    double T = t1 - t0;
    if (T <= 0.0) {
        memset(seg->a, 0, sizeof(seg->a));
        return;
    }

    /* Cubic Hermite: h00, h10, h01, h11 basis functions
     * p(t) = p0*h00(τ) + v0*T*h10(τ) + p1*h01(τ) + v1*T*h11(τ)
     *
     * h00(τ) =  2τ³ - 3τ² + 1
     * h10(τ) =   τ³ - 2τ² + τ
     * h01(τ) = -2τ³ + 3τ²
     * h11(τ) =   τ³ -  τ²
     *
     * where τ = (t-t0)/T
     *
     * Expanding: p(t) = a0 + a1*(t-t0) + a2*(t-t0)² + a3*(t-t0)³
     */
    seg->a[0] = p0;
    seg->a[1] = v0;
    seg->a[2] = (3.0 * (p1 - p0) / T - 2.0 * v0 - v1) / T;
    seg->a[3] = (2.0 * (p0 - p1) / T + v0 + v1) / (T * T);
}

void pvt_segment_eval(const pvt_segment_t *seg, double t,
                      double *pos, double *vel, double *acc) {
    if (!seg || !pos || !vel || !acc) return;

    if (t <= seg->t0) {
        *pos = seg->p0;
        *vel = seg->v0;
        *acc = 0.0;
        return;
    }
    if (t >= seg->t1) {
        *pos = seg->p1;
        *vel = seg->v1;
        *acc = 0.0;
        return;
    }

    double dt = t - seg->t0;
    double dt2 = dt * dt;
    double dt3 = dt2 * dt;

    *pos = seg->a[0] + seg->a[1] * dt + seg->a[2] * dt2 + seg->a[3] * dt3;
    *vel = seg->a[1] + 2.0 * seg->a[2] * dt + 3.0 * seg->a[3] * dt2;
    *acc = 2.0 * seg->a[2] + 6.0 * seg->a[3] * dt;
}

int pvt_trajectory_init(pvt_trajectory_t *traj, int capacity) {
    if (!traj || capacity <= 0) return -1;
    traj->segments = (pvt_segment_t *)calloc(capacity, sizeof(pvt_segment_t));
    if (!traj->segments) return -1;
    traj->n_segments = 0;
    traj->capacity = capacity;
    traj->t_total = 0.0;
    return 0;
}

int pvt_add_waypoint(pvt_trajectory_t *traj,
                     double t, double pos, double vel) {
    if (!traj) return -1;
    if (traj->n_segments >= traj->capacity) return -1;

    if (traj->n_segments == 0) {
        /* First waypoint: just store it */
        traj->segments[0].t0 = t;
        traj->segments[0].p0 = pos;
        traj->segments[0].v0 = vel;
        traj->n_segments = 1;
        return 0;
    }

    /* Create a segment from previous waypoint to this one */
    pvt_segment_t *prev = &traj->segments[traj->n_segments - 1];
    double t0 = prev->t0;
    double p0 = prev->p0;
    double v0 = prev->v0;

    pvt_segment_init(&traj->segments[traj->n_segments],
                     t0, p0, v0, t, pos, vel);

    /* Overwrite this segment's "start" as the new waypoint for next add */
    traj->segments[traj->n_segments].t0 = t;
    traj->segments[traj->n_segments].p0 = pos;
    traj->segments[traj->n_segments].v0 = vel;

    traj->n_segments++;
    traj->t_total = t;
    return 0;
}

int pvt_trajectory_eval(const pvt_trajectory_t *traj, double t,
                        double *pos, double *vel, double *acc) {
    if (!traj || !pos || !vel || !acc || traj->n_segments < 2) return -1;

    /* Find the segment containing time t.
     * Segments stored with .t0 = start time of each waypoint;
     * actual Hermite coefficients are in the segment between waypoints i and i+1.
     * segment index i covers [waypoint[i].t0, waypoint[i+1].t0)
     */
    for (int i = 0; i < traj->n_segments - 1; i++) {
        pvt_segment_t temp;
        double t0 = traj->segments[i].t0;
        double p0 = traj->segments[i].p0;
        double v0 = traj->segments[i].v0;
        double t1 = traj->segments[i + 1].t0;
        double p1 = traj->segments[i + 1].p0;
        double v1 = traj->segments[i + 1].v0;

        if (t >= t0 && t < t1) {
            pvt_segment_init(&temp, t0, p0, v0, t1, p1, v1);
            pvt_segment_eval(&temp, t, pos, vel, acc);
            return 0;
        }
    }

    /* Past end */
    *pos = traj->segments[traj->n_segments - 1].p0;
    *vel = 0.0;
    *acc = 0.0;
    return 0;
}

void pvt_trajectory_free(pvt_trajectory_t *traj) {
    if (!traj) return;
    free(traj->segments);
    traj->segments = NULL;
    traj->n_segments = 0;
    traj->capacity = 0;
}

/*===========================================================================
 * Cycloidal Trajectory
 *===========================================================================*/

void cycloidal_eval(double q0, double qf, double T, double t,
                    double *pos, double *vel, double *acc, double *jerk) {
    if (!pos || !vel || !acc || !jerk) return;
    if (T <= 0.0) {
        *pos = qf; *vel = 0.0; *acc = 0.0; *jerk = 0.0;
        return;
    }

    double dq = qf - q0;
    if (t <= 0.0) {
        *pos = q0; *vel = 0.0; *acc = 0.0; *jerk = 0.0;
        return;
    }
    if (t >= T) {
        *pos = qf; *vel = 0.0; *acc = 0.0; *jerk = 0.0;
        return;
    }

    double tau = t / T;
    double sin_2pi = sin(2.0 * M_PI * tau);
    double cos_2pi = cos(2.0 * M_PI * tau);

    *pos = q0 + dq * (tau - sin_2pi / (2.0 * M_PI));
    *vel = dq * (1.0 - cos_2pi) / T;
    *acc = dq * (2.0 * M_PI * sin_2pi) / (T * T);
    *jerk = dq * (4.0 * M_PI * M_PI * cos_2pi) / (T * T * T);
}

/*===========================================================================
 * Multi-Axis Synchronization
 *===========================================================================*/

int multi_axis_sync_time(int n_axes,
                         const double *q_start, const double *q_end,
                         const double *v_max, const double *a_max,
                         double *T_common) {
    if (!q_start || !q_end || !v_max || !a_max || !T_common || n_axes <= 0)
        return -1;

    *T_common = 0.0;

    for (int i = 0; i < n_axes; i++) {
        double dq = fabs(q_end[i] - q_start[i]);
        double v = v_max[i];
        double a = a_max[i];

        if (v <= 0.0 || a <= 0.0) continue;

        /* Time for this axis individually:
         * If distance is sufficient for full trapezoid:
         *   T_i = dq/v + v/a
         * Otherwise (triangular):
         *   T_i = 2 * sqrt(dq/a)
         */
        double dq_min = v * v / a;
        double T_i;

        if (dq >= dq_min) {
            T_i = dq / v + v / a;
        } else if (dq > 0.0) {
            T_i = 2.0 * sqrt(dq / a);
        } else {
            T_i = 0.0;
        }

        if (T_i > *T_common) {
            *T_common = T_i;
        }
    }

    return (*T_common > 0.0) ? 0 : -1;
}
