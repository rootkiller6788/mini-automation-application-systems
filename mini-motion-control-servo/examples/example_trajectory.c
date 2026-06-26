/*
 * example_trajectory.c — Motion Trajectory Planning Comparison
 *
 * Demonstrates: trapezoidal, S-curve, quintic polynomial, and PVT
 *               trajectory generation for a pick-and-place move.
 *
 * Usage: ./example_trajectory
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "servo_trajectory.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void print_trajectory_header(const char *name) {
    printf("\n--- %s ---\n", name);
    printf("  Index   Time(s)       Pos(rad)      Vel(rad/s)    Acc(rad/s²)");
    printf("    Jerk(rad/s³)\n");
}

static void print_trajectory_row(int i, double t, double p, double v, double a, double j) {
    printf("  %5d   %8.4f    %12.6f   %12.6f   %12.4f",
           i, t, p, v, a);
    if (!isnan(j))
        printf("   %12.4f", j);
    printf("\n");
}

int main(void) {
    double q_start = 0.0;
    double q_end   = 6.2832;   /* 1 full revolution in rad */

    printf("=== Trajectory Planning Methods Comparison ===\n");
    printf("Move: %.4f → %.4f rad (1 revolution)\n\n", q_start, q_end);

    /* ===== 1. Trapezoidal Profile ===== */
    motion_profile_t trap = {
        .pos_start = q_start,
        .pos_target = q_end,
        .v_max = 10.0,
        .a_max = 50.0,
        .d_max = 50.0,
    };
    trap_profile_plan(&trap);
    printf("1. Trapezoidal Profile:\n");
    printf("   t_total = %.4f s\n", trap.t_total);

    print_trajectory_header("Trapezoidal Profile");
    int n_trap = 20;
    for (int i = 0; i <= n_trap; i++) {
        double t = i * trap.t_total / n_trap;
        double p, v, a;
        trap_profile_eval(&trap, t, &p, &v, &a);
        print_trajectory_row(i, t, p, v, a, NAN);
    }

    /* ===== 2. S-Curve (Jerk-Limited) Profile ===== */
    motion_profile_t scurve = {
        .pos_start = q_start,
        .pos_target = q_end,
        .v_max = 10.0,
        .a_max = 50.0,
        .d_max = 50.0,
        .j_max = 500.0,
    };
    scurve_profile_plan(&scurve);
    printf("\n2. S-Curve (Jerk-Limited) Profile:\n");
    printf("   t_total = %.4f s (j_max = %.1f rad/s³)\n", scurve.t_total, scurve.j_max);

    print_trajectory_header("S-Curve Profile");
    int n_s = 20;
    for (int i = 0; i <= n_s; i++) {
        double t = i * scurve.t_total / n_s;
        double p, v, a, j;
        scurve_profile_eval(&scurve, t, &p, &v, &a, &j);
        print_trajectory_row(i, t, p, v, a, j);
    }

    /* ===== 3. Quintic Polynomial ===== */
    poly5_trajectory_t poly5;
    poly5_plan(&poly5, q_start, 0.0, 0.0, q_end, 0.0, 0.0, 1.0);
    printf("\n3. Quintic Polynomial Profile:\n");
    printf("   T = 1.0 s (zero velocity/accel boundaries)\n");

    print_trajectory_header("Quintic Polynomial");
    int n_p5 = 20;
    for (int i = 0; i <= n_p5; i++) {
        double t = i * 1.0 / n_p5;
        double p, v, a;
        poly5_eval(&poly5, t, &p, &v, &a);
        print_trajectory_row(i, t, p, v, a, NAN);
    }

    /* ===== 4. PVT (via-point) Trajectory ===== */
    pvt_trajectory_t pvt;
    pvt_trajectory_init(&pvt, 10);

    /* Define via-points with velocities */
    pvt_add_waypoint(&pvt, 0.0, q_start, 0.0);
    pvt_add_waypoint(&pvt, 0.3, 2.0, 8.0);
    pvt_add_waypoint(&pvt, 0.6, 4.0, 10.0);
    pvt_add_waypoint(&pvt, 0.8, 5.5, 5.0);
    pvt_add_waypoint(&pvt, 1.0, q_end, 0.0);

    printf("\n4. PVT (Position-Velocity-Time) Via-Point Trajectory:\n");
    printf("   Via-points: t={0.0, 0.3, 0.6, 0.8, 1.0}s\n");

    print_trajectory_header("PVT Trajectory");
    for (int i = 0; i <= 20; i++) {
        double t = i * 1.0 / 20;
        double p, v, a;
        pvt_trajectory_eval(&pvt, t, &p, &v, &a);
        print_trajectory_row(i, t, p, v, a, NAN);
    }

    pvt_trajectory_free(&pvt);

    /* ===== 5. Multi-Axis Synchronization ===== */
    printf("\n5. Multi-Axis Synchronization:\n");

    double q_start_m[] = {0.0, 0.0, 0.0};
    double q_end_m[]   = {5.0, 3.0, 2.0};
    double v_max_m[]   = {5.0, 3.0, 2.0};
    double a_max_m[]   = {20.0, 15.0, 10.0};
    double T_common;

    int ret = multi_axis_sync_time(3, q_start_m, q_end_m,
                                   v_max_m, a_max_m, &T_common);
    if (ret == 0) {
        printf("   Axes: 3\n");
        printf("   Distances: [%.2f, %.2f, %.2f] units\n",
               q_end_m[0]-q_start_m[0], q_end_m[1]-q_start_m[1], q_end_m[2]-q_start_m[2]);
        printf("   Common duration: %.4f s\n", T_common);
    }

    printf("\n=== Trajectory Comparison Complete ===\n");
    return 0;
}
