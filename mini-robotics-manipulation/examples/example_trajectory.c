/* example_trajectory.c - Trajectory Planning Demo
 * Demonstrates cubic, quintic, LSPB, and cycloidal trajectories.
 * L6 Canonical: Point-to-point motion planning. */
#include "robot_types.h"
#include "robot_trajectory.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Trajectory Planning Demo ===\n\n");

    double q0=0.0, qf=1.0, tf=2.0;
    int n_steps=20;
    double dt=tf/n_steps;

    /* Cubic trajectory */
    printf("--- Cubic Trajectory (v0=0, vf=0) ---\n");
    double cubic_a[4];
    trajectory_cubic(q0, qf, 0.0, 0.0, tf, cubic_a);
    printf("Coefficients: [%.4f, %.4f, %.4f, %.4f]\n",
           cubic_a[0], cubic_a[1], cubic_a[2], cubic_a[3]);
    printf("Time  Position  Velocity\n");
    for (int i=0;i<=n_steps;i++) {
        double t=i*dt;
        double q=cubic_a[0]+t*(cubic_a[1]+t*(cubic_a[2]+t*cubic_a[3]));
        double v=cubic_a[1]+t*(2*cubic_a[2]+t*3*cubic_a[3]);
        printf("%.2f  % 7.4f  % 7.4f\n", t, q, v);
    }

    /* Quintic trajectory */
    printf("\n--- Quintic Trajectory ---\n");
    double quintic_a[6];
    trajectory_quintic(q0, qf, 0.0, 0.0, 0.0, 0.0, tf, quintic_a);
    printf("Using poly_evaluate:\n");
    for (int i=0;i<=n_steps;i++) {
        double t=i*dt;
        printf("t=%.2f: q=%.4f v=%.4f a=%.4f\n", t,
               poly_evaluate(quintic_a, t),
               poly_evaluate_dot(quintic_a, t),
               poly_evaluate_ddot(quintic_a, t));
    }

    /* LSPB trajectory */
    printf("\n--- LSPB Trapezoidal ---\n");
    double v_max=1.0, a_max=2.0;
    printf("Min time: %.3f s\n", trajectory_lspb_min_time(q0, qf, v_max, a_max));
    for (int i=0;i<=n_steps;i++) {
        double t=(double)i/n_steps*tf;
        double q, qd, qdd;
        trajectory_lspb(q0, qf, v_max, a_max, tf, t, &q, &qd, &qdd);
        printf("t=%.2f: q=%.4f v=%.4f a=%.4f\n", t, q, qd, qdd);
    }

    /* Cycloidal trajectory */
    printf("\n--- Cycloidal ---\n");
    for (int i=0;i<=n_steps;i++) {
        double t=(double)i/n_steps*tf;
        double q, qd, qdd;
        trajectory_cycloidal(q0, qf, tf, t, &q, &qd, &qdd);
        printf("t=%.2f: q=%.4f v=%.4f a=%.4f\n", t, q, qd, qdd);
    }

    return 0;
}
