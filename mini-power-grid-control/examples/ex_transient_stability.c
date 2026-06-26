/**
 * ex_transient_stability.c
 *
 * Transient stability analysis demonstration.
 * Computes critical clearing time for a single-machine
 * infinite-bus system and simulates the rotor angle
 * trajectory during and after a fault.
 */

#include "stability_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Transient Stability Analysis Demo ===\n\n");

    /* SMIB system: generator connected to infinite bus via double-circuit line */
    SMIB smib;
    smib.H = 5.0;         /* Inertia: 5 seconds (typical thermal unit) */
    smib.D = 0.05;        /* Light damping */
    smib.X_d = 0.30;      /* Generator transient reactance */
    smib.X_tr = 0.10;     /* Transformer reactance */
    smib.X_line = 0.50;   /* Single line reactance (double: 0.25 p.u.) */
    smib.E_prime = 1.20;  /* Internal voltage */
    smib.V_inf = 1.00;    /* Infinite bus voltage */
    smib.omega_s = 377.0; /* 60 Hz */
    smib.P_m = 0.90;      /* Mechanical power input */

    /* Pre-fault: both lines in service */
    double X_pre = smib.X_d + smib.X_tr + smib.X_line / 2.0;
    double P_max_pre = smib.E_prime * smib.V_inf / X_pre;
    double delta_0 = asin(smib.P_m / P_max_pre);

    printf("Pre-fault state:\n");
    printf("  X_total = %.4f p.u.\n", X_pre);
    printf("  P_max   = %.4f p.u.\n", P_max_pre);
    printf("  delta_0 = %.4f rad (%.1f deg)\n", delta_0, delta_0 * 180.0 / M_PI);

    /* Fault scenario: 3-phase fault at generator bus */
    double P_e_fault = 0.05;  /* Near-zero during fault */
    /* Post-fault: one line tripped */
    double X_post = smib.X_d + smib.X_tr + smib.X_line;
    double P_max_post = smib.E_prime * smib.V_inf / X_post;
    double P_e_post = P_max_post;

    printf("\nFault scenario:\n");
    printf("  P_e during fault = %.2f p.u.\n", P_e_fault);
    printf("  P_e post fault   = %.2f p.u. (one line tripped)\n", P_e_post);
    printf("  X_total (post)   = %.4f p.u.\n", X_post);

    /* Equal Area Criterion */
    double cca = sa_equal_area_cca(&smib, P_e_fault, P_e_post);
    double cct = sa_critical_clearing_time(&smib, cca);

    printf("\nEqual Area Criterion Results:\n");
    printf("  Critical clearing angle (CCA): %.4f rad (%.1f deg)\n",
           cca, cca * 180.0 / M_PI);
    printf("  Critical clearing time (CCT):  %.0f ms\n", cct * 1000.0);

    /* Swing equation simulation */
    printf("\nSwing curve simulation:\n");
    SwingEq sw;
    sa_swing_init(&smib, &sw);
    printf("  Initial delta: %.4f rad, omega: %.6f p.u.\n", sw.delta, sw.omega);

    /* Simulate with a clearing time slightly less than CCT (stable case) */
    double dt = 0.001;  /* 1 ms step */
    int n_fault = (int)(cct * 0.9 / dt);   /* Clear at 90% of CCT */
    int n_total = 2000;                     /* Simulate 2 seconds */
    double *Pe_seq = (double*)calloc((size_t)n_total, sizeof(double));
    double *delta_seq = (double*)calloc((size_t)n_total, sizeof(double));
    double *omega_seq = (double*)calloc((size_t)n_total, sizeof(double));

    for (int i = 0; i < n_total; i++) {
        if (i < n_fault) {
            Pe_seq[i] = P_e_fault * P_max_pre;  /* During fault */
        } else {
            Pe_seq[i] = P_e_post * sin(sw.delta);  /* Post-fault */
        }
    }

    sa_swing_simulate(&sw, Pe_seq, n_total, dt, delta_seq, omega_seq);

    printf("  Clearing at t = %.0f ms (%.0f%% of CCT)\n", n_fault * dt * 1000.0, 90.0);
    printf("\n  Time (ms)  Delta (rad)  Delta (deg)  Omega (p.u.)\n");
    printf("  ---------  -----------  -----------  ------------\n");

    int step = n_total / 10;
    for (int i = 0; i < n_total; i += step) {
        printf("  %9.0f  %11.4f  %11.2f  %12.6f\n",
               i * dt * 1000.0, delta_seq[i],
               delta_seq[i] * 180.0 / M_PI, omega_seq[i]);
    }

    double delta_max = delta_seq[0];
    for (int i = 1; i < n_total; i++) {
        if (delta_seq[i] > delta_max) delta_max = delta_seq[i];
    }
    printf("\n  Maximum delta: %.4f rad (%.1f deg)\n",
           delta_max, delta_max * 180.0 / M_PI);
    printf("  Delta_max - delta_0: %.4f rad\n", delta_max - delta_0);
    printf("  (Stable if first swing angle does not exceed instability limit)\n");

    /* Small-signal analysis at post-fault equilibrium */
    sw.P_e = sw.P_m;  /* Restore equilibrium */
    double A[4];
    sa_small_signal_matrix(&sw, A);
    double sigma, omega_d, zeta;
    sa_eigenvalues_2x2(A, &sigma, &omega_d, &zeta);

    printf("\nSmall-signal stability at post-fault equilibrium:\n");
    printf("  Eigenvalues: %.4f +/- j%.4f\n", sigma, omega_d);
    printf("  Damping ratio: %.4f (%.1f%%)\n", zeta, zeta * 100.0);
    printf("  Oscillation frequency: %.2f Hz\n", omega_d / (2.0 * M_PI));

    free(Pe_seq);
    free(delta_seq);
    free(omega_seq);
    printf("\n=== Transient Stability Demo Complete ===\n");
    return 0;
}