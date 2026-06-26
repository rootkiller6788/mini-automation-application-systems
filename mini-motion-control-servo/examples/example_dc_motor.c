/*
 * example_dc_motor.c — DC Motor Step Response and Transfer Function Analysis
 *
 * Demonstrates: motor modeling, state-space simulation, transfer function
 *               evaluation, frequency response computation.
 *
 * Usage: ./example_dc_motor
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "servo_model.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    /* Typical small DC servo motor: Maxon RE25-like */
    dc_motor_params_t motor = {
        .R = 1.5,              /* Ω */
        .L = 0.0003,           /* H (300 μH) */
        .Ke = 0.0234,          /* V/(rad/s) */
        .Kt = 0.0234,          /* N·m/A   */
        .J = 1.5e-6,           /* kg·m²   */
        .B = 1.0e-7,           /* N·m/(rad/s) */
        .tau_coulomb = 0.002,  /* N·m */
        .omega_max = 2000.0    /* rad/s ≈ 19000 rpm */
    };

    printf("=== DC Motor Step Response Analysis ===\n\n");
    printf("Motor Parameters:\n");
    printf("  R = %.4f Ω, L = %.6f H\n", motor.R, motor.L);
    printf("  Ke = %.4f V/(rad/s), Kt = %.4f N·m/A\n", motor.Ke, motor.Kt);
    printf("  J = %.2e kg·m², B = %.2e N·m/(rad/s)\n\n", motor.J, motor.B);

    /* Transfer function analysis */
    dc_motor_tf_t tf;
    dc_motor_tf_init(&tf, &motor);

    printf("Transfer Function G_ωV(s) = Kt / (J*L*s² + (J*R+B*L)*s + B*R + Ke*Kt)\n");
    printf("  DC Gain:    %.4f (rad/s)/V\n", tf.K_dc);
    printf("  ω_n:        %.2f rad/s (%.2f Hz)\n", tf.omega_n, tf.omega_n / (2.0 * M_PI));
    printf("  ζ:          %.4f\n", tf.zeta);
    printf("  τ_elec:     %.6f s\n", tf.tau_e);
    printf("  τ_mech:     %.6f s\n\n", tf.tau_m);

    /* Step response simulation */
    double V_step = 12.0;      /* 12V step */
    double dt = 1e-5;          /* 10 μs time step */
    int n_steps = 5000;        /* 50 ms simulation */
    double *omega = (double *)malloc(n_steps * sizeof(double));
    double *theta = (double *)malloc(n_steps * sizeof(double));

    dc_motor_step_response(&motor, V_step, dt, n_steps, omega, theta);

    printf("Step Response (V = %.1f V, dt = %.1e s, %d steps):\n", V_step, dt, n_steps);
    printf("  Time        Speed (rad/s)    Speed (rpm)      Position (rad)\n");
    printf("  --------    -------------    ------------     --------------\n");

    int step = n_steps / 10;
    for (int i = 0; i < n_steps; i += step) {
        double t = i * dt;
        double rpm = omega[i] * 60.0 / (2.0 * M_PI);
        printf("  %.5f s    %10.4f      %8.1f       %12.6f\n",
               t, omega[i], rpm, theta[i]);
    }

    /* Steady-state analysis */
    double omega_ss = motor.Kt / (motor.B * motor.R + motor.Ke * motor.Kt) * V_step;
    printf("\n  Steady-state speed (theoretical): %.4f rad/s\n", omega_ss);
    printf("  Steady-state speed (simulated):   %.4f rad/s\n", omega[n_steps - 1]);
    printf("  Steady-state error:                %.4f %%\n",
           100.0 * fabs(omega[n_steps - 1] - omega_ss) / omega_ss);

    /* Frequency response at key frequencies */
    printf("\nFrequency Response (G_ωV):\n");
    printf("  Freq (Hz)      |G| (linear)    |G| (dB)      Phase (°)\n");
    printf("  ---------      ------------    --------      ---------\n");

    double freqs_hz[] = {1.0, 10.0, 50.0, 100.0, 200.0, 500.0, 1000.0};
    for (int i = 0; i < 7; i++) {
        double w = 2.0 * M_PI * freqs_hz[i];
        double gr, gi;
        dc_motor_tf_eval(&tf, 0.0, w, &gr, &gi);
        double mag = sqrt(gr * gr + gi * gi);
        double mag_db = 20.0 * log10(mag + 1e-12);
        double phase = atan2(gi, gr) * 180.0 / M_PI;
        printf("  %8.1f      %12.6f    %8.2f      %8.2f\n",
               freqs_hz[i], mag, mag_db, phase);
    }

    free(omega);
    free(theta);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
