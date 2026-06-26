/*
 * example_cascade.c — Cascaded Servo Control Simulation
 *
 * Demonstrates: three-loop cascade control (position/velocity/torque),
 *               auto-tuning, trajectory tracking, and performance metrics.
 *
 * This is a complete end-to-end servo drive simulation modeling a
 * real industrial motion controller architecture (e.g., Copley, Elmo, Bosch).
 *
 * Usage: ./example_cascade
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "servo_types.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "servo_model.h"
#include "servo_control.h"
#include "servo_trajectory.h"

/* Simulated encoder resolution */
#define ENCODER_CPR 4096

int main(void) {
    printf("=== Cascaded Servo Control Simulation ===\n\n");

    /* ===== Plant: DC Servo Motor ===== */
    dc_motor_params_t motor = {
        .R = 2.0,              /* Ω */
        .L = 0.0005,           /* H */
        .Ke = 0.05,            /* V/(rad/s) ≈ 0.48 V/krpm */
        .Kt = 0.05,            /* N·m/A */
        .J = 2.0e-5,           /* kg·m² */
        .B = 1.0e-5,           /* N·m/(rad/s) (low friction) */
        .tau_coulomb = 0.001,  /* N·m */
        .omega_max = 3000.0,   /* rad/s */
        .I_peak = 5.0,         /* A */
        .T_peak = 0.25,        /* N·m */
    };
    dc_motor_ss_t plant;
    dc_motor_ss_init(&plant, &motor);

    printf("Motor: R=%.1fΩ L=%.4fmH Ke=%.3f Kt=%.3f J=%.1e B=%.1e\n",
           motor.R, motor.L*1000, motor.Ke, motor.Kt, motor.J, motor.B);

    /* ===== Controller: Auto-Tuned Cascade ===== */
    cascade_controller_t csc;
    /* Position loop at 1kHz, vel at 4kHz, torque at 16kHz */
    cascade_init(&csc, 0.001, 0.00025, 0.0000625);

    /* Auto-tune with bandwidth targets:
     * Torque: 2000 Hz, Velocity: 200 Hz, Position: 40 Hz */
    cascade_auto_tune(&csc, &motor, 2000.0, 200.0, 40.0);

    printf("\nAuto-Tuned Cascade Gains:\n");
    printf("  Position: Kp=%.4f\n", csc.pos_pid.Kp);
    printf("  Velocity: Kp=%.6f Ki=%.6f\n", csc.vel_pid.Kp, csc.vel_pid.Ki);
    printf("  Torque:   Kp=%.4f Ki=%.2f\n", csc.torq_pid.Kp, csc.torq_pid.Ki);
    printf("  FF gains: vel_ff=%.2f acc_ff=%.6f\n",
           csc.vel_ff_gain, csc.acc_ff_gain);

    /* ===== Trajectory: Point-to-Point Move ===== */
    motion_profile_t prof = {
        .pos_start = 0.0,
        .pos_target = 6.2832,   /* 1 revolution */
        .v_max = 20.0,
        .a_max = 100.0,
        .d_max = 100.0,
    };
    trap_profile_plan(&prof);

    printf("\nTrajectory: %.2f → %.2f rad, t_total = %.4f s\n",
           prof.pos_start, prof.pos_target, prof.t_total);

    /* ===== Simulation Loop ===== */
    double dt_sim = 1e-5;           /* 10 μs plant integration */
    double dt_pos = csc.pos_pid.Ts; /* 1 ms position loop */
    double dt_vel = csc.vel_pid.Ts; /* 250 μs velocity loop */
    double dt_torq = csc.torq_pid.Ts; /* 62.5 μs torque loop */

    double t_sim = 0.0;
    double t_total = prof.t_total + 0.5; /* simulate a bit past end */
    int n_pos_steps = (int)(t_total / dt_pos) + 1;

    /* Logging arrays */
    double *log_t    = (double *)malloc(n_pos_steps * sizeof(double));
    double *log_ref  = (double *)malloc(n_pos_steps * sizeof(double));
    double *log_pos  = (double *)malloc(n_pos_steps * sizeof(double));
    double *log_vel  = (double *)malloc(n_pos_steps * sizeof(double));
    double *log_err  = (double *)malloc(n_pos_steps * sizeof(double));
    double *log_cmd  = (double *)malloc(n_pos_steps * sizeof(double));

    if (!log_t || !log_ref || !log_pos || !log_vel || !log_err || !log_cmd) {
        printf("ERROR: Memory allocation failed\n");
        return 1;
    }

    double prev_pos_ref = 0.0, prev_vel_ref = 0.0;
    int log_idx = 0;
    double max_err = 0.0;
    double sum_sq_err = 0.0;

    printf("\nSimulating closed-loop control...\n");

    while (t_sim < t_total && log_idx < n_pos_steps) {
        /* Get reference from trajectory */
        double pos_ref, vel_ref, acc_ref;
        trap_profile_eval(&prof, t_sim, &pos_ref, &vel_ref, &acc_ref);

        /* Read plant state (with quantization) */
        double pos_meas = plant.x[2];
        /* Encoder quantization */
        double encoder_rad_per_count = 2.0 * M_PI / ENCODER_CPR;
        pos_meas = round(pos_meas / encoder_rad_per_count) * encoder_rad_per_count;

        double vel_meas = plant.x[1];
        double torq_meas = motor.Kt * plant.x[0];  /* τ = Kt * i */

        /* ===== Multi-rate Cascade Control ===== */
        double cmd = 0.0;
        static double last_cmd = 0.0;
        /* Torque loop at 16 kHz */
        if (fmod(t_sim, dt_torq) < dt_sim * 0.5) {
            /* Velocity FF */
            double vel_ff = vel_feedforward(pos_ref, prev_pos_ref, dt_vel);
            /* Torque FF */
            double torq_ff = torque_feedforward(vel_ref, prev_vel_ref,
                                                 motor.J, motor.B,
                                                 motor.tau_coulomb, dt_vel);

            /* Velocity loop at 4 kHz (executes less frequently) */
            static double vel_ref_int = 0.0;
            if (fmod(t_sim, dt_vel) < dt_sim * 0.5) {
                /* Position loop at 1 kHz */
                if (fmod(t_sim, dt_pos) < dt_sim * 0.5) {
                    if (log_idx < n_pos_steps) {
                        log_t[log_idx]   = t_sim;
                        log_ref[log_idx] = pos_ref;
                        log_pos[log_idx] = pos_meas;
                        log_err[log_idx] = pos_ref - pos_meas;
                        log_cmd[log_idx] = last_cmd;
                        log_idx++;
                    }
                    double pos_err = pos_ref - pos_meas;
                    sum_sq_err += pos_err * pos_err;
                    if (fabs(pos_err) > max_err) max_err = fabs(pos_err);

                    vel_ref_int = pid_update(&csc.pos_pid, pos_ref, pos_meas);
                    vel_ref_int += csc.vel_ff_gain * vel_ff;
                    prev_pos_ref = pos_ref;
                }
                double torq_ref = pid_update(&csc.vel_pid, vel_ref_int + vel_ff, vel_meas);
                torq_ref += csc.acc_ff_gain * torq_ff;
                prev_vel_ref = vel_ref;
                cmd = pid_update(&csc.torq_pid, torq_ref, torq_meas);
                last_cmd = cmd;
            }
        }

        /* Apply voltage to plant (clamp to realistic range) */
        double u[2];
        u[0] = cmd;
        if (u[0] > 48.0) u[0] = 48.0;
        if (u[0] < -48.0) u[0] = -48.0;
        u[1] = 0.0;  /* no external load torque */

        dc_motor_ss_step(&plant, u, dt_sim);
        t_sim += dt_sim;
    }

    /* ===== Performance Metrics ===== */
    printf("\n=== Performance Results ===\n");
    printf("Samples logged:   %d\n", log_idx);
    printf("Max tracking error: %.6f rad (%.4f°)\n",
           max_err, max_err * 180.0 / M_PI);
    printf("RMS tracking error: %.6f rad\n",
           sqrt(sum_sq_err / log_idx));

    /* Compute settling time (error < 1% of move distance for last 5 samples) */
    double move_dist = fabs(prof.pos_target - prof.pos_start);
    double settle_threshold = 0.01 * move_dist;
    int settled_idx = log_idx;
    for (int i = log_idx - 5; i >= 0; i--) {
        if (fabs(log_err[i]) > settle_threshold) {
            settled_idx = i + 1;
            break;
        }
    }
    printf("Settling time:     %.4f s (to %.1f%% of move)\n",
           log_t[settled_idx < log_idx ? settled_idx : log_idx - 1],
           1.0);

    /* Show trajectory tracking at key points */
    printf("\nTracking Data (every 10%% of move):\n");
    printf("  Time(s)     Ref(rad)     Pos(rad)     Error(rad)    Cmd(V)\n");
    printf("  -------     --------     --------     ----------    ------\n");
    int step = log_idx / 10;
    if (step < 1) step = 1;
    for (int i = 0; i < log_idx; i += step) {
        printf("  %.5f    %10.6f   %10.6f   %11.6f   %7.2f\n",
               log_t[i], log_ref[i], log_pos[i], log_err[i], log_cmd[i]);
    }

    /* Steady-state check */
    if (log_idx > 0) {
        int last = log_idx - 1;
        printf("\nFinal state:\n");
        printf("  Position: %.6f rad (ref: %.6f, error: %.6f)\n",
               log_pos[last], log_ref[last], log_err[last]);
        printf("  Velocity: %.6f rad/s\n", plant.x[1]);
        printf("  Current:  %.6f A\n", plant.x[0]);
        printf("  Voltage:  %.2f V\n", log_cmd[last]);
    }

    free(log_t); free(log_ref); free(log_pos); free(log_vel); free(log_err); free(log_cmd);

    printf("\n=== Simulation Complete ===\n");
    return 0;
}
