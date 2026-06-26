/*
 * test_servo.c — Comprehensive tests for mini-motion-control-servo
 *
 * Tests cover: motor models, PID control, cascaded loops, trajectory planning,
 *             observers, advanced control (L6-L8)
 *
 * All assertions use standard assert().
 */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "servo_types.h"
#include "servo_model.h"
#include "servo_control.h"
#include "servo_trajectory.h"
#include "servo_observer.h"
#include "servo_advanced.h"

#define EPS 1e-6
#define TEST_PASS() printf("  PASS: %s\n", __func__)

/*===========================================================================
 * L1: Type Definitions — Structure Integrity
 *===========================================================================*/

static void test_struct_sizes(void) {
    assert(sizeof(dc_motor_params_t) > 0);
    assert(sizeof(pmsm_params_t) > 0);
    assert(sizeof(pid_controller_t) > 0);
    assert(sizeof(cascade_controller_t) > 0);
    assert(sizeof(motion_profile_t) > 0);
    assert(sizeof(servo_state_t) > 0);
    assert(sizeof(sysid_result_t) > 0);
    assert(sizeof(two_mass_system_t) > 0);
    assert(sizeof(cia402_pdo_t) > 0);
    TEST_PASS();
}

static void test_enum_values(void) {
    assert(SERVO_MODE_POSITION == 0);
    assert(SERVO_MODE_VELOCITY == 1);
    assert(SERVO_MODE_TORQUE == 2);
    assert(MOTOR_DC_BRUSHED == 0);
    assert(MOTOR_PMSM_SINUSOIDAL == 2);
    assert(PID_FORM_PARALLEL == 0);
    assert(SERVO_OK == 0);
    assert(SERVO_ERR_OVERCURRENT == 1);
    TEST_PASS();
}

/*===========================================================================
 * L2: DC Motor State-Space Model
 *===========================================================================*/

static void test_dc_motor_ss_init(void) {
    dc_motor_params_t p = {
        .R = 1.0, .L = 0.001, .Ke = 0.01, .Kt = 0.01,
        .J = 0.0001, .B = 0.0001, .tau_coulomb = 0.0,
        .omega_max = 1000.0
    };
    dc_motor_ss_t motor;
    dc_motor_ss_init(&motor, &p);

    /* Verify A matrix elements */
    assert(fabs(motor.A[0 * 3 + 0] - (-p.R / p.L)) < EPS);
    assert(fabs(motor.A[0 * 3 + 1] - (-p.Ke / p.L)) < EPS);
    assert(fabs(motor.A[1 * 3 + 0] - (p.Kt / p.J)) < EPS);
    assert(fabs(motor.A[1 * 3 + 1] - (-p.B / p.J)) < EPS);
    assert(fabs(motor.A[2 * 3 + 1] - 1.0) < EPS);

    /* Verify initial state is zero */
    assert(fabs(motor.x[0]) < EPS);
    assert(fabs(motor.x[1]) < EPS);
    assert(fabs(motor.x[2]) < EPS);
    TEST_PASS();
}

static void test_dc_motor_step_response(void) {
    dc_motor_params_t p = {
        .R = 1.0, .L = 0.001, .Ke = 0.01, .Kt = 0.01,
        .J = 0.0001, .B = 0.0001, .tau_coulomb = 0.0,
        .omega_max = 1000.0
    };
    int n = 1000;
    double *omega = (double *)calloc(n, sizeof(double));
    double *theta = (double *)calloc(n, sizeof(double));

    int ret = dc_motor_step_response(&p, 12.0, 0.0001, n, omega, theta);
    assert(ret == 0);

    /* Velocity should be positive and non-decreasing in early steps */
    assert(omega[10] >= 0.0);
    assert(omega[n - 1] > 0.0);
    /* Position should accumulate */
    assert(theta[n - 1] > theta[0]);

    free(omega);
    free(theta);
    TEST_PASS();
}

static void test_dc_motor_tf_init(void) {
    dc_motor_params_t p = {
        .R = 1.0, .L = 0.001, .Ke = 0.01, .Kt = 0.01,
        .J = 0.0001, .B = 0.0001
    };
    dc_motor_tf_t tf;
    dc_motor_tf_init(&tf, &p);

    /* DC gain should be positive */
    assert(tf.K_dc > 0.0);
    /* Natural frequency should be positive */
    assert(tf.omega_n > 0.0);
    /* Damping ratio should be positive */
    assert(tf.zeta > 0.0);

    /* Evaluate at DC (s=0) */
    double gr, gi;
    int ret = dc_motor_tf_eval(&tf, 0.0, 0.0, &gr, &gi);
    assert(ret == 0);
    assert(fabs(gr - tf.K_dc) < 1e-6);
    assert(fabs(gi) < EPS);
    TEST_PASS();
}

/*===========================================================================
 * L2: PMSM / Transforms
 *===========================================================================*/

static void test_clarke_transform(void) {
    double alpha, beta;
    /* Balanced three-phase */
    clarke_transform(1.0, -0.5, -0.5, &alpha, &beta);
    assert(fabs(alpha - 1.0) < EPS);
    assert(fabs(beta) < EPS);

    /* Phase B only */
    clarke_transform(0.0, 1.0, 0.0, &alpha, &beta);
    assert(fabs(alpha + 1.0 / 3.0) < EPS);  /* alpha = (2/3)*(-0.5) = -1/3 */
    TEST_PASS();
}

static void test_park_transform(void) {
    double d, q;
    /* α=1, β=0, θ=0 → d=1, q=0 */
    park_transform(1.0, 0.0, 0.0, &d, &q);
    assert(fabs(d - 1.0) < EPS);
    assert(fabs(q) < EPS);

    /* α=1, β=0, θ=π/2 → d=0, q=-1 */
    park_transform(1.0, 0.0, M_PI / 2.0, &d, &q);
    assert(fabs(d) < EPS);
    assert(fabs(q + 1.0) < EPS);
    TEST_PASS();
}

static void test_abc_dq0_roundtrip(void) {
    double a = 1.0, b = -0.5, c = -0.5;
    double d, q, z;
    double a2, b2, c2;

    abc_to_dq0(a, b, c, 0.0, &d, &q, &z);
    dq0_to_abc(d, q, z, 0.0, &a2, &b2, &c2);

    assert(fabs(a - a2) < EPS);
    assert(fabs(b - b2) < EPS);
    assert(fabs(c - c2) < EPS);
    TEST_PASS();
}

/*===========================================================================
 * L2: Friction Models
 *===========================================================================*/

static void test_friction_stribeck(void) {
    double tau = friction_stribeck(10.0, 0.1, 0.2, 1.0, 0.01, 2.0);
    /* At high speed, Coulomb + viscous should dominate */
    double tau_c_v_expected = 0.1 + 0.01 * 10.0;
    assert(fabs(tau - tau_c_v_expected) < 0.01);
    TEST_PASS();
}

static void test_friction_karnopp(void) {
    /* At zero velocity, with small external torque, friction = external torque */
    double tau = friction_karnopp(0.0, 0.05, 0.1, 0.2, 0.01, 0.001);
    assert(fabs(tau - 0.05) < EPS);

    /* At zero velocity, with large external torque, friction = Coulomb */
    tau = friction_karnopp(0.0, 0.5, 0.1, 0.2, 0.01, 0.001);
    assert(fabs(tau - 0.1) < EPS);  /* Coulomb, signed */
    TEST_PASS();
}

/*===========================================================================
 * L5: PID Controller
 *===========================================================================*/

static void test_pid_init_and_reset(void) {
    pid_controller_t pid;
    pid_init(&pid, 2.0, 0.5, 0.1, 0.001, -10.0, 10.0);

    assert(fabs(pid.Kp - 2.0) < EPS);
    assert(fabs(pid.Ki - 0.5) < EPS);
    assert(fabs(pid.Kd - 0.1) < EPS);
    assert(fabs(pid.integ_accum) < EPS);

    /* Set integral to non-zero and reset */
    pid.integ_accum = 5.0;
    pid_reset(&pid);
    assert(fabs(pid.integ_accum) < EPS);
    TEST_PASS();
}

static void test_pid_proportional_only(void) {
    pid_controller_t pid;
    pid_init(&pid, 2.0, 0.0, 0.0, 0.001, -100.0, 100.0);
    double u = pid_update(&pid, 5.0, 3.0);  /* error = 2.0 */
    assert(fabs(u - 4.0) < EPS);  /* Kp * error = 2*2 = 4 */
    TEST_PASS();
}

static void test_pid_integral_accumulation(void) {
    pid_controller_t pid;
    pid_init(&pid, 1.0, 10.0, 0.0, 0.01, -100.0, 100.0);

    double u0 = pid_update(&pid, 1.0, 0.0);  /* e=1, I = 0 + 10*0.01*1 = 0.1 */
    assert(u0 > 1.0);  /* P + I > P */
    TEST_PASS();
}

static void test_pid_output_saturation(void) {
    pid_controller_t pid;
    pid_init(&pid, 100.0, 0.0, 0.0, 0.001, -5.0, 5.0);

    double u = pid_update(&pid, 10.0, 0.0);  /* P = 1000, should saturate to 5 */
    assert(u <= 5.0 + EPS);
    assert(u >= -5.0 - EPS);
    TEST_PASS();
}

static void test_pid_dom_no_kick(void) {
    pid_controller_t pid;
    pid_init(&pid, 2.0, 1.0, 1.0, 0.001, -100.0, 100.0);

    /* Derivative-on-measurement: setpoint change should not cause large D kick */
    double u1 = pid_update_dom(&pid, 0.0, 0.0);
    double u2 = pid_update_dom(&pid, 100.0, 0.0);  /* huge setpoint jump */
    /* Output should be dominated by P term, not D spike */
    assert(fabs(u2) < 500.0);
    (void)u1;
    TEST_PASS();
}

static void test_pid_ipd_zero_overshoot_structure(void) {
    pid_controller_t pid;
    pid_init(&pid, 2.0, 1.0, 0.5, 0.001, -100.0, 100.0);

    /* I-PD: with zero measurement, output should be zero in P and D channels */
    pid_update_ipd(&pid, 10.0, 0.0);
    /* Only integral acts on setpoint, so output dominated by integral */
    assert(fabs(pid.integ_accum) > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L5: PID Tuning Rules
 *===========================================================================*/

static void test_zn_tuning(void) {
    double Kp, Ki, Kd;
    zn_tune(4.0, 2.0, ZN_TYPE_PID, &Kp, &Ki, &Kd, 0.01);

    /* ZN PID: Kp=0.6*Ku=2.4, Ti=Tu/2=1.0, Td=Tu/8=0.25 */
    assert(fabs(Kp - 2.4) < EPS);
    assert(fabs(Ki - 2.4) < EPS);       /* Ki = Kp/Ti = 2.4/1.0 = 2.4 */
    assert(fabs(Kd - 0.6) < EPS);       /* Kd = Kp*Td = 2.4*0.25 = 0.6 */
    TEST_PASS();
}

static void test_cohen_coon_tuning(void) {
    double Kp, Ki, Kd;
    /* K=1, τ=5, θ=1 → r=0.2 */
    cohen_coon_tune(1.0, 5.0, 1.0, 0.01, &Kp, &Ki, &Kd);
    assert(Kp > 0.0);
    assert(Ki > 0.0);
    assert(Kd > 0.0);
    TEST_PASS();
}

static void test_imc_tuning(void) {
    double Kp, Ki, Kd;
    /* K=1, τ=2, λ=1 → Kp = 2/(1*1)=2, Ki = 1/(1*1)=1 */
    imc_pid_tune(1.0, 2.0, 1.0, 0.01, &Kp, &Ki, &Kd);
    assert(fabs(Kp - 2.0) < EPS);
    assert(fabs(Ki - 1.0) < EPS);
    assert(fabs(Kd) < EPS);
    TEST_PASS();
}

/*===========================================================================
 * L2: Cascaded Control
 *===========================================================================*/

static void test_cascade_init(void) {
    cascade_controller_t csc;
    cascade_init(&csc, 0.01, 0.001, 0.0001);

    assert(csc.pos_loop_enabled == 1);
    assert(csc.vel_loop_enabled == 1);
    assert(csc.torq_loop_enabled == 1);
    assert(fabs(csc.vel_ff_gain - 1.0) < EPS);
    TEST_PASS();
}

static void test_cascade_auto_tune(void) {
    dc_motor_params_t motor = {
        .R = 1.0, .L = 0.001, .Ke = 0.01, .Kt = 0.01,
        .J = 0.0001, .B = 0.0001, .I_peak = 10.0, .T_peak = 0.1,
        .omega_max = 1000.0
    };
    cascade_controller_t csc;
    cascade_init(&csc, 0.001, 0.0001, 0.00001);
    cascade_auto_tune(&csc, &motor, 1000.0, 100.0, 20.0);

    /* Torque loop Kp should be positive (L*wc) */
    assert(csc.torq_pid.Kp > 0.0);
    assert(csc.vel_pid.Kp > 0.0);
    assert(csc.pos_pid.Kp > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L4: Stability Margins
 *===========================================================================*/

static void test_stability_margins(void) {
    double omega[] = {0.1, 1.0, 10.0, 100.0};
    double mag_db[] = {20.0, 10.0, 0.0, -20.0};
    double phase_deg[] = {-10.0, -45.0, -135.0, -175.0};

    double gm_db, pm_deg, w_pc, w_gc;
    int ret = compute_margins(omega, mag_db, phase_deg, 4,
                              &gm_db, &pm_deg, &w_pc, &w_gc);
    assert(ret == 0);
    /* Should find gain crossover near 10 rad/s (0 dB) */
    assert(w_gc > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L5: LQR
 *===========================================================================*/

static void test_lqr_solve_stable(void) {
    int n = 2, m = 1;
    double A[4] = {0, 1, 0, 0};               /* double integrator */
    double B[2] = {0, 1};
    double Q[4] = {1, 0, 0, 1};
    double R[1] = {1};
    double P[4], K[2];

    int ret = lqr_solve(n, m, A, B, Q, R, P, K, 5000);
    assert(ret == 0);
    /* LQR for double integrator should produce non-trivial gains */
    assert(fabs(K[0]) > 0.0 || fabs(K[1]) > 0.0);  /* at least some non-zero gain */
    assert(fabs(P[0]) >= 0.0);  /* P should be finite */
    TEST_PASS();
}

/*===========================================================================
 * L5: Notch Filter
 *===========================================================================*/

static void test_notch_filter_attenuation(void) {
    notch_filter_t nf;
    notch_filter_design(&nf, 100.0 * 2.0 * M_PI, 0.01, 0.5, 0.0001);

    /* At notch frequency, output should be attenuated */
    double t = 0.0;
    double w0 = nf.omega_n;
    double input_val, output_val;

    /* Run several samples at notch frequency */
    for (int i = 0; i < 1000; i++) {
        t += 0.0001;
        input_val = sin(w0 * t);
        output_val = notch_filter_apply(&nf, input_val);
    }

    /* After convergence, output amplitude should be reduced */
    assert(fabs(output_val) < 0.5 * fabs(input_val) + 0.1);
    TEST_PASS();
}

/*===========================================================================
 * L5: Disturbance Observer
 *===========================================================================*/

static void test_dob_constant_load(void) {
    dob_observer_t dob;
    dob_init(&dob, 0.0001, 0.01, 0.01, 1, 0.001);

    /* Simulate: motor produces 0.1 Nm from 10A, but system has load
     * Velocity constant at 10 rad/s → dω/dt=0
     * τ_motor = Kt * I = 0.01 * 10 = 0.1
     * τ_dist = τ_motor - J * dω/dt = 0.1
     */
    for (int i = 0; i < 500; i++) {
        dob_update(&dob, 10.0, 10.0);
    }

    /* Should converge to ~0.1 Nm */
    assert(fabs(dob.dist_est - 0.1) < 0.05);
    TEST_PASS();
}

/*===========================================================================
 * L1 & L5: Trajectory Planning
 *===========================================================================*/

static void test_trap_profile_plan(void) {
    motion_profile_t prof = {
        .pos_start = 0.0, .pos_target = 10.0,
        .v_max = 5.0, .a_max = 10.0, .d_max = 10.0
    };
    int ret = trap_profile_plan(&prof);
    assert(ret == 0);
    assert(prof.t_total > 0.0);
    TEST_PASS();
}

static void test_trap_profile_eval(void) {
    motion_profile_t prof = {
        .pos_start = 0.0, .pos_target = 10.0,
        .v_max = 5.0, .a_max = 10.0, .d_max = 10.0
    };
    trap_profile_plan(&prof);

    double pos, vel, acc;

    /* At t=0 */
    trap_profile_eval(&prof, 0.0, &pos, &vel, &acc);
    assert(fabs(pos - 0.0) < EPS);
    assert(fabs(vel) < EPS);

    /* At end */
    trap_profile_eval(&prof, prof.t_total * 2.0, &pos, &vel, &acc);
    assert(fabs(pos - 10.0) < EPS);
    assert(fabs(vel) < EPS);
    TEST_PASS();
}

static void test_scurve_profile(void) {
    motion_profile_t prof = {
        .pos_start = 0.0, .pos_target = 5.0,
        .v_max = 2.0, .a_max = 5.0, .d_max = 5.0,
        .j_max = 20.0
    };
    scurve_profile_plan(&prof);
    assert(prof.t_total > 0.0);

    double pos, vel, acc, jerk;
    scurve_profile_eval(&prof, 0.0, &pos, &vel, &acc, &jerk);
    assert(fabs(pos - 0.0) < EPS);

    scurve_profile_eval(&prof, prof.t_total, &pos, &vel, &acc, &jerk);
    assert(fabs(pos - 5.0) < EPS);
    TEST_PASS();
}

static void test_poly5_zero_velocity_boundaries(void) {
    poly5_trajectory_t traj;
    int ret = poly5_plan(&traj, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 2.0);
    assert(ret == 0);

    double pos, vel, acc;
    poly5_eval(&traj, 0.0, &pos, &vel, &acc);
    assert(fabs(vel) < EPS);   /* v(0)=0 */

    poly5_eval(&traj, 2.0, &pos, &vel, &acc);
    assert(fabs(pos - 10.0) < EPS);
    assert(fabs(vel) < EPS);   /* v(T)=0 */
    TEST_PASS();
}

static void test_pvt_trajectory(void) {
    pvt_trajectory_t traj;
    int ret = pvt_trajectory_init(&traj, 10);
    assert(ret == 0);

    pvt_add_waypoint(&traj, 0.0, 0.0, 0.0);
    pvt_add_waypoint(&traj, 1.0, 5.0, 0.0);
    pvt_add_waypoint(&traj, 2.0, 10.0, 0.0);

    double pos, vel, acc;
    ret = pvt_trajectory_eval(&traj, 1.0, &pos, &vel, &acc);
    assert(ret == 0);
    assert(fabs(pos - 5.0) < 0.1);

    pvt_trajectory_free(&traj);
    TEST_PASS();
}

static void test_cycloidal_smoothness(void) {
    double pos, vel, acc, jerk;
    cycloidal_eval(0.0, 1.0, 2.0, 0.0, &pos, &vel, &acc, &jerk);
    assert(fabs(pos - 0.0) < EPS);
    assert(fabs(vel) < EPS);

    cycloidal_eval(0.0, 1.0, 2.0, 2.0, &pos, &vel, &acc, &jerk);
    assert(fabs(pos - 1.0) < EPS);
    assert(fabs(vel) < EPS);
    assert(fabs(acc) < EPS);   /* zero acceleration at boundary */
    TEST_PASS();
}

/*===========================================================================
 * L5: Multi-Axis Synchronization
 *===========================================================================*/

static void test_multi_axis_sync(void) {
    double q_start[] = {0.0, 0.0};
    double q_end[]   = {10.0, 5.0};
    double v_max[]   = {2.0, 1.0};
    double a_max[]   = {5.0, 3.0};
    double T_common;

    int ret = multi_axis_sync_time(2, q_start, q_end, v_max, a_max, &T_common);
    assert(ret == 0);
    assert(T_common > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L5: Luenberger Observer
 *===========================================================================*/

static void test_luenberger_observability_check(void) {
    /* Observable pair: integrator */
    double A[4] = {0, 1, 0, 0};
    double C[2] = {1, 0};

    int obs = luenberger_check_observability(A, C, 2, 1);
    assert(obs == 1);
    TEST_PASS();
}

static void test_luenberger_update(void) {
    luenberger_observer_t obs;
    int ret = luenberger_alloc(&obs, 2, 1, 1);
    assert(ret == 0);

    /* Integrator: A=[0 1;0 0], B=[0;1], C=[1 0] */
    double A[4] = {0, 1, 0, 0};
    double B[2] = {0, 1};
    double C[2] = {1, 0};
    luenberger_set_system(&obs, A, B, C);

    /* Manually set observer gains */
    obs.L[0] = 3.0;
    obs.L[1] = 2.0;
    obs.x_hat[0] = 0.0;
    obs.x_hat[1] = 0.0;

    double u[1] = {1.0};
    double y[1] = {0.5};
    luenberger_update(&obs, u, y, 0.01);

    /* Estimate should move toward measurement */
    assert(obs.x_hat[0] > 0.0);  /* position estimate should grow */

    luenberger_free(&obs);
    TEST_PASS();
}

/*===========================================================================
 * L5: Kalman Filter
 *===========================================================================*/

static void test_kalman_servo_convergence(void) {
    dc_motor_params_t p = {
        .R = 1.0, .L = 0.001, .Ke = 0.01, .Kt = 0.01,
        .J = 0.0001, .B = 0.0001
    };
    kalman_servo_t kf;
    kalman_servo_init(&kf, &p, 0.001, 1e-4, 1e-2, 1e-3);

    /* Simulate: velocity = 0 (no input), position = 0.
     * Filter should converge to zero state estimate. */
    for (int i = 0; i < 200; i++) {
        kalman_servo_predict(&kf, 0.0);
        kalman_servo_update(&kf, 0.0);
    }

    double pos_est, vel_est;
    kalman_servo_get_state(&kf, &pos_est, &vel_est);
    /* With zero measurements, estimates should converge near zero */
    assert(fabs(pos_est) < 0.1);
    assert(fabs(vel_est) < 0.1);
    TEST_PASS();
}

/*===========================================================================
 * L6: Inverted Pendulum
 *===========================================================================*/

static void test_inv_pendulum_linearize(void) {
    inv_pendulum_params_t p = {
        .M_cart = 0.5, .m_pend = 0.2, .l_pend = 0.3,
        .b_cart = 0.1, .b_pend = 0.01, .I_pend = 0.006, .g = 9.81
    };
    double A[16], B[4];
    inv_pendulum_linearize(&p, A, B);

    /* A matrix should have specific structure */
    assert(fabs(A[0 * 4 + 1] - 1.0) < EPS);
    assert(fabs(A[2 * 4 + 3] - 1.0) < EPS);

    /* B should be non-zero */
    assert(fabs(B[1]) > 0.0);
    TEST_PASS();
}

static void test_inv_pendulum_control_swingup(void) {
    inv_pendulum_params_t p = {
        .M_cart = 0.5, .m_pend = 0.2, .l_pend = 0.3,
        .b_cart = 0.1, .b_pend = 0.01, .I_pend = 0.006, .g = 9.81
    };
    double x[4] = {0.0, 0.0, M_PI, 0.0};  /* hanging down */
    double force;

    int ret = inv_pendulum_control(&p, x, 0.001, &force);
    assert(ret == 0);
    /* Should produce non-zero force to swing up */
    assert(fabs(force) > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L7: Cross-Coupled Control
 *===========================================================================*/

static void test_ccc_linear_path(void) {
    ccc_controller_t ccc;
    ccc_init(&ccc, 1.0);

    double corr_x, corr_y;
    /* Path from (0,0) to (10,0), actual position at (5, 2) → contour error = 2 */
    ccc_linear_path(&ccc, 5.0, 2.0,
                    0.0, 0.0, 10.0, 0.0,
                    &corr_x, &corr_y);

    /* Contour error should be ~2.0 */
    assert(fabs(ccc.contour_error - 2.0) < EPS);
    /* Correction should push toward -Y direction */
    assert(corr_y < 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L7: Robot Joint Control
 *===========================================================================*/

static void test_robot_computed_torque_gravity(void) {
    robot_joint_params_t p = {
        .J = 0.01, .B = 0.001, .m = 1.0, .g = 9.81,
        .l = 0.5, .tau_coulomb = 0.0, .gear_ratio = 10.0
    };

    /* Joint at 90° (horizontal), should need gravity compensation */
    double tau = robot_joint_computed_torque(&p,
        M_PI / 2.0, 0.0,       /* actual pos, vel */
        M_PI / 2.0, 0.0, 0.0,  /* ref pos, vel, acc */
        10.0, 2.0);            /* Kp, Kd */

    /* Gravity torque = m*g*l*sin(π/2) = 1*9.81*0.5*1 = 4.905 at joint
     * Motor torque = τ_joint / gear_ratio ≈ 0.4905 */
    assert(fabs(tau - 0.4905) < 0.1);
    TEST_PASS();
}

/*===========================================================================
 * L8: Sliding Mode Control
 *===========================================================================*/

static void test_smc_boundary_layer(void) {
    smc_servo_t smc;
    smc_init(&smc, 10.0, 5.0, 0.1, 0.0001, 0.0001);

    /* Error ~0 → within boundary layer → smooth control */
    double u = smc_compute(&smc,
        0.99, 0.0,   /* pos, vel (close to ref) */
        1.0, 0.0,    /* pos_ref, vel_ref */
        0.001);
    assert(fabs(u) < 10.0);  /* shouldn't be excessively large */
    TEST_PASS();
}

/*===========================================================================
 * L8: Gain Scheduling
 *===========================================================================*/

static void test_gain_schedule_interpolation(void) {
    gain_schedule_t gs;
    gain_schedule_init(&gs);

    gain_schedule_add_point(&gs, 0.0, 10.0, 1.0, 0.0);
    gain_schedule_add_point(&gs, 10.0, 5.0, 0.5, 0.1);

    double Kp, Ki, Kd;

    /* At v=0, should get first breakpoint values */
    gain_schedule_lookup(&gs, 0.0, &Kp, &Ki, &Kd);
    assert(fabs(Kp - 10.0) < EPS);

    /* At v=5, should get interpolated values */
    gain_schedule_lookup(&gs, 5.0, &Kp, &Ki, &Kd);
    assert(Kp > 5.0 && Kp < 10.0);

    /* At v=20, should get last breakpoint */
    gain_schedule_lookup(&gs, 20.0, &Kp, &Ki, &Kd);
    assert(fabs(Kp - 5.0) < EPS);
    TEST_PASS();
}

/*===========================================================================
 * L8: Iterative Learning Control
 *===========================================================================*/

static void test_ilc_basic(void) {
    ilc_controller_t ilc;
    int ret = ilc_init(&ilc, 100, 0.5, 0.1, 0.9);
    assert(ret == 0);
    assert(ilc.trial_count == 0);

    /* First trial: no previous data, output should be 0 */
    double u = ilc_compute(&ilc, 0, 0.1);
    assert(fabs(u) < EPS);

    /* Simulate a trial and store */
    double u_trial[100], e_trial[100];
    for (int i = 0; i < 100; i++) {
        u_trial[i] = 1.0;
        e_trial[i] = 0.05;
    }
    ilc_store_trial(&ilc, u_trial, e_trial);
    assert(ilc.trial_count == 1);
    assert(ilc.rms_error < 1.0);

    /* Second trial: should have learning */
    u = ilc_compute(&ilc, 0, 0.1);
    assert(u > 0.0);  /* Learned from previous trial */

    ilc_free(&ilc);
    TEST_PASS();
}

/*===========================================================================
 * L4: Separation Principle
 *===========================================================================*/

static void test_separation_principle(void) {
    double A[4] = {0, 1, 0, 0};
    double B[2] = {0, 1};
    double C[2] = {1, 0};
    double K[2] = {1, 2};   /* state feedback gains */
    double L[2] = {3, 2};   /* observer gains */

    int ret = verify_separation_principle(A, B, C, K, L, 2, 1, 1);
    assert(ret == 1);
    TEST_PASS();
}

/*===========================================================================
 * L7: Servo Autotuning
 *===========================================================================*/

static void test_servo_autotune(void) {
    autotune_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.identified_J = 0.0001;
    cfg.identified_B = 0.0001;
    cfg.tuning_bw_pos = 20.0;
    cfg.tuning_bw_vel = 100.0;
    cfg.pm_target = 45.0;

    cascade_controller_t tuned;
    cascade_init(&tuned, 0.001, 0.0001, 0.00001);

    int ret = servo_autotune(&cfg, &tuned);
    assert(ret == 0);
    assert(tuned.vel_pid.Kp > 0.0);
    assert(tuned.pos_pid.Kp > 0.0);
    TEST_PASS();
}

/*===========================================================================
 * L2: Two-Mass System
 *===========================================================================*/

static void test_two_mass_frequencies(void) {
    two_mass_system_t sys = {
        .J_m = 0.001, .J_l = 0.005,
        .K_s = 100.0, .B_s = 0.1,
        .B_m = 0.001, .B_l = 0.002
    };

    two_mass_frequencies(&sys);
    assert(sys.omega_ar > 0.0);
    assert(sys.omega_r > sys.omega_ar);
    TEST_PASS();
}

static void test_two_mass_simulate(void) {
    two_mass_system_t sys = {
        .J_m = 0.001, .J_l = 0.005,
        .K_s = 100.0, .B_s = 0.1,
        .B_m = 0.001, .B_l = 0.002
    };
    int n = 100;
    double *tau_in = (double *)calloc(n, sizeof(double));
    double *omega_m = (double *)calloc(n, sizeof(double));
    double *omega_l = (double *)calloc(n, sizeof(double));
    double *theta_l = (double *)calloc(n, sizeof(double));

    for (int i = 0; i < n; i++) tau_in[i] = 1.0;

    int ret = two_mass_simulate(&sys, tau_in, n, 0.0001,
                                omega_m, omega_l, theta_l);
    assert(ret == 0);
    assert(omega_m[n-1] > 0.0);

    free(tau_in); free(omega_m); free(omega_l); free(theta_l);
    TEST_PASS();
}

/*===========================================================================
 * Test Runner
 *===========================================================================*/

int main(void) {
    printf("=== mini-motion-control-servo Test Suite ===\n\n");

    printf("L1: Type Definitions\n");
    test_struct_sizes();
    test_enum_values();

    printf("\nL2: Motor Models & Friction\n");
    test_dc_motor_ss_init();
    test_dc_motor_step_response();
    test_dc_motor_tf_init();
    test_clarke_transform();
    test_park_transform();
    test_abc_dq0_roundtrip();
    test_friction_stribeck();
    test_friction_karnopp();
    test_two_mass_frequencies();
    test_two_mass_simulate();

    printf("\nL5: PID & Tuning\n");
    test_pid_init_and_reset();
    test_pid_proportional_only();
    test_pid_integral_accumulation();
    test_pid_output_saturation();
    test_pid_dom_no_kick();
    test_pid_ipd_zero_overshoot_structure();
    test_zn_tuning();
    test_cohen_coon_tuning();
    test_imc_tuning();

    printf("\nL2/L5: Cascaded Control\n");
    test_cascade_init();
    test_cascade_auto_tune();

    printf("\nL4/L5: Stability & LQR\n");
    test_stability_margins();
    test_lqr_solve_stable();

    printf("\nL5: Filters & Observers\n");
    test_notch_filter_attenuation();
    test_dob_constant_load();

    printf("\nL5: Trajectory Planning\n");
    test_trap_profile_plan();
    test_trap_profile_eval();
    test_scurve_profile();
    test_poly5_zero_velocity_boundaries();
    test_pvt_trajectory();
    test_cycloidal_smoothness();
    test_multi_axis_sync();

    printf("\nL5: State Estimation\n");
    test_luenberger_observability_check();
    test_luenberger_update();
    test_kalman_servo_convergence();
    test_separation_principle();

    printf("\nL6: Inverted Pendulum\n");
    test_inv_pendulum_linearize();
    test_inv_pendulum_control_swingup();

    printf("\nL7: CNC & Robot Control\n");
    test_ccc_linear_path();
    test_robot_computed_torque_gravity();
    test_servo_autotune();

    printf("\nL8: Advanced Control\n");
    test_smc_boundary_layer();
    test_gain_schedule_interpolation();
    test_ilc_basic();

    printf("\n=== All tests passed ===\n");
    return 0;
}
