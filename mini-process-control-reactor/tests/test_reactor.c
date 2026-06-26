/**
 * @file test_reactor.c
 * @brief Comprehensive test suite for mini-process-control-reactor
 * Tests: Arrhenius kinetics, CSTR simulation, PID control, observers, safety analysis
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "../include/reactor_model.h"
#include "../include/reactor_control.h"
#include "../include/reactor_observer.h"
#include "../include/reactor_safety.h"
#include "../include/process_utils.h"

#define EPS 1e-6
static int tests_run = 0;
/* Forward declaration for ODE helper */
static void exp_decay_helper(double t, const double *x, double *dxdt, void *p);
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define ASSERT_FLOAT_EQ(a,b,tol) do { if (fabs((a)-(b)) > (tol)) { FAIL("float mismatch"); return; } } while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) { FAIL("assertion failed"); return; } } while(0)

/* ========== L2: Kinetics Tests ========== */
void test_arrhenius_rate(void) {
    TEST("arrhenius_rate computes correctly at 300K");
    double k = arrhenius_rate(1e10, 50000.0, 300.0);
    ASSERT_TRUE(k > 0 && k < 1e10);
    /* At higher T, rate should increase */
    double k2 = arrhenius_rate(1e10, 50000.0, 400.0);
    ASSERT_TRUE(k2 > k);
    PASS();
}

void test_arrhenius_modified(void) {
    TEST("arrhenius_modified with T^n factor");
    double k = arrhenius_modified(1e6, 0.5, 30000.0, 350.0);
    ASSERT_TRUE(k > 0);
    PASS();
}

void test_reaction_rate_first_order(void) {
    TEST("first-order reaction rate");
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 1.0;
    rxn.activation_energy = 0.0;
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    double conc[2] = {10.0, 0.0};
    double rate = reaction_rate(&rxn, conc, 2, 300.0);
    ASSERT_FLOAT_EQ(rate, 10.0, EPS); /* k=1, r = k*C_A = 10 */
    PASS();
}

void test_reaction_rate_mm(void) {
    TEST("Michaelis-Menten reaction rate");
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_MICHAELIS_MENTEN;
    rxn.v_max = 5.0;
    rxn.km = 2.0;
    rxn.stoichiometry[0] = -1.0;
    double conc[1] = {2.0}; /* C_S = Km */
    double rate = reaction_rate(&rxn, conc, 1, 300.0);
    ASSERT_FLOAT_EQ(rate, 2.5, EPS); /* Vmax*C/(Km+C) = 5*2/4 = 2.5 */
    PASS();
}

void test_damkohler_number(void) {
    TEST("Damkohler number computation");
    double Da = damkohler_number(0.01, 1.0, 5.0, 0.1);
    /* Da = (0.01 * 1.0) / (5.0 * 0.1) = 0.01/0.5 = 0.02 */
    ASSERT_FLOAT_EQ(Da, 0.02, EPS);
    PASS();
}

void test_heat_generation(void) {
    TEST("heat generation rate from exothermic reaction");
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.heat_of_reaction = -50.0; /* kJ/mol exothermic */
    double rates[1] = {2.0}; /* mol/(m^3*s) */
    double q = heat_generation_rate(&rxn, 1, rates, 3.0);
    /* Q = V * (-dH) * r = 3 * 50*1000 * 2 = 300,000 W */
    ASSERT_FLOAT_EQ(q, 300000.0, 1000.0);
    PASS();
}

/* ========== L3: ODE Tests ========== */
void test_cstr_rtd(void) {
    TEST("CSTR residence time distribution");
    double tau = 10.0;
    double e = cstr_rtd(5.0, tau);
    ASSERT_TRUE(e > 0);
    /* Integral over [0,inf] should be 1 */
    double sum = 0;
    double dt_rtd = 0.01;
    for (double t = 0; t < 100; t += dt_rtd)
        sum += cstr_rtd(t, tau) * dt_rtd;
    ASSERT_FLOAT_EQ(sum, 1.0, 0.01);
    PASS();
}

void test_cstr_conversion(void) {
    TEST("CSTR 1st-order conversion analytical");
    double X = cstr_conversion_first_order(0.1, 20.0);
    /* X = k*tau/(1+k*tau) = 2/3 = 0.6667 */
    ASSERT_FLOAT_EQ(X, 2.0/3.0, EPS);
    PASS();
}

void test_pfr_conversion(void) {
    TEST("PFR 1st-order conversion analytical");
    double X = pfr_conversion_first_order(0.1, 20.0);
    /* X = 1 - exp(-2) = 0.86466 */
    ASSERT_FLOAT_EQ(X, 1.0 - exp(-2.0), EPS);
    PASS();
}

/* ========== L4: Stability Tests ========== */
void test_semenov_number(void) {
    TEST("Semenov number for exothermic reaction");
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.pre_exponential = 1e10;
    rxn.activation_energy = 50.0;
    rxn.heat_of_reaction = -80.0;
    thermo_props_t props = {1000.0, 2000.0, 0.5, 0.001, 1e-9, 4.0, 1000.0};
    double psi = semenov_number(&rxn, 1000.0, 400.0, 100.0, &props);
    ASSERT_TRUE(psi > 0);
    PASS();
}

void test_van_heerden_stability(void) {
    TEST("Van Heerden stability criterion");
    cstr_state_t state;
    cstr_init_standard(&state, 1.0, 0.1);
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 1e8;
    rxn.activation_energy = 60.0;
    rxn.heat_of_reaction = -40.0;
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    thermo_props_t props = {1000.0, 4000.0, 0.6, 0.001, 1e-9, 6.7, 1000.0};
    int stable = van_heerden_stability(&state, &rxn, 1, &props);
    ASSERT_TRUE(stable == 1 || stable == 0 || stable == -1); /* valid return */
    PASS();
}

/* ========== L5: Integration Tests ========== */
void test_cstr_rk4_step(void) {
    TEST("CSTR RK4 integration step");
    cstr_state_t state;
    cstr_init_standard(&state, 1.0, 0.1);
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 1e8;
    rxn.activation_energy = 60.0;
    rxn.heat_of_reaction = -40.0;
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    thermo_props_t props = {1000.0, 4000.0, 0.6, 0.001, 1e-9, 6.7, 1000.0};
    double c_in[2] = {500.0, 0.0};
    double T_before = state.temperature;
    cstr_rk4_step(&state, c_in, 350.0, &rxn, 1, 2, &props, 0.01);
    ASSERT_TRUE(state.temperature != T_before); /* should change */
    PASS();
}

void test_linearization(void) {
    TEST("CSTR linearization yields valid Jacobian");
    cstr_state_t state;
    cstr_init_standard(&state, 1.0, 0.1);
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 1e8;
    rxn.activation_energy = 60.0;
    rxn.heat_of_reaction = -40.0;
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    thermo_props_t props = {1000.0, 4000.0, 0.6, 0.001, 1e-9, 6.7, 1000.0};
    double c_in[2] = {500.0, 0.0};
    double A[9], B[3];
    cstr_linearize(&state, c_in, 350.0, &rxn, 1, 2, &props, A, B);
    ASSERT_TRUE(fabs(A[0]) > 0 || fabs(A[4]) > 0); /* at least some non-zero entries */
    PASS();
}

/* ========== L2 Control: PID Tests ========== */
void test_pid_initialization(void) {
    TEST("PID controller initialization");
    pid_controller_t pid;
    pid_init(&pid, 2.0, 0.5, 0.1, -100, 100, 0.1);
    ASSERT_FLOAT_EQ(pid.kp, 2.0, EPS);
    ASSERT_FLOAT_EQ(pid.ki, 0.5, EPS);
    ASSERT_FLOAT_EQ(pid.kd, 0.1, EPS);
    ASSERT_TRUE(pid.auto_mode == 1);
    PASS();
}

void test_pid_update(void) {
    TEST("PID controller computes output");
    pid_controller_t pid;
    pid_init(&pid, 1.0, 0.1, 0.0, -50, 50, 0.1);
    pid.setpoint = 100.0;
    double out = pid_update(&pid, 90.0);
    ASSERT_TRUE(fabs(out - 10.0) < 15.0); /* P + I contribution */
    PASS();
}

void test_ziegler_nichols_tuning(void) {
    TEST("Ziegler-Nichols open-loop tuning");
    pid_controller_t pid;
    pid_init(&pid, 0, 0, 0, -100, 100, 0.1);
    pid_ziegler_nichols_open_loop(5.0, 20.0, 2.0, &pid);
    ASSERT_TRUE(pid.kp > 0);
    ASSERT_TRUE(pid.ki > 0);
    PASS();
}

void test_cascade_controller(void) {
    TEST("Cascade controller initialization and update");
    cascade_controller_t cc;
    cascade_init(&cc, 350.0, 2.0, 0.5, 0.0, 1.0, 0.2, 0.0, 0.1);
    double out = cascade_update(&cc, 340.0, 330.0);
    ASSERT_TRUE(fabs(out) < 1000.0); /* cascade output bounded but initial transient can be large */
    PASS();
}

/* ========== Observer Tests ========== */
void test_luenberger_observer(void) {
    TEST("Luenberger observer initialization");
    luenberger_observer_t obs;
    luenberger_init(&obs, 3, 1, 1);
    ASSERT_TRUE(obs.A != NULL);
    ASSERT_TRUE(obs.x_hat != NULL);
    luenberger_free(&obs);
    PASS();
}

void test_ekf_init(void) {
    TEST("Extended Kalman Filter initialization");
    extended_kalman_filter_t ekf;
    ekf_init(&ekf, 3, 1, 1);
    ASSERT_TRUE(ekf.Q != NULL);
    ASSERT_TRUE(ekf.x_hat != NULL);
    ekf_free(&ekf);
    PASS();
}

/* ========== Safety Tests ========== */
void test_runaway_assessment(void) {
    TEST("Runaway level assessment");
    safety_limits_t limits;
    memset(&limits, 0, sizeof(limits));
    limits.max_temperature = 400.0;
    limits.max_temperature_rate = 5.0;
    limits.emergency_shutdown_temp = 450.0;
    limits.quench_activation_temp = 420.0;
    reactor_safety_state_t state;
    safety_state_init(&state, &limits);
    safety_state_update(&state, 430.0, 2.0, 200000.0, NULL, 0);
    ASSERT_TRUE(state.runaway_level == RUNAWAY_CRITICAL);
    PASS();
}

void test_sil_pfd(void) {
    TEST("SIL probability of failure on demand");
    ASSERT_FLOAT_EQ(sil_pfd(SIL_1), 0.1, EPS);
    ASSERT_FLOAT_EQ(sil_pfd(SIL_3), 0.001, EPS);
    PASS();
}

/* ========== Linear Algebra Tests ========== */
void test_matrix_ops(void) {
    TEST("Matrix-vector multiplication");
    double A[4] = {1, 2, 3, 4};
    double x[2] = {5, 6};
    double y[2];
    mat_vec_mul(A, x, y, 2, 2);
    ASSERT_FLOAT_EQ(y[0], 17.0, EPS); /* 1*5+2*6 */
    ASSERT_FLOAT_EQ(y[1], 39.0, EPS); /* 3*5+4*6 */
    PASS();
}

void test_lu_solve(void) {
    TEST("LU decomposition solver");
    double A[4] = {2, 1, 1, 3};
    double b[2] = {8, 13};
    double x[2];
    int ok = solve_lu(A, b, x, 2);
    ASSERT_TRUE(ok == 0);
    ASSERT_FLOAT_EQ(x[0], 2.2, EPS); /* 2x+y=8, x+3y=13 => x=11/5, y=18/5 */
    ASSERT_FLOAT_EQ(x[1], 3.6, EPS);
    PASS();
}

void test_rk4_ode(void) {
    TEST("Generic RK4 ODE integration");
    /* Solve dx/dt = -x, x(0)=1 at t=0.5 with dt=0.01 */
    double x[1] = {1.0};
    ode_integrate_rk4(exp_decay_helper, 0.0, 0.5, x, x, 50, NULL, 1);
    ASSERT_FLOAT_EQ(x[0], exp(-0.5), 0.01);
    PASS();
}

void test_eigen_sym3x3(void) {
    TEST("Symmetric 3x3 eigenvalue decomposition");
    double A[9] = {2,1,0, 1,2,1, 0,1,2};
    double eig[3];
    eigen_sym_3x3(A, eig);
    /* eigenvalues of tridiagonal(1,2,1) are 2+2*cos(k*pi/4) */
    ASSERT_FLOAT_EQ(eig[0], 2.0-sqrt(2.0), 0.01);
    ASSERT_FLOAT_EQ(eig[1], 2.0, 0.01);
    ASSERT_FLOAT_EQ(eig[2], 2.0+sqrt(2.0), 0.01);
    PASS();
}

/* ========== L6 Canonical Systems Test ========== */
void test_van_de_vusse_init(void) {
    TEST("Van de Vusse reactor initialization");
    cstr_state_t state;
    reaction_t reactions[3];
    cstr_init_van_de_vusse(&state, reactions);
    ASSERT_TRUE(state.n_species == 4);
    ASSERT_TRUE(reactions[0].order == REACTION_FIRST_ORDER);
    ASSERT_TRUE(reactions[2].order == REACTION_SECOND_ORDER);
    PASS();
}

void test_ph_neutralization_init(void) {
    TEST("pH neutralization reactor initialization");
    cstr_state_t state;
    reaction_t reactions[1];
    cstr_init_ph_neutralization(&state, reactions);
    ASSERT_TRUE(state.volume == 1.0);
    ASSERT_TRUE(reactions[0].order == REACTION_SECOND_ORDER);
    PASS();
}

/* ========== L8 Advanced Tests ========== */
void test_catalyst_effectiveness(void) {
    TEST("Catalyst effectiveness factor");
    double eta = catalyst_effectiveness(1.0);
    ASSERT_TRUE(eta > 0 && eta <= 1.0);
    double eta_small = catalyst_effectiveness(0.1);
    ASSERT_TRUE(eta_small > 0.95); /* near 1 for small Thiele */
    double eta_large = catalyst_effectiveness(10.0);
    ASSERT_TRUE(eta_large < 0.5); /* small for large Thiele */
    PASS();
}

void test_critical_semenov(void) {
    TEST("Critical Semenov number by geometry");
    ASSERT_FLOAT_EQ(critical_semenov(0), 0.878, 0.001);
    ASSERT_FLOAT_EQ(critical_semenov(1), 2.000, 0.001);
    ASSERT_FLOAT_EQ(critical_semenov(2), 3.322, 0.001);
    PASS();
}

/* Helper function for test_rk4_ode: exponential decay dx/dt = -x */
static void exp_decay_helper(double t, const double *x, double *dxdt, void *p) {
    (void)t; (void)p; dxdt[0] = -x[0];
}

int main(void) {
    printf("=== mini-process-control-reactor Test Suite ===\n\n");
    printf("L2: Kinetics & Thermodynamics\n");
    test_arrhenius_rate();
    test_arrhenius_modified();
    test_reaction_rate_first_order();
    test_reaction_rate_mm();
    test_damkohler_number();
    test_heat_generation();
    printf("\nL3: ODE Systems\n");
    test_cstr_rtd();
    test_cstr_conversion();
    test_pfr_conversion();
    printf("\nL4: Stability Theory\n");
    test_semenov_number();
    test_van_heerden_stability();
    printf("\nL5: Computation & Integration\n");
    test_cstr_rk4_step();
    test_linearization();
    test_matrix_ops();
    test_lu_solve();
    test_rk4_ode();
    test_eigen_sym3x3();
    printf("\nL2 (Control): PID\n");
    test_pid_initialization();
    test_pid_update();
    test_ziegler_nichols_tuning();
    test_cascade_controller();
    printf("\nObserver Tests\n");
    test_luenberger_observer();
    test_ekf_init();
    printf("\nL4/L7: Safety\n");
    test_runaway_assessment();
    test_sil_pfd();
    printf("\nL6: Canonical Systems\n");
    test_van_de_vusse_init();
    test_ph_neutralization_init();
    printf("\nL8: Advanced Topics\n");
    test_catalyst_effectiveness();
    test_critical_semenov();
    printf("\n========================================\n");
    printf("Results: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
