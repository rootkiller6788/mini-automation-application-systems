#include "agc_controller.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define EPS 1e-6

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED - %s\n", m); } while(0)
#define CHECK(c) do { if (!(c)) { FAIL(#c); return; } } while(0)

static void test_ace_computation(void) {
    TEST("ACE computation");
    AGCArea area;
    agc_area_init(&area, -10.0, 0.05, 5.0, 1.0, 100.0);

    area.P_tie_actual = 105.0;
    area.delta_f = -0.1;
    double ace = agc_compute_ACE(&area);
    /* ACE = (105-100) - 10*(-10)*(-0.1) = 5 - 10*(-10)*(-0.1) = 5 - 10 = -5 */
    CHECK(fabs(ace - (-5.0)) < EPS);
    PASS();
}

static void test_ace_at_scheduled(void) {
    TEST("ACE at scheduled");
    AGCArea area;
    agc_area_init(&area, -10.0, 0.05, 5.0, 1.0, 100.0);
    area.P_tie_actual = 100.0;
    area.delta_f = 0.0;
    double ace = agc_compute_ACE(&area);
    CHECK(fabs(ace) < EPS);
    PASS();
}

static void test_controller_step(void) {
    TEST("controller step");
    AGCArea area;
    agc_area_init(&area, -10.0, 0.05, 5.0, 1.0, 100.0);

    AGCController ctrl;
    agc_controller_init(&ctrl, 0.5, 0.1, 0.1, 1.0, -50.0, 50.0);

    area.P_tie_actual = 110.0;
    area.delta_f = -0.2;
    AGCStatus st = agc_controller_step(&ctrl, &area);
    CHECK(st == AGC_OK || st == AGC_SATURATED || st == AGC_DEADBAND);
    PASS();
}

static void test_steady_state_freq(void) {
    TEST("steady state frequency");
    /* Delta_f_ss = -Delta_P_L / (D + 1/R) */
    double df = agc_steady_state_freq_deviation(10.0, 1.0, 0.05);
    /* 1/R = 1/0.05 = 20, D+1/R = 21, df = -10/21 ~= -0.476 */
    CHECK(fabs(df - (-10.0/21.0)) < EPS);
    PASS();
}

static void test_governor_turbine(void) {
    TEST("governor turbine");
    GovernorTurbine gt;
    governor_turbine_init(&gt, 0.5, 3.0, 0.05, 100.0);
    CHECK(gt.P_m == 100.0);

    double Pm = governor_turbine_step(&gt, -0.1, 0.1);
    /* Should respond to frequency drop */
    CHECK(Pm > 100.0);
    PASS();
}

static void test_tie_line_power(void) {
    TEST("tie line power");
    double P_tie = 0.0;
    double result = agc_tie_line_power_step(&P_tie, 10.0, 0.1, -0.05, 0.5);
    /* Should accumulate power difference */
    CHECK(fabs(result) > EPS);
    PASS();
}

static void test_agc_system(void) {
    TEST("agc system create/simulate");
    AGCSystem *sys = agc_system_create(2, 60.0);
    CHECK(sys != NULL);
    CHECK(sys->n_areas == 2);

    agc_area_init(&sys->areas[0], -10.0, 0.05, 5.0, 1.0, 0.0);
    agc_area_init(&sys->areas[1], -8.0, 0.05, 4.0, 1.0, 0.0);
    agc_controller_init(&sys->controllers[0], 0.5, 0.1, 0.1, 0.5, -50.0, 50.0);
    agc_controller_init(&sys->controllers[1], 0.5, 0.1, 0.1, 0.5, -50.0, 50.0);

    sys->tie_line_K_s = 5.0;
    sys->areas[0].delta_P_L = 20.0;
    agc_system_simulate(sys, 10);
    CHECK(sys->areas[0].delta_f != 0.0);

    agc_system_free(sys);
    PASS();
}

int main(void) {
    printf("=== test_agc_controller ===\n");
    test_ace_computation();
    test_ace_at_scheduled();
    test_controller_step();
    test_steady_state_freq();
    test_governor_turbine();
    test_tie_line_power();
    test_agc_system();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}