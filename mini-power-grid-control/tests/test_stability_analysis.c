#include "stability_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define EPS 1e-6

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED - %s\n", m); } while(0)
#define CHECK(c) do { if (!(c)) { FAIL(#c); return; } } while(0)

static void test_swing_init(void) {
    TEST("swing init");
    SMIB smib;
    smib.H = 5.0; smib.D = 0.1; smib.X_d = 0.3;
    smib.X_tr = 0.1; smib.X_line = 0.5;
    smib.E_prime = 1.2; smib.V_inf = 1.0;
    smib.omega_s = 2.0 * 3.14159 * 60.0;
    smib.P_m = 0.8;

    SwingEq sw;
    sa_swing_init(&smib, &sw);
    CHECK(sw.H == 5.0);
    CHECK(sw.omega == 1.0);
    CHECK(sw.P_max > 0.0);
    CHECK(sw.delta > 0.0);
    PASS();
}

static void test_rk4_step(void) {
    TEST("rk4 step");
    SMIB smib = {5.0, 0.1, 0.3, 0.1, 0.5, 1.2, 1.0, 377.0, 0.8};
    SwingEq sw;
    sa_swing_init(&smib, &sw);

    /* Apply a fault (reduce P_e) to trigger transient dynamics */
    double delta_before = sw.delta;
    sw.P_e = 0.2;  /* fault drops electrical power */
    sa_swing_rk4_step(&sw, 0.01);
    CHECK(sw.delta != delta_before);
    PASS();
}

static void test_equal_area_cca(void) {
    TEST("equal area CCA");
    /* Use SMIB with P_m well below P_max so CCA is meaningful */
    SMIB smib = {5.0, 0.0, 0.3, 0.1, 0.5, 1.2, 1.0, 377.0, 0.8};
    double cca = sa_equal_area_cca(&smib, 0.05, 0.9);
    CHECK(cca > 0.0);
    PASS();
}

static void test_cct(void) {
    TEST("critical clearing time");
    /* Larger P_m gives more acceleration -> larger CCT range */
    SMIB smib = {5.0, 0.0, 0.3, 0.1, 0.3, 1.2, 1.0, 377.0, 0.6};
    double cca = sa_equal_area_cca(&smib, 0.05, 1.0);
    double cct = sa_critical_clearing_time(&smib, cca);
    CHECK(cct > 0.0);
    PASS();
}

static void test_small_signal(void) {
    TEST("small signal matrix");
    SMIB smib = {5.0, 0.1, 0.3, 0.1, 0.5, 1.2, 1.0, 377.0, 0.8};
    SwingEq sw;
    sa_swing_init(&smib, &sw);

    double A[4];
    sa_small_signal_matrix(&sw, A);

    double sigma, omega_d, zeta;
    sa_eigenvalues_2x2(A, &sigma, &omega_d, &zeta);
    CHECK(zeta > 0.0);
    PASS();
}

static void test_max_power(void) {
    TEST("max power transfer");
    double Pmax = sa_max_power_transfer(1.0, 1.0, 0.1);
    CHECK(fabs(Pmax - 10.0) < EPS);
    PASS();
}

int main(void) {
    printf("=== test_stability_analysis ===\n");
    test_swing_init();
    test_rk4_step();
    test_equal_area_cca();
    test_cct();
    test_small_signal();
    test_max_power();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}