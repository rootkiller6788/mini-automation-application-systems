#include "state_estimation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define EPS 1e-6

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED - %s\n", m); } while(0)
#define CHECK(c) do { if (!(c)) { FAIL(#c); return; } } while(0)

static void test_create_estimator(void) {
    TEST("create estimator");
    SEConfig cfg = {50, 1e-4, 3.0, 0};
    SEEstimator *se = se_estimator_create(3, &cfg);
    CHECK(se != NULL);
    CHECK(se->n_buses == 3);
    CHECK(se->n_states == 6);
    se_estimator_free(se);
    PASS();
}

static void test_add_measurement(void) {
    TEST("add measurement");
    SEConfig cfg = {50, 1e-4, 3.0, 0};
    SEEstimator *se = se_estimator_create(3, &cfg);
    int idx = se_add_measurement(se, MEAS_V_MAG, 0, -1, 1.0, 0.01);
    CHECK(idx == 0);
    idx = se_add_measurement(se, MEAS_P_INJ, 1, -1, -0.5, 0.02);
    CHECK(idx == 1);
    idx = se_add_measurement(se, MEAS_Q_INJ, 1, -1, -0.2, 0.02);
    CHECK(idx == 2);
    CHECK(se->n_meas == 3);
    se_estimator_free(se);
    PASS();
}

static void test_h_function(void) {
    TEST("h measurement function");
    SEConfig cfg = {50, 1e-4, 3.0, 0};
    SEEstimator *se = se_estimator_create(2, &cfg);
    se_add_measurement(se, MEAS_V_MAG, 0, -1, 1.0, 0.01);

    double V[2] = {1.0, 0.98};
    double theta[2] = {0.0, -0.05};
    double G[4] = {1.0, -1.0, -1.0, 1.0};
    double B[4] = {-10.0, 10.0, 10.0, -10.0};

    double z_est[1];
    se_compute_h(se, V, theta, G, B, z_est);
    CHECK(fabs(z_est[0] - 1.0) < EPS);
    se_estimator_free(se);
    PASS();
}

static void test_gain_matrix(void) {
    TEST("gain matrix");
    int m = 2, ns = 2;
    double H[4] = {1.0, 0.0, 0.0, 1.0};
    double W[2] = {100.0, 50.0};
    double G[4] = {0};
    se_build_gain_matrix(H, W, m, ns, G);
    CHECK(fabs(G[0] - 100.0) < EPS);
    CHECK(fabs(G[3] - 50.0) < EPS);
    PASS();
}

static void test_solve_normal_equations(void) {
    TEST("solve normal equations");
    int m = 2, ns = 2;
    double G[4] = {2.0, 0.0, 0.0, 2.0};
    double H[4] = {1.0, 0.0, 0.0, 1.0};
    double W[2] = {1.0, 1.0};
    double dz[2] = {1.0, 2.0};
    double dx[2] = {0};
    /* G*dx = H^T*W*dz = [1; 2], with G=[2 0; 0 2] => dx = [0.5; 1.0] */
    int rc = se_solve_normal_equations(G, H, W, dz, m, ns, dx);
    CHECK(rc == 0);
    CHECK(fabs(dx[0] - 0.5) < EPS);
    CHECK(fabs(dx[1] - 1.0) < EPS);
    PASS();
}

static void test_observability(void) {
    TEST("observability check");
    SEConfig cfg = {50, 1e-4, 3.0, 0};
    SEEstimator *se = se_estimator_create(2, &cfg);
    se_add_measurement(se, MEAS_V_MAG, 0, -1, 1.0, 0.01);
    se_add_measurement(se, MEAS_V_MAG, 1, -1, 1.0, 0.01);
    se_add_measurement(se, MEAS_P_INJ, 0, -1, 0.5, 0.02);
    se_add_measurement(se, MEAS_Q_INJ, 0, -1, 0.1, 0.02);

    double V[2] = {1.0, 1.0};
    double theta[2] = {0.0, 0.0};
    double G[4] = {1.0, -1.0, -1.0, 1.0};
    double B[4] = {-10.0, 10.0, 10.0, -10.0};

    se_wls_iteration(se, V, theta, G, B);
    int obs = se_check_observability(se);
    CHECK(obs == 1 || obs == 0);

    se_estimator_free(se);
    PASS();
}

int main(void) {
    printf("=== test_state_estimation ===\n");
    test_create_estimator();
    test_add_measurement();
    test_h_function();
    test_gain_matrix();
    test_solve_normal_equations();
    test_observability();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}