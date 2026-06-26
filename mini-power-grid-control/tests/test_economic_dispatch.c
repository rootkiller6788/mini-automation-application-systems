#include "economic_dispatch.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define EPS 1e-6

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED - %s\n", m); } while(0)
#define CHECK(c) do { if (!(c)) { FAIL(#c); return; } } while(0)

static void test_incremental_cost(void) {
    TEST("incremental cost");
    GeneratorEcon g = {1, 0.01, 2.0, 100.0, 10.0, 100.0, 1};
    double ic = ed_incremental_cost(&g, 50.0);
    CHECK(fabs(ic - 3.0) < EPS);
    double cost = ed_unit_cost(&g, 50.0);
    CHECK(cost > 0.0);
    PASS();
}

static void test_simple_dispatch(void) {
    TEST("simple dispatch");
    GeneratorEcon gens[2];
    gens[0].id = 1; gens[0].a = 0.01; gens[0].b = 2.0; gens[0].c = 100.0;
    gens[0].P_min = 10.0; gens[0].P_max = 100.0; gens[0].online = 1;
    gens[1].id = 2; gens[1].a = 0.02; gens[1].b = 1.5; gens[1].c = 80.0;
    gens[1].P_min = 10.0; gens[1].P_max = 80.0; gens[1].online = 1;

    EDResult *res = ed_simple_dispatch(gens, 2, 100.0, 1e-6, 100);
    CHECK(res != NULL);
    CHECK(res->converged);
    CHECK(res->dispatch[0] > 0.0);
    CHECK(res->dispatch[1] > 0.0);
    double total = res->dispatch[0] + res->dispatch[1];
    CHECK(fabs(total - 100.0) < 0.01);
    ed_result_free(res);
    PASS();
}

static void test_feasibility(void) {
    TEST("feasibility");
    GeneratorEcon gens[2];
    gens[0].P_min = 10.0; gens[0].P_max = 50.0; gens[0].online = 1;
    gens[1].P_min = 10.0; gens[1].P_max = 30.0; gens[1].online = 1;
    CHECK(ed_feasibility_check(gens, 2, 80.0) == 1);
    CHECK(ed_feasibility_check(gens, 2, 200.0) == 0);
    PASS();
}

static void test_lambda_iteration(void) {
    TEST("lambda iteration");
    GeneratorEcon gens[3];
    gens[0] = (GeneratorEcon){1, 0.005, 8.0, 500.0, 50.0, 200.0, 1};
    gens[1] = (GeneratorEcon){2, 0.008, 6.0, 300.0, 30.0, 150.0, 1};
    gens[2] = (GeneratorEcon){3, 0.010, 7.0, 400.0, 20.0, 100.0, 1};

    EDConfig cfg = {1e-6, 100, 0, 300.0};
    EDResult *res = ed_lambda_iteration(gens, 3, &cfg, NULL);
    CHECK(res != NULL);
    CHECK(res->converged);
    double total = res->dispatch[0] + res->dispatch[1] + res->dispatch[2];
    CHECK(fabs(total - 300.0) < 0.1);
    ed_result_free(res);
    PASS();
}

static void test_loss_coefficients(void) {
    TEST("B-loss coefficients");
    BLossCoeff *bl = ed_bloss_allocate(2);
    CHECK(bl != NULL);
    ed_bloss_set_B(bl, 0, 0, 0.001);
    ed_bloss_set_B(bl, 0, 1, -0.0005);
    ed_bloss_set_B(bl, 1, 0, -0.0005);
    ed_bloss_set_B(bl, 1, 1, 0.002);
    ed_bloss_set_B0(bl, 0, 0.01);
    ed_bloss_set_B0(bl, 1, 0.02);

    double P[2] = {100.0, 80.0};
    double ploss = ed_compute_losses(bl, P, 2);
    CHECK(ploss > 0.0);

    double itl = ed_incremental_loss(bl, P, 2, 0);
    CHECK(fabs(itl) < 1.0);  /* ITL should be small (fraction) */
    double pf = ed_penalty_factor(bl, P, 2, 0);
    CHECK(pf > 0.0);

    ed_bloss_free(bl);
    PASS();
}

static void test_merit_order(void) {
    TEST("merit order");
    GeneratorEcon gens[3];
    gens[0] = (GeneratorEcon){1, 0.01, 5.0, 100.0, 10.0, 100.0, 1};
    gens[1] = (GeneratorEcon){2, 0.02, 3.0, 80.0, 10.0, 100.0, 1};
    gens[2] = (GeneratorEcon){3, 0.01, 7.0, 150.0, 10.0, 100.0, 1};
    int rank[3];
    ed_merit_order(gens, 3, rank);
    CHECK(rank[0] >= 0 && rank[0] < 3);
    CHECK(rank[1] >= 0 && rank[1] < 3);
    CHECK(rank[2] >= 0 && rank[2] < 3);
    PASS();
}

int main(void) {
    printf("=== test_economic_dispatch ===\n");
    test_incremental_cost();
    test_feasibility();
    test_simple_dispatch();
    test_lambda_iteration();
    test_loss_coefficients();
    test_merit_order();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}