/**
 * test_power_system_model.c
 * Tests for power system model creation, Ybus construction,
 * power mismatch computation, and system validation.
 */

#include "power_system_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define EPS 1e-8

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST %s: ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED - %s\n", msg); } while(0)
#define CHECK(cond) do { if (!(cond)) { FAIL(#cond); return; } } while(0)

static void test_create_free(void) {
    TEST("create/free");
    PowerSystem *ps = power_system_create(100.0);
    CHECK(ps != NULL);
    CHECK(ps->base_mva == 100.0);
    CHECK(ps->nb == 0);
    CHECK(ps->nbr == 0);
    CHECK(ps->ng == 0);
    power_system_free(ps);
    PASS();
}

static void test_add_bus(void) {
    TEST("add_bus");
    PowerSystem *ps = power_system_create(100.0);
    int idx = ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    CHECK(idx == 0);
    idx = ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    CHECK(idx == 1);
    idx = ps_add_bus(ps, BUS_PV, 1.02, 0.0, 30.0, 10.0, 0.0, 0.0);
    CHECK(idx == 2);
    CHECK(ps->nb == 3);
    power_system_free(ps);
    PASS();
}

static void test_add_branch(void) {
    TEST("add_branch");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    int idx = ps_add_branch(ps, 1, 2, 0.01, 0.1, 0.02, 1.0, 0.0);
    CHECK(idx == 0);
    CHECK(ps->nbr == 1);
    /* Invalid branch (same bus) */
    idx = ps_add_branch(ps, 1, 1, 0.01, 0.1, 0.0, 1.0, 0.0);
    CHECK(idx == -1);
    power_system_free(ps);
    PASS();
}

static void test_add_generator(void) {
    TEST("add_generator");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PV, 1.02, 0.0, 0.0, 0.0, 0.0, 0.0);
    int idx = ps_add_generator(ps, 2, 10.0, 100.0, -50.0, 50.0,
                                0.01, 2.0, 100.0, 50.0, 50.0);
    CHECK(idx == 0);
    CHECK(ps->ng == 1);
    CHECK(ps->generators[0].bus_id == 2);
    CHECK(ps->generators[0].P_min == 10.0);
    CHECK(ps->generators[0].P_max == 100.0);
    power_system_free(ps);
    PASS();
}

static void test_ybus_build(void) {
    TEST("ybus_build");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    ps_add_branch(ps, 1, 2, 0.01, 0.1, 0.0, 1.0, 0.0);

    YbusMatrix *ym = ybus_allocate(ps->nb);
    CHECK(ym != NULL);
    CHECK(ym->n == 2);

    int rc = ybus_build(ps, ym);
    CHECK(rc == 0);

    /* Check that Ybus has non-zero entries */
    double y11_G = ym->G[0 * 2 + 0];
    double y11_B = ym->B[0 * 2 + 0];
    CHECK(fabs(y11_G) > EPS);  /* Should have non-zero self admittance */
    CHECK(fabs(y11_B) > EPS);

    /* Mutual terms are non-zero (negative of series admittance) */
    double y12_G = ym->G[0 * 2 + 1];
    CHECK(fabs(y12_G) > EPS);

    ybus_free(ym);
    power_system_free(ps);
    PASS();
}

static void test_power_mismatch(void) {
    TEST("power_mismatch");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    ps_add_branch(ps, 1, 2, 0.01, 0.1, 0.0, 1.0, 0.0);

    YbusMatrix *ym = ybus_allocate(ps->nb);
    ybus_build(ps, ym);

    double V[2] = {1.0, 1.0};
    double theta[2] = {0.0, 0.0};

    /* At flat start (V=[1,1], theta=[0,0]):
     * P_calc = 0 for a lossless-like system at flat voltage
     * So Delta_P = P_sched - 0 = -50.0
     * We check dP is reasonably close to that value. */
    double dP = ps_mismatch_P(ym, V, theta, 1, -50.0);
    double dQ = ps_mismatch_Q(ym, V, theta, 1, -20.0);

    /* At flat start, calculated P/Q are near zero, so mismatch is the schedule value */
    CHECK(fabs(dP - (-50.0)) < 5.0);
    CHECK(fabs(dQ - (-20.0)) < 5.0);

    ybus_free(ym);
    power_system_free(ps);
    PASS();
}

static void test_validate(void) {
    TEST("validate");
    PowerSystem *ps = power_system_create(100.0);
    /* Empty system should fail validation */
    int rc = ps_validate(ps);
    CHECK(rc != 0);

    /* Add slack bus */
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    /* Single bus without load should still fail */
    rc = ps_validate(ps);
    CHECK(rc != 0);

    /* Add second bus */
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    rc = ps_validate(ps);
    CHECK(rc == 0);

    power_system_free(ps);
    PASS();
}

static void test_net_injection(void) {
    TEST("net_injection");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    ps_add_generator(ps, 1, 10.0, 100.0, -50.0, 50.0,
                     0.01, 2.0, 100.0, 50.0, 50.0);

    /* Set generator output */
    ps_set_gen_output(ps, 0, 80.0);

    /* Bus 1: gen at 80 MW, no load => net injection = 80 MW */
    ComplexPower cp1 = ps_bus_net_injection(ps, 0);
    CHECK(fabs(cp1.P - 80.0) < EPS);
    CHECK(fabs(cp1.Q - 0.0) < EPS);

    /* Bus 2: no gen, load 50 MW => net injection = -50 MW */
    ComplexPower cp2 = ps_bus_net_injection(ps, 1);
    CHECK(fabs(cp2.P - (-50.0)) < EPS);
    CHECK(fabs(cp2.Q - (-20.0)) < EPS);

    /* Total load */
    ComplexPower tl = ps_total_load(ps);
    CHECK(fabs(tl.P - 50.0) < EPS);
    CHECK(fabs(tl.Q - 20.0) < EPS);

    power_system_free(ps);
    PASS();
}

static void test_find_functions(void) {
    TEST("find_bus/generator");
    PowerSystem *ps = power_system_create(100.0);
    ps_add_bus(ps, BUS_SLACK, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 50.0, 20.0, 0.0, 0.0);
    ps_add_generator(ps, 1, 10.0, 100.0, -50.0, 50.0,
                     0.01, 2.0, 100.0, 50.0, 50.0);

    CHECK(ps_find_bus(ps, 1) == 0);
    CHECK(ps_find_bus(ps, 2) == 1);
    CHECK(ps_find_bus(ps, 99) == -1);
    CHECK(ps_find_generator(ps, 1) == 0);
    CHECK(ps_find_generator(ps, 2) == -1);

    power_system_free(ps);
    PASS();
}

int main(void) {
    printf("=== test_power_system_model ===\n");
    test_create_free();
    test_add_bus();
    test_add_branch();
    test_add_generator();
    test_ybus_build();
    test_power_mismatch();
    test_validate();
    test_net_injection();
    test_find_functions();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}