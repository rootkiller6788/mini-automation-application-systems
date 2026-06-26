#include "smart_grid.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define EPS 1e-6

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST %s: ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED - %s\n", m); } while(0)
#define CHECK(c) do { if (!(c)) { FAIL(#c); return; } } while(0)

static void test_solar_power(void) {
    TEST("solar power");
    double P = sg_solar_power(1000.0, 2.0, 0.2, 25.0, -0.004);
    /* P = 1000*2*0.2*(1 - 0.004*0) = 400 W */
    CHECK(fabs(P - 400.0) < EPS);
    PASS();
}

static void test_wind_power(void) {
    TEST("wind power");
    double rho = 1.225;
    double A = 3.14159 * 25.0;  /* R=5m */
    double P = sg_wind_power(10.0, rho, A, 0.4);
    CHECK(P > 0.0);
    PASS();
}

static void test_battery_soc(void) {
    TEST("battery SOC");
    double soc = sg_battery_soc_update(0.5, 100.0, 1.0, 1000.0, 0.9);
    /* charging: delta_soc = 100*1*0.9/1000 = 0.09, new_soc = 0.59 */
    CHECK(fabs(soc - 0.59) < EPS);
    PASS();
}

static void test_battery_soc_discharge(void) {
    TEST("battery SOC discharge");
    double soc = sg_battery_soc_update(0.5, -100.0, 1.0, 1000.0, 0.9);
    /* discharging: delta_soc = -100*1/0.9/1000 = -0.111..., new_soc = 0.389 */
    CHECK(soc < 0.5);
    PASS();
}

static void test_islanding_rocof(void) {
    TEST("islanding ROCOF");
    CHECK(sg_islanding_detect_rocof(1.5, 0.5) == 1);
    CHECK(sg_islanding_detect_rocof(0.1, 0.5) == 0);
    PASS();
}

static void test_frequency_droop(void) {
    TEST("frequency droop");
    double dP = sg_frequency_droop(59.9, 60.0, -10.0);
    CHECK(dP > 0.0);
    PASS();
}

static void test_demand_response(void) {
    TEST("demand response");
    double curt = sg_demand_response_curtailment(100.0, 0.15, 0.10, -0.3);
    CHECK(curt >= 0.0);
    CHECK(curt <= 100.0);
    PASS();
}

static void test_lcoe(void) {
    TEST("LCOE");
    double lcoe = sg_lcoe(2000000.0, 50000.0, 1000.0, 0.25, 0.05, 20);
    CHECK(lcoe > 0.0);
    CHECK(lcoe < 1.0);
    PASS();
}

int main(void) {
    printf("=== test_smart_grid ===\n");
    test_solar_power();
    test_wind_power();
    test_battery_soc();
    test_battery_soc_discharge();
    test_islanding_rocof();
    test_frequency_droop();
    test_demand_response();
    test_lcoe();
    printf("\nResults: %d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}