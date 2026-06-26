/**
 * ex_ieee9bus_powerflow.c
 *
 * IEEE 9-bus system power flow demonstration.
 * Builds a simplified 3-machine 9-bus system and computes
 * Ybus and power mismatches to verify the power flow model.
 *
 * This corresponds to the classic Western System Coordinating
 * Council (WSCC) 9-bus test case.
 */

#include "power_system_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== IEEE 9-Bus Power Flow Model ===\n\n");

    /* Create the system on a 100 MVA base */
    PowerSystem *ps = power_system_create(100.0);

    /* 9 buses: 1 slack, 3 PV (buses 2,3,7), 5 PQ */
    ps_add_bus(ps, BUS_SLACK, 1.04, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PV, 1.025, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PV, 1.025, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 90.0, 30.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PV, 1.025, 0.0, 100.0, 35.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    ps_add_bus(ps, BUS_PQ, 1.0, 0.0, 125.0, 50.0, 0.0, 0.0);

    /* 9 branches (simplified - actual IEEE 9-bus line data) */
    ps_add_branch(ps, 4, 5, 0.010, 0.085, 0.176, 1.0, 0.0);
    ps_add_branch(ps, 4, 6, 0.017, 0.092, 0.158, 1.0, 0.0);
    ps_add_branch(ps, 5, 7, 0.032, 0.161, 0.306, 1.0, 0.0);
    ps_add_branch(ps, 6, 9, 0.039, 0.170, 0.358, 1.0, 0.0);
    ps_add_branch(ps, 7, 8, 0.0085, 0.072, 0.149, 1.0, 0.0);
    ps_add_branch(ps, 8, 9, 0.0119, 0.1008, 0.209, 1.0, 0.0);
    /* Transformer branches (simplified as lines with tap ratio) */
    ps_add_branch(ps, 1, 4, 0.0, 0.0576, 0.0, 1.0, 0.0);
    ps_add_branch(ps, 2, 7, 0.0, 0.0625, 0.0, 1.0, 0.0);
    ps_add_branch(ps, 3, 9, 0.0, 0.0586, 0.0, 1.0, 0.0);

    /* 3 generators */
    ps_add_generator(ps, 1, 10.0, 250.0, -100.0, 100.0,
                     0.01, 5.0, 100.0, 100.0, 100.0);
    ps_add_generator(ps, 2, 10.0, 300.0, -100.0, 100.0,
                     0.01, 1.2, 50.0, 100.0, 100.0);
    ps_add_generator(ps, 3, 10.0, 270.0, -100.0, 100.0,
                     0.01, 1.0, 50.0, 100.0, 100.0);

    /* Set generator outputs */
    ps_set_gen_output(ps, 0, 72.0);
    ps_set_gen_output(ps, 1, 163.0);
    ps_set_gen_output(ps, 2, 85.0);

    printf("System summary:\n");
    printf("  Buses:       %d (slack=1, PV=3, PQ=5)\n", ps->nb);
    printf("  Branches:    %d\n", ps->nbr);
    printf("  Generators:  %d\n", ps->ng);
    printf("  Base MVA:    %.0f\n", ps->base_mva);

    ComplexPower load = ps_total_load(ps);
    printf("  Total load:  %.1f MW + j %.1f MVAr\n", load.P, load.Q);

    double cap = ps_total_gen_capacity(ps);
    printf("  Gen capacity: %.0f MW\n", cap);

    /* Validate */
    int valid = ps_validate(ps);
    printf("  Validation:  %s\n", (valid == 0) ? "PASSED" : "FAILED");

    /* Build and display Ybus */
    YbusMatrix *ym = ybus_allocate(ps->nb);
    ybus_build(ps, ym);

    printf("\nYbus matrix (non-zero entries):\n");
    ybus_print(ym);

    /* Compute power mismatches at flat start */
    printf("\nPower mismatches at flat start (V=1.0, theta=0.0):\n");
    double V[9], theta[9];
    double P_sched[9], Q_sched[9];
    ps_extract_voltages(ps, V);
    ps_extract_angles(ps, theta);
    ps_build_P_scheduled(ps, P_sched);
    ps_build_Q_scheduled(ps, Q_sched);

    double max_mismatch = 0.0;
    for (int i = 0; i < ps->nb; i++) {
        double dP = ps_mismatch_P(ym, V, theta, i, P_sched[i]);
        double dQ = ps_mismatch_Q(ym, V, theta, i, Q_sched[i]);
        if (fabs(dP) > max_mismatch) max_mismatch = fabs(dP);
        if (fabs(dQ) > max_mismatch) max_mismatch = fabs(dQ);
        if (fabs(dP) > 1.0 || fabs(dQ) > 1.0) {
            printf("  Bus %d: Delta_P = % 8.3f, Delta_Q = % 8.3f\n",
                   i+1, dP, dQ);
        }
    }
    printf("  Max mismatch: %.3f\n", max_mismatch);
    printf("  (Non-zero mismatches are expected at flat start --\n");
    printf("   Newton-Raphson iteration would resolve them)\n");

    ybus_free(ym);
    power_system_free(ps);

    printf("\n=== IEEE 9-Bus Demo Complete ===\n");
    return 0;
}