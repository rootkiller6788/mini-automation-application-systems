/**
 * ex_agc_twoarea.c
 *
 * Two-area AGC simulation demonstrating primary and secondary
 * frequency regulation in an interconnected power system.
 *
 * Models the classic Kundur two-area system with a load disturbance
 * in Area 1 and shows how AGC restores frequency and tie-line flows.
 */

#include "agc_controller.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Two-Area AGC Simulation ===\n\n");

    /* Create 2-area system at 60 Hz nominal */
    AGCSystem *sys = agc_system_create(2, 60.0);
    sys->tie_line_K_s = 5.0;  /* Synchronizing coefficient */

    /* Area 1: larger, more inertia */
    agc_area_init(&sys->areas[0], -15.0, 0.04, 8.0, 1.2, 100.0);
    agc_controller_init(&sys->controllers[0], 0.5, 0.2, 0.1, 0.5, -100.0, 100.0);

    /* Area 2: smaller */
    agc_area_init(&sys->areas[1], -10.0, 0.05, 5.0, 1.0, -100.0);
    agc_controller_init(&sys->controllers[1], 0.5, 0.2, 0.1, 0.5, -100.0, 100.0);

    /* Apply a 50 MW load increase in Area 1 at t=0 */
    sys->areas[0].delta_P_L = 50.0;

    printf("Initial state:\n");
    printf("  Area 1: f=%.2f Hz, P_tie=%.1f MW, ACE=%.2f\n",
           sys->f_nominal + sys->areas[0].delta_f,
           sys->areas[0].P_tie_actual, sys->areas[0].ACE);
    printf("  Area 2: f=%.2f Hz, P_tie=%.1f MW, ACE=%.2f\n",
           sys->f_nominal + sys->areas[1].delta_f,
           sys->areas[1].P_tie_actual, sys->areas[1].ACE);

    /* Compute steady-state deviation from primary response only */
    double df_ss = agc_steady_state_freq_deviation(50.0, 1.2, 0.04);
    printf("  Steady-state freq deviation (primary only): %.3f Hz\n", df_ss);
    printf("  This = %f Hz -- AGC is needed to restore frequency!\n",
           60.0 + df_ss);

    /* Run AGC simulation for 100 steps */
    printf("\nSimulating AGC for 100 steps (10 seconds)...\n");
    agc_system_simulate(sys, 100);

    printf("\nAfter AGC action:\n");
    printf("  Area 1: f=%.4f Hz, P_tie=%.2f MW, ACE=%.4f\n",
           sys->f_nominal + sys->areas[0].delta_f,
           sys->areas[0].P_tie_actual, sys->areas[0].ACE);
    printf("  Area 2: f=%.4f Hz, P_tie=%.2f MW, ACE=%.4f\n",
           sys->f_nominal + sys->areas[1].delta_f,
           sys->areas[1].P_tie_actual, sys->areas[1].ACE);

    /* AGC restores frequency toward nominal and corrects tie-line flow */
    printf("\nNote: AGC action brings frequency closer to nominal (60 Hz)\n");
    printf("and corrects tie-line deviation toward scheduled values.\n");

    agc_system_free(sys);
    printf("\n=== AGC Simulation Complete ===\n");
    return 0;
}