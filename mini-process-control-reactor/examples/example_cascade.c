/**
 * @file example_cascade.c
 * @brief Example: Cascade temperature control of CSTR
 *
 * Inner loop: jacket temperature control (fast)
 * Outer loop: reactor temperature control (slow)
 * Demonstrates cascade control benefits for disturbance rejection.
 *
 * Build: gcc -I../include example_cascade.c ../src/reactor_model.c ../src/reactor_control.c ../src/process_utils.c -lm -o example_cascade
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/reactor_model.h"
#include "../include/reactor_control.h"

int main(void) {
    printf("=== Example: CSTR Cascade Temperature Control ===\n\n");
    printf("Architecture:\n");
    printf("  Outer loop (Master): Reactor T -> Jacket T setpoint\n");
    printf("  Inner loop (Slave):  Jacket T -> Coolant valve position\n\n");

    /* Set up reactor */
    cstr_state_t reactor;
    cstr_init_standard(&reactor, 2.0, 0.015);
    reactor.temperature = 330.0;
    reactor.concentrations[0] = 1000.0;
    reactor.coolant_temp = 320.0;

    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 1e10;
    rxn.activation_energy = 65.0;
    rxn.heat_of_reaction = -50.0;
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    rxn.n_reactants = 1;
    rxn.n_products = 1;

    thermo_props_t props = {1000.0, 4200.0, 0.6, 0.001, 1e-9, 7.0, 1000.0};
    double c_in[2] = {1000.0, 0.0};
    double t_in = 300.0;

    /* Set up cascade controller */
    cstr_cascade_t cascade;
    /* Primary (T_reactor): slower, smaller gain */
    /* Secondary (T_jacket): faster, larger gain */
    cstr_cascade_init(&cascade, 360.0,
                       1.5, 0.03, 0.0,    /* Primary PID */
                       3.0, 0.2, 0.0,     /* Secondary PID */
                       0.2);

    double dt = 0.2;
    int n_steps = 1000; /* 200 seconds */
    double setpoint = 360.0;

    printf("Time(s)\tT_reactor\tT_jacket\tValve%%\tSetpoint\n");
    printf("-------\t---------\t--------\t------\t---------\n");

    for (int k = 0; k < n_steps; k++) {
        /* Coolant supply temperature disturbance at t=100s */
        double coolant_supply = 290.0;
        if (k > 500 && k < 700) coolant_supply = 305.0; /* warm coolant disturbance */

        /* Cascade control */
        cascade.cascade.primary_setpoint = setpoint;
        double valve = cstr_cascade_update(&cascade, reactor.temperature,
                                           reactor.coolant_temp);
        /* Valve position maps to jacket temperature: 0%->290K, 100%->370K */
        reactor.coolant_temp = coolant_supply + valve * (370.0 - 290.0) / 100.0;
        if (reactor.coolant_temp < 280.0) reactor.coolant_temp = 280.0;
        if (reactor.coolant_temp > 380.0) reactor.coolant_temp = 380.0;

        cstr_rk4_step(&reactor, c_in, t_in, &rxn, 1, 2, &props, dt);

        if (k % 40 == 0)
            printf("%.1f\t%.2f\t\t%.2f\t\t%.1f\t%.1f\n",
                   k*dt, reactor.temperature, reactor.coolant_temp, valve, setpoint);
    }

    printf("\n=== Final State ===\n");
    printf("Reactor Temperature: %.2f K (setpoint: %.1f)\n",
           reactor.temperature, setpoint);
    printf("Jacket Temperature: %.2f K\n", reactor.coolant_temp);
    printf("Conversion: %.1f%%\n",
           100.0 * (800.0 - reactor.concentrations[0]) / 800.0);
    printf("\nNote: Cascade control rejects coolant supply disturbance\n");
    printf("      faster than single-loop PID.\n");
    printf("\n[Done] Cascade control example completed.\n");
    return 0;
}
