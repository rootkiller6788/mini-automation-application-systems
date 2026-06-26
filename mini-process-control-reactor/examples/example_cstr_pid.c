/**
 * @file example_cstr_pid.c
 * @brief Example: PID temperature control of exothermic CSTR
 *
 * Simulates a 1st-order A->B exothermic CSTR under PID control.
 * Demonstrates: reactor simulation, PID tuning, closed-loop response.
 *
 * Build: gcc -I../include example_cstr_pid.c ../src/reactor_model.c ../src/reactor_control.c ../src/process_utils.c -lm -o example_cstr_pid
 */
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/reactor_model.h"
#include "../include/reactor_control.h"

int main(void) {
    printf("=== Example: CSTR PID Temperature Control ===\n\n");
    printf("Reactor: A -> B, 1st-order exothermic\n");
    printf("Control: PID temperature regulation via jacket manipulation\n\n");

    /* Set up reactor */
    cstr_state_t reactor;
    cstr_init_standard(&reactor, 2.0, 0.02); /* 2 m^3, 20 L/s feed */
    reactor.temperature = 320.0; /* Start below desired temp */
    reactor.concentrations[0] = 800.0; /* mol/m^3 of A */
    reactor.coolant_temp = 310.0;

    /* Define reaction: A -> B */
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 5.0e9;
    rxn.activation_energy = 60.0; /* kJ/mol */
    rxn.heat_of_reaction = -45.0; /* kJ/mol exothermic */
    rxn.stoichiometry[0] = -1.0;
    rxn.stoichiometry[1] = 1.0;
    rxn.n_reactants = 1;
    rxn.n_products = 1;

    thermo_props_t props = {1000.0, 4000.0, 0.6, 0.001, 1e-9, 6.7, 1000.0};
    double c_in[2] = {800.0, 0.0};
    double t_in = 300.0;

    /* Tune PID using Ziegler-Nichols */
    printf("Step 1: Open-loop step test for tuning...\n");
    pid_controller_t pid;
    pid_init(&pid, 0, 0, 0, 280.0, 400.0, 0.1);
    /* Estimated FOPDT: K=2.5, tau=50s, theta=5s */
    double Kp = 2.5, tau_p = 50.0, theta_p = 5.0;
    pid_imc_tuning(Kp, tau_p, theta_p, 15.0, &pid);
    printf("  IMC Tuning: Kc=%.3f, Ti=%.3f, Td=%.3f\n",
           pid.kp, pid.kp/pid.ki, pid.kd/pid.kp);

    /* Simulate closed-loop */
    double setpoint = 350.0; /* Target temperature */
    pid.setpoint = setpoint;
    double dt = 0.5;
    int n_steps = 600; /* 300 seconds */

    printf("\nStep 2: Closed-loop simulation (%.1f seconds, dt=%.1f s)...\n",
           n_steps*dt, dt);
    printf("Time(s)\tTemp(K)\tJacket(K)\tSetpoint(K)\n");

    for (int k = 0; k < n_steps; k++) {
        /* Disturbance: increase feed concentration at t=150s */
        if (k == 300) c_in[0] = 1000.0;
        if (k == 450) c_in[0] = 800.0;

        /* PID control */
        double jacket_sp = cstr_temp_control(&pid, reactor.temperature, setpoint);
        reactor.coolant_temp = jacket_sp;

        /* Simulate reactor dynamics */
        cstr_rk4_step(&reactor, c_in, t_in, &rxn, 1, 2, &props, dt);

        if (k % 30 == 0) /* Print every 15 seconds */
            printf("%.1f\t%.2f\t%.2f\t%.2f\n",
                   k*dt, reactor.temperature, reactor.coolant_temp, setpoint);
    }

    /* Final metrics */
    printf("\n=== Final State ===\n");
    printf("Temperature: %.2f K (setpoint: %.2f)\n", reactor.temperature, setpoint);
    printf("Concentration A: %.2f mol/m^3\n", reactor.concentrations[0]);
    printf("Concentration B: %.2f mol/m^3\n", reactor.concentrations[1]);
    printf("Steady-state error: %.4f K\n", fabs(reactor.temperature - setpoint));
    printf("\n[Done] CSTR PID control example completed.\n");
    return 0;
}
