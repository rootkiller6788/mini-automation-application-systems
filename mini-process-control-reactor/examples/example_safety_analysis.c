/**
 * @file example_safety_analysis.c
 * @brief Example: Reactor safety analysis and runaway detection
 *
 * L7 Application: Industrial safety analysis for exothermic CSTR.
 * Computes Semenov number, TMRad, and emergency response.
 *
 * Build: gcc -I../include example_safety_analysis.c ../src/reactor_model.c ../src/reactor_safety.c ../src/process_utils.c -lm -o example_safety
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/reactor_model.h"
#include "../include/reactor_safety.h"
#include "../include/reactor_control.h"

int main(void) {
    printf("=== Example: Reactor Safety Analysis ===\n\n");

    /* Define an exothermic reaction: nitro compound synthesis */
    reaction_t rxn;
    memset(&rxn, 0, sizeof(rxn));
    strcpy(rxn.name, "Nitration");
    rxn.order = REACTION_FIRST_ORDER;
    rxn.pre_exponential = 2.0e13;
    rxn.activation_energy = 100.0; /* kJ/mol */
    rxn.heat_of_reaction = -200.0; /* kJ/mol - highly exothermic! */
    rxn.stoichiometry[0] = -1.0;
    rxn.n_reactants = 1;

    thermo_props_t props = {
        .density = 1200.0,          /* kg/m³ */
        .heat_capacity = 2500.0,    /* J/(kg*K) */
        .thermal_conductivity = 0.4,
        .viscosity = 0.005,
        .diffusivity = 1e-9,
        .prandtl_number = 31.25,
        .schmidt_number = 4167.0
    };

    double c0 = 3000.0;  /* mol/m³ */
    double tau = 600.0;  /* 10 min residence time */
    double UA = 15000.0; /* W/K */

    printf("Reaction: %s\n", rxn.name);
    printf("Ea = %.1f kJ/mol, dH = %.1f kJ/mol\n",
           rxn.activation_energy, rxn.heat_of_reaction);
    printf("C0 = %.0f mol/m^3, tau = %.0f s, UA = %.0f W/K\n\n", c0, tau, UA);

    /* 1. Semenov analysis */
    printf("--- Thermal Stability Analysis ---\n");
    double T_feed = 350.0;
    double psi = compute_semenov(&rxn, c0, T_feed, tau, &props);
    printf("Semenov number Psi = %.4f\n", psi);
    printf("Critical Psi (CSTR) = 0.368\n");
    printf("Risk: %s\n\n", (psi > 0.368) ? "HIGH - Thermal runaway possible!"
                                        : "Low - Thermally stable");

    /* 2. Time to maximum rate */
    double T_op = 380.0;
    printf("--- Adiabatic Time-to-Maximum-Rate ---\n");
    double tmr = time_to_maximum_rate(&rxn, c0, T_op, &props);
    printf("At T=%.0fK, TMRad = %.1f s (%.1f min)\n", T_op, tmr, tmr/60.0);
    printf("Assessment: %s\n\n",
           (tmr < 3600) ? "CRITICAL - Less than 1 hour to runaway!"
                        : "Acceptable margin");

    /* 3. Adiabatic temperature rise */
    double dTad = adiabatic_temp_rise(&rxn, c0, &props);
    printf("--- Adiabatic Temperature Rise ---\n");
    printf("dT_ad = %.1f K\n", dTad);
    printf("Max temperature if cooling fails: %.1f K\n\n", T_op + dTad);

    /* 4. Safety limits and runaway assessment */
    printf("--- Runaway Scenario Simulation ---\n");
    safety_limits_t limits;
    memset(&limits, 0, sizeof(limits));
    limits.max_temperature = 420.0;
    limits.max_temperature_rate = 3.0;
    limits.quench_activation_temp = 440.0;
    limits.emergency_shutdown_temp = 460.0;

    reactor_safety_state_t safety;
    safety_state_init(&safety, &limits);

    /* Simulate cooling failure over 5 minutes */
    double T_sim = 380.0;
    double conc_sim = c0;
    double dT_sim = 0.5;
    double dt_sim = 1.0;
    int runaway_detected = 0;

    printf("Time(s)\tTemp(K)\tdT/dt\tLevel\tAction\n");
    for (double t = 0; t < 300.0 && !runaway_detected; t += dt_sim) {
        safety_state_update(&safety, T_sim, dT_sim, 200000, &conc_sim, 1);
        double action = 0;
        cstr_runaway_check(T_sim, dT_sim,
                           limits.max_temperature, limits.max_temperature_rate,
                           &action);
        if (t < 30.0 || (int)t % 30 == 0 || safety.runaway_level >= RUNAWAY_CRITICAL) {
            const char *level_str[] = {"SAFE","WARNING","CRITICAL","INESCAPABLE"};
            printf("%.0f\t%.1f\t%.2f\t%s\t%.0f%%\n",
                   t, T_sim, dT_sim, level_str[safety.runaway_level], action);
        }
        if (safety.runaway_level >= RUNAWAY_CRITICAL) {
            printf("  >>> QUENCH ACTIVATED at t=%.0fs <<<\n", t);
            runaway_detected = 1;
            break;
        }
        /* Simulate accelerating reaction */
        double k = arrhenius_rate(rxn.pre_exponential,
                                  rxn.activation_energy * 1000.0, T_sim);
        dT_sim += 0.02 * dt_sim; /* accelerating temperature rise */
        T_sim += dT_sim * dt_sim;
    }

    /* 5. SIL determination */
    printf("\n--- Safety Integrity Level Assessment ---\n");
    double freq = 1e-2;  /* 1/100 years demand rate */
    double conseq = 1e6; /* severe consequence */
    safety_integrity_level_t sil = required_sil(freq, conseq, 3, 2);
    printf("Demand rate: %.1e/year, Consequence: %.1e\n", freq, conseq);
    printf("Required SIL: %d\n", sil);
    printf("PFD required: %.1e\n", sil_pfd(sil));
    printf("Risk Reduction Factor: %.0f\n\n", sil_rrf(sil));

    printf("=== Safety Analysis Complete ===\n");
    printf("Key findings:\n");
    printf("  1. Semenov number indicates potential thermal hazard\n");
    printf("  2. TMRad < 1 hour requires active cooling redundancy\n");
    printf("  3. SIL assessment guides SIS design per IEC 61511\n");
    printf("  4. Emergency quench system should be SIL-rated\n");
    printf("\n[Done] Reactor safety analysis example completed.\n");
    return 0;
}
