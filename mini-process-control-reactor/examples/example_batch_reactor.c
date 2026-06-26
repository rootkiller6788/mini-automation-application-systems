/**
 * @file example_batch_reactor.c
 * @brief Example: Batch reactor with optimal temperature profile
 *
 * Simulates a batch reactor producing pharmaceutical intermediate.
 * Compares isothermal vs. temperature-programmed operation.
 *
 * Build: gcc -I../include example_batch_reactor.c ../src/reactor_model.c ../src/process_utils.c -lm -o example_batch
 */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../include/reactor_model.h"
#include "../include/process_utils.h"

int main(void) {
    printf("=== Example: Batch Reactor Optimal Temperature Profile ===\n\n");
    printf("Reaction: A -> B (desired) -> C (undesired)\n");
    printf("Strategy: Start hot (fast kinetics), cool down (improve selectivity)\n\n");

    /* Set up batch reactor */
    batch_state_t batch;
    memset(&batch, 0, sizeof(batch));
    batch.volume = 0.5; /* 500 L pilot plant */
    batch.n_species = 3;
    batch.temperature = 350.0;
    batch.jacket_temp = 340.0;
    batch.heat_transfer_ua = 2000.0;
    batch.total_batch_time = 3600.0; /* 1 hour */
    batch.concentrations[0] = 2000.0; /* A: mol/m^3 */
    batch.concentrations[1] = 0.0;    /* B */
    batch.concentrations[2] = 0.0;    /* C */

    /* Reaction 1: A -> B (desired, high Ea) */
    reaction_t rxn1;
    memset(&rxn1, 0, sizeof(rxn1));
    rxn1.order = REACTION_FIRST_ORDER;
    rxn1.pre_exponential = 1e12;
    rxn1.activation_energy = 80.0;
    rxn1.heat_of_reaction = -30.0;
    rxn1.stoichiometry[0] = -1.0;
    rxn1.stoichiometry[1] = 1.0;
    rxn1.n_reactants = 1;
    rxn1.n_products = 1;

    /* Reaction 2: B -> C (undesired, low Ea) */
    reaction_t rxn2;
    memset(&rxn2, 0, sizeof(rxn2));
    rxn2.order = REACTION_FIRST_ORDER;
    rxn2.pre_exponential = 1e8;
    rxn2.activation_energy = 40.0;
    rxn2.heat_of_reaction = -10.0;
    rxn2.stoichiometry[1] = -1.0;
    rxn2.stoichiometry[2] = 1.0;
    rxn2.n_reactants = 1;
    rxn2.n_products = 1;

    reaction_t reactions[2] = {rxn1, rxn2};
    thermo_props_t props = {1050.0, 3800.0, 0.55, 0.002, 8e-10, 13.8, 2380.0};

    /* Part A: Isothermal at 350K */
    printf("--- Part A: Isothermal Operation (350K) ---\n");
    batch_state_t batch_iso = batch;
    batch_iso.jacket_temp = 350.0;
    double dt = 5.0;
    int n_steps = (int)(batch.total_batch_time / dt);
    printf("Time(min)\tT(K)\t[A]\t[B]\t[C]\tYield%%\n");

    for (int k = 0; k < n_steps; k++) {
        batch_rk4_step(&batch_iso, reactions, 2, &props, dt);
        if (k % 72 == 0) { /* Every 6 minutes */
            double X = (batch.concentrations[0] > 0) ?
                       1.0 - batch_iso.concentrations[0] / batch.concentrations[0] : 0;
            printf("%.1f\t\t%.1f\t%.0f\t%.0f\t%.0f\t%.1f\n",
                   batch_iso.current_time/60.0, batch_iso.temperature,
                   batch_iso.concentrations[0], batch_iso.concentrations[1],
                   batch_iso.concentrations[2], X*100.0);
        }
    }
    printf("Final B (isothermal): %.0f mol/m^3\n\n", batch_iso.concentrations[1]);

    /* Part B: Temperature-programmed (linear ramp down from 370 to 330K) */
    printf("--- Part B: Temperature-Programmed (370K -> 330K) ---\n");
    batch_state_t batch_tp = batch;
    batch_tp.temperature = 370.0;
    printf("Time(min)\tT(K)\t[A]\t[B]\t[C]\tYield%%\n");

    for (int k = 0; k < n_steps; k++) {
        /* Linear temperature ramp */
        double frac = batch_tp.current_time / batch.total_batch_time;
        batch_tp.jacket_temp = 370.0 - 40.0 * frac;
        batch_rk4_step(&batch_tp, reactions, 2, &props, dt);
        if (k % 72 == 0) {
            double X = (batch.concentrations[0] > 0) ?
                       1.0 - batch_tp.concentrations[0] / batch.concentrations[0] : 0;
            printf("%.1f\t\t%.1f\t%.0f\t%.0f\t%.0f\t%.1f\n",
                   batch_tp.current_time/60.0, batch_tp.temperature,
                   batch_tp.concentrations[0], batch_tp.concentrations[1],
                   batch_tp.concentrations[2], X*100.0);
        }
    }
    printf("Final B (programmed): %.0f mol/m^3\n\n", batch_tp.concentrations[1]);

    printf("=== Comparison ===\n");
    printf("Isothermal B yield:     %.0f mol/m^3 (%.1f%%)\n",
           batch_iso.concentrations[1],
           100.0 * batch_iso.concentrations[1] / batch.concentrations[0]);
    printf("Programmed B yield:     %.0f mol/m^3 (%.1f%%)\n",
           batch_tp.concentrations[1],
           100.0 * batch_tp.concentrations[1] / batch.concentrations[0]);
    printf("Improvement:            %.1f%%\n",
           100.0 * (batch_tp.concentrations[1] - batch_iso.concentrations[1]) /
           batch_iso.concentrations[1]);
    printf("\nKey insight: High initial T favors fast A->B (high Ea).\n");
    printf("Lower final T suppresses B->C byproduct (lower Ea relative advantage).\n");
    printf("\n[Done] Batch reactor optimization example completed.\n");
    return 0;
}
