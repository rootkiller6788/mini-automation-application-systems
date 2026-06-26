/**
 * ex_economic_dispatch.c
 *
 * Economic Dispatch demonstration with 5 generators.
 * Shows optimal allocation of generation to minimize cost
 * while meeting 500 MW demand.
 */

#include "economic_dispatch.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Economic Dispatch Demo (5 Generators, 500 MW) ===\n\n");

    /* Define 5 generators with different cost characteristics */
    GeneratorEcon gens[5] = {
        {1, 0.004, 5.0, 800.0, 50.0, 200.0, 1},   /* Coal, efficient */
        {2, 0.006, 4.0, 600.0, 30.0, 150.0, 1},   /* Coal */
        {3, 0.010, 3.0, 400.0, 20.0, 100.0, 1},   /* Gas CCGT */
        {4, 0.015, 7.0, 300.0, 10.0, 80.0, 1},    /* Gas peaker */
        {5, 0.020, 8.0, 200.0, 5.0, 50.0, 1}      /* Oil peaker */
    };

    printf("Generator cost characteristics:\n");
    printf("  ID  Type       a($/MW^2)  b($/MW)  c($/h)  Pmin  Pmax\n");
    printf("  --- ---------- ---------- -------- ------- ----- -----\n");
    for (int i = 0; i < 5; i++) {
        printf("  %d   %-10s %10.4f %8.2f %7.0f %5.0f %5.0f\n",
               gens[i].id,
               (i==0)?"Coal(base)":(i==1)?"Coal":(i==2)?"Gas CCGT":
               (i==3)?"Gas peaker":"Oil peaker",
               gens[i].a, gens[i].b, gens[i].c,
               gens[i].P_min, gens[i].P_max);
    }

    /* Merit order */
    int rank[5];
    ed_merit_order(gens, 5, rank);
    printf("\nMerit order (cheapest first): ");
    for (int i = 0; i < 5; i++) printf("%d ", rank[i]+1);
    printf("\n");

    /* Solve dispatch for 500 MW */
    printf("\nSolving dispatch for 500 MW...\n");
    EDResult *res = ed_simple_dispatch(gens, 5, 500.0, 1e-6, 200);

    if (res && res->converged) {
        printf("\nDispatch Results:\n");
        printf("  Lambda (system marginal cost): $%.2f /MWh\n", res->lambda);
        printf("  Total generation cost:        $%.2f /h\n", res->total_cost);
        printf("\n  Generator  Output (MW)  Cost ($/h)  IC ($/MWh)\n");
        printf("  ---------  -----------  ----------  ----------\n");
        double total_P = 0.0;
        for (int i = 0; i < 5; i++) {
            double cost = ed_unit_cost(&gens[i], res->dispatch[i]);
            double ic = ed_incremental_cost(&gens[i], res->dispatch[i]);
            printf("  %-9d  %11.2f  %10.2f  %10.2f\n",
                   gens[i].id, res->dispatch[i], cost, ic);
            total_P += res->dispatch[i];
        }
        printf("  ---------  -----------\n");
        printf("  TOTAL      %11.2f MW\n", total_P);
        printf("  Demand     %11.2f MW\n", 500.0);
        printf("  Mismatch   %11.4f MW\n", total_P - 500.0);
    }

    /* Now with losses */
    printf("\n\nWith transmission losses (5%% estimated):\n");
    BLossCoeff *bl = ed_bloss_allocate(5);
    /* Simple diagonal B matrix (5% losses at full load) */
    ed_bloss_set_B(bl, 0, 0, 0.0002);
    ed_bloss_set_B(bl, 1, 1, 0.0003);
    ed_bloss_set_B(bl, 2, 2, 0.0005);
    ed_bloss_set_B(bl, 3, 3, 0.0008);
    ed_bloss_set_B(bl, 4, 4, 0.0010);

    EDConfig cfg = {1e-6, 200, 1, 500.0};
    EDResult *res2 = ed_lambda_iteration(gens, 5, &cfg, bl);
    if (res2 && res2->converged) {
        printf("  Lambda:      $%.2f /MWh\n", res2->lambda);
        printf("  Total cost:  $%.2f /h\n", res2->total_cost);
        printf("  P_loss:      %.2f MW\n", res2->P_loss);
        printf("  Gen total:   %.2f MW\n", 
               res2->dispatch[0]+res2->dispatch[1]+res2->dispatch[2]+
               res2->dispatch[3]+res2->dispatch[4]);
    }

    ed_result_free(res);
    ed_result_free(res2);
    ed_bloss_free(bl);
    printf("\n=== Economic Dispatch Demo Complete ===\n");
    return 0;
}