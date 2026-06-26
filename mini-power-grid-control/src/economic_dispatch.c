/**
 * economic_dispatch.c
 *
 * Economic Dispatch (ED) implementation.
 * Solves the optimal generator allocation problem using lambda
 * iteration and bisection. Includes B-coefficient loss formula
 * and incremental cost computation.
 *
 * Every function implements one independent knowledge point
 * from power system economic operation theory.
 *
 * Reference: Wood & Wollenberg, "Power Generation, Operation,
 *   and Control" (3rd ed, 2014), Ch.3-5; Kirchmayer (1958).
 */

#include "economic_dispatch.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * L2: Incremental cost and unit cost
 * ================================================================ */

double ed_incremental_cost(const GeneratorEcon *gen, double P) {
    if (!gen) return 0.0;
    /* IC(P) = dC/dP = 2*a*P + b  ($/MWh) */
    return 2.0 * gen->a * P + gen->b;
}

double ed_unit_cost(const GeneratorEcon *gen, double P) {
    if (!gen) return 0.0;
    /* C(P) = a*P^2 + b*P + c  ($/h) */
    return gen->a * P * P + gen->b * P + gen->c;
}

/* ================================================================
 * L5: Lambda iteration — the core economic dispatch algorithm
 * ================================================================ */

EDResult* ed_lambda_iteration(const GeneratorEcon *gens, int n_gens,
                               const EDConfig *config,
                               const BLossCoeff *losses) {
    if (!gens || n_gens <= 0 || !config) return NULL;

    EDResult *res = (EDResult*)calloc(1, sizeof(EDResult));
    if (!res) return NULL;
    res->n_gens = n_gens;
    res->dispatch = (double*)calloc((size_t)n_gens, sizeof(double));
    if (!res->dispatch) {
        free(res);
        return NULL;
    }

    /* Find min and max incremental cost among all generators */
    double lambda_min = 1e15, lambda_max = -1e15;
    for (int i = 0; i < n_gens; i++) {
        if (!gens[i].online) continue;
        double ic_min = ed_incremental_cost(&gens[i], gens[i].P_min);
        double ic_max = ed_incremental_cost(&gens[i], gens[i].P_max);
        if (ic_min < lambda_min) lambda_min = ic_min;
        if (ic_max > lambda_max) lambda_max = ic_max;
    }
    if (lambda_max <= lambda_min) {
        lambda_max = lambda_min + 100.0;
    }

    /* Bisection on lambda */
    double lambda_lo = lambda_min;
    double lambda_hi = lambda_max;
    res->converged = 0;
    res->feasible = 1;

    for (int iter = 0; iter < config->max_iter; iter++) {
        double lambda = (lambda_lo + lambda_hi) / 2.0;
        double sum_P = 0.0;

        /* Compute dispatch for this lambda */
        for (int i = 0; i < n_gens; i++) {
            if (!gens[i].online) {
                res->dispatch[i] = 0.0;
                continue;
            }
            /* P_i = (lambda - b_i) / (2 * a_i) */
            double P_i;
            if (gens[i].a > 1e-15) {
                P_i = (lambda - gens[i].b) / (2.0 * gens[i].a);
            } else {
                /* Constant incremental cost — dispatch at P_min */
                P_i = gens[i].P_min;
            }
            /* Enforce limits */
            if (P_i < gens[i].P_min) P_i = gens[i].P_min;
            if (P_i > gens[i].P_max) P_i = gens[i].P_max;
            res->dispatch[i] = P_i;
            sum_P += P_i;
        }

        /* Compute transmission losses if included */
        double P_loss = 0.0;
        if (config->include_losses && losses) {
            P_loss = ed_compute_losses(losses, res->dispatch, n_gens);
        }

        double mismatch = sum_P - config->P_demand - P_loss;

        if (fabs(mismatch) < config->tolerance) {
            res->converged = 1;
            res->lambda = lambda;
            res->P_loss = P_loss;
            res->iterations = iter + 1;
            break;
        }

        if (mismatch > 0) {
            lambda_hi = lambda;  /* Too much generation, lower lambda */
        } else {
            lambda_lo = lambda;  /* Too little generation, raise lambda */
        }
    }

    if (!res->converged) {
        res->lambda = (lambda_lo + lambda_hi) / 2.0;
        res->iterations = config->max_iter;
    }

    /* Compute total cost */
    res->total_cost = ed_total_cost(gens, res->dispatch, n_gens);

    /* Feasibility check */
    if (!ed_feasibility_check(gens, n_gens, config->P_demand)) {
        res->feasible = 0;
    }

    return res;
}

EDResult* ed_simple_dispatch(const GeneratorEcon *gens, int n_gens,
                              double P_demand, double tolerance, int max_iter) {
    EDConfig config;
    config.tolerance = tolerance;
    config.max_iter = max_iter;
    config.include_losses = 0;
    config.P_demand = P_demand;
    return ed_lambda_iteration(gens, n_gens, &config, NULL);
}

void ed_result_free(EDResult *res) {
    if (res) {
        free(res->dispatch);
        free(res);
    }
}

/* ================================================================
 * L2: Merit order dispatch
 * ================================================================ */

void ed_merit_order(const GeneratorEcon *gens, int n_gens, int *rank) {
    if (!gens || !rank || n_gens <= 0) return;

    /* Store (incremental_cost_at_Pmin, gen_index) pairs */
    typedef struct { double ic; int idx; } Pair;
    Pair *pairs = (Pair*)malloc((size_t)n_gens * sizeof(Pair));
    if (!pairs) return;

    for (int i = 0; i < n_gens; i++) {
        pairs[i].ic = ed_incremental_cost(&gens[i], gens[i].P_min);
        pairs[i].idx = i;
    }

    /* Sort by incremental cost */
    for (int i = 0; i < n_gens - 1; i++) {
        for (int j = i + 1; j < n_gens; j++) {
            if (pairs[j].ic < pairs[i].ic) {
                Pair tmp = pairs[i];
                pairs[i] = pairs[j];
                pairs[j] = tmp;
            }
        }
    }

    for (int i = 0; i < n_gens; i++) {
        rank[i] = pairs[i].idx;
    }

    free(pairs);
}

int ed_feasibility_check(const GeneratorEcon *gens, int n_gens,
                         double P_demand) {
    if (!gens || n_gens <= 0) return 0;
    double P_min_total = 0.0, P_max_total = 0.0;
    for (int i = 0; i < n_gens; i++) {
        if (!gens[i].online) continue;
        P_min_total += gens[i].P_min;
        P_max_total += gens[i].P_max;
    }
    return (P_demand >= P_min_total && P_demand <= P_max_total) ? 1 : 0;
}

double ed_total_cost(const GeneratorEcon *gens, const double *dispatch,
                     int n_gens) {
    if (!gens || !dispatch) return 0.0;
    double total = 0.0;
    for (int i = 0; i < n_gens; i++) {
        total += ed_unit_cost(&gens[i], dispatch[i]);
    }
    return total;
}

/* ================================================================
 * L3: B-coefficient transmission loss formula
 * ================================================================ */

BLossCoeff* ed_bloss_allocate(int n) {
    if (n <= 0) return NULL;
    BLossCoeff *bl = (BLossCoeff*)calloc(1, sizeof(BLossCoeff));
    if (!bl) return NULL;
    bl->n = n;
    bl->B = (double*)calloc((size_t)n * n, sizeof(double));
    bl->B0 = (double*)calloc((size_t)n, sizeof(double));
    if (!bl->B || !bl->B0) {
        free(bl->B);
        free(bl->B0);
        free(bl);
        return NULL;
    }
    bl->B00 = 0.0;
    return bl;
}

void ed_bloss_free(BLossCoeff *bl) {
    if (bl) {
        free(bl->B);
        free(bl->B0);
        free(bl);
    }
}

double ed_compute_losses(const BLossCoeff *bl, const double *P, int n) {
    if (!bl || !P || n <= 0) return 0.0;
    if (bl->n != n) return 0.0;

    double P_loss = 0.0;
    /* Quadratic term: sum_i sum_j P_i * B_ij * P_j */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            P_loss += P[i] * bl->B[i * n + j] * P[j];
        }
    }
    /* Linear term: sum_i B_0i * P_i */
    for (int i = 0; i < n; i++) {
        P_loss += bl->B0[i] * P[i];
    }
    /* Constant term */
    P_loss += bl->B00;

    return P_loss;
}

double ed_incremental_loss(const BLossCoeff *bl, const double *P,
                           int n, int gen_i) {
    if (!bl || !P || n <= 0 || gen_i < 0 || gen_i >= n) return 0.0;
    /* ITL_i = d(P_loss)/dP_i = 2 * sum_j B_ij * P_j + B_0i */
    double itl = bl->B0[gen_i];
    for (int j = 0; j < n; j++) {
        itl += 2.0 * bl->B[gen_i * n + j] * P[j];
    }
    return itl;
}

double ed_penalty_factor(const BLossCoeff *bl, const double *P,
                         int n, int gen_i) {
    double itl = ed_incremental_loss(bl, P, n, gen_i);
    double denom = 1.0 - itl;
    if (fabs(denom) < 1e-12) return 1e10;  /* Near-infinite penalty */
    return 1.0 / denom;
}

void ed_bloss_set_B(BLossCoeff *bl, int i, int j, double value) {
    if (!bl || i < 0 || i >= bl->n || j < 0 || j >= bl->n) return;
    bl->B[i * bl->n + j] = value;
}

void ed_bloss_set_B0(BLossCoeff *bl, int i, double value) {
    if (!bl || i < 0 || i >= bl->n) return;
    bl->B0[i] = value;
}