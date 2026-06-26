/**
 * economic_dispatch.h
 *
 * Economic Dispatch (ED) and Optimal Power Flow foundations.
 * Determines the optimal allocation of generation among committed
 * units to minimize total fuel cost while satisfying load demand
 * and operating constraints.
 *
 * Knowledge coverage:
 *   L1: GeneratorEcon, EDResult, EDSolution structs
 *   L2: Incremental cost, equal lambda principle, merit order
 *   L3: Quadratic programming, Lagrangian multipliers, KKT conditions
 *   L4: Equal incremental cost criterion (marginal cost equality)
 *   L5: Lambda iteration, bisection methods, B-coefficient loss formula
 *   L6: IEEE 6-generator system ED benchmark
 *   L7: Real-time economic dispatch for smart grids
 *
 * Reference: Wood & Wollenberg, "Power Generation, Operation,
 *   and Control" (3rd ed, 2014), Ch.3-5; Kirchmayer, "Economic
 *   Operation of Power Systems" (1958).
 */

#ifndef ECONOMIC_DISPATCH_H
#define ECONOMIC_DISPATCH_H

#ifdef __cplusplus
extern "C" {
#endif

#define ED_MAX_GENERATORS  100

/** Quadratic cost function: C_i(P_i) = a_i*P_i^2 + b_i*P_i + c_i ($/h) */
typedef struct {
    int     id;
    double  a;         /**< quadratic coefficient ($/MW^2/h) */
    double  b;         /**< linear coefficient ($/MW/h) */
    double  c;         /**< constant term ($/h) */
    double  P_min;     /**< minimum output (MW) */
    double  P_max;     /**< maximum output (MW) */
    int     online;    /**< 1 = committed/online, 0 = offline */
} GeneratorEcon;

/** Result of an economic dispatch computation */
typedef struct {
    int     n_gens;          /**< number of generators */
    double *dispatch;        /**< optimal dispatch P_i* (MW), size n_gens */
    double  total_cost;      /**< total generation cost ($/h) */
    double  lambda;          /**< system incremental cost ($/MWh) at optimum */
    double  P_loss;          /**< total transmission losses (MW) */
    int     iterations;      /**< iterations used */
    int     converged;       /**< 1 = converged to tolerance */
    int     feasible;        /**< 1 = all constraints satisfied */
} EDResult;

/** Configuration for economic dispatch solver */
typedef struct {
    double  tolerance;       /**< convergence tolerance on lambda */
    int     max_iter;        /**< maximum iterations */
    int     include_losses;  /**< 1 = include transmission loss model */
    double  P_demand;        /**< total load demand (MW) */
} EDConfig;

/** B-coefficient loss formula: P_loss = sum_i sum_j P_i*B_ij*P_j + sum_i B_0i*P_i + B_00 */
typedef struct {
    int     n;              /**< number of generators */
    double *B;              /**< quadratic loss coefficients B_ij, size n*n */
    double *B0;             /**< linear loss coefficients B_0i, size n */
    double  B00;            /**< constant loss term B_00 (MW) */
} BLossCoeff;

/* ---- L2: Incremental cost ---- */

/**
 * Compute the incremental cost (derivative of cost function) at power P.
 * IC_i(P) = dC_i/dP = 2*a_i*P + b_i  ($/MWh).
 * Complexity: O(1).
 */
double ed_incremental_cost(const GeneratorEcon *gen, double P);

/**
 * Compute total cost at a given dispatch level.
 * C_i(P) = a_i*P^2 + b_i*P + c_i  ($/h).
 * Complexity: O(1).
 */
double ed_unit_cost(const GeneratorEcon *gen, double P);

/* ---- L5: Lambda iteration algorithm ---- */

/**
 * Solve economic dispatch using lambda iteration.
 *
 * Algorithm:
 *   1. Initialize lambda between min and max incremental costs
 *   2. For each gen: P_i(lambda) = max(P_min, min(P_max, (lambda-b_i)/(2*a_i)))
 *   3. Check sum(P_i) vs P_demand + P_loss
 *   4. Adjust lambda up/down via bisection
 *   5. Repeat until |sum(P_i) - P_demand - P_loss| < tolerance
 *
 * Complexity: O(n_gens * iterations).
 * Returns EDResult with convergence status.
 */
EDResult* ed_lambda_iteration(const GeneratorEcon *gens, int n_gens,
                               const EDConfig *config,
                               const BLossCoeff *losses);

/**
 * Simplified economic dispatch without transmission losses.
 * P_loss = 0, so sum(P_i) = P_demand.
 * Complexity: O(n_gens * iterations).
 */
EDResult* ed_simple_dispatch(const GeneratorEcon *gens, int n_gens,
                              double P_demand, double tolerance, int max_iter);

/** Free an EDResult. O(1). */
void ed_result_free(EDResult *res);

/* ---- L2: Merit order and feasibility ---- */

/**
 * Rank generators by incremental cost at their P_min.
 * Fills rank[] with generator indices sorted from cheapest to most expensive.
 * Complexity: O(n_gens * log(n_gens)).
 */
void ed_merit_order(const GeneratorEcon *gens, int n_gens, int *rank);

/**
 * Check if the demand can be met by the committed generators.
 * Returns 1 if feasible (sum P_min <= P_demand <= sum P_max), 0 otherwise.
 * Complexity: O(n_gens).
 */
int ed_feasibility_check(const GeneratorEcon *gens, int n_gens,
                         double P_demand);

/**
 * Compute total generation cost for a given dispatch vector.
 * Complexity: O(n_gens).
 */
double ed_total_cost(const GeneratorEcon *gens, const double *dispatch,
                     int n_gens);

/* ---- L3: Transmission loss model ---- */

/**
 * Allocate B-loss coefficients for a system of n generators.
 * Complexity: O(n^2).
 */
BLossCoeff* ed_bloss_allocate(int n);

/** Free B-loss coefficients. O(1). */
void ed_bloss_free(BLossCoeff *bl);

/**
 * Compute transmission losses using Kron's B-coefficient formula:
 * P_loss = sum_i sum_j P_i * B_ij * P_j + sum_i B_0i * P_i + B_00
 * Complexity: O(n^2).
 */
double ed_compute_losses(const BLossCoeff *bl, const double *P, int n);

/**
 * Compute incremental transmission loss (penalty factor) for generator i:
 * ITL_i = partial(P_loss)/partial(P_i) = 2 * sum_j B_ij * P_j + B_0i
 * Complexity: O(n).
 */
double ed_incremental_loss(const BLossCoeff *bl, const double *P,
                           int n, int gen_i);

/**
 * Compute penalty factor for generator i:
 * PF_i = 1 / (1 - ITL_i)
 * Used to modify incremental cost for loss-inclusive dispatch:
 *   lambda = IC_i(P_i) * PF_i  (equal lambda criterion with losses)
 * Complexity: O(n).
 */
double ed_penalty_factor(const BLossCoeff *bl, const double *P,
                         int n, int gen_i);

/** Set B-coefficient matrix element. O(1). */
void ed_bloss_set_B(BLossCoeff *bl, int i, int j, double value);

/** Set B0 coefficient. O(1). */
void ed_bloss_set_B0(BLossCoeff *bl, int i, double value);

#ifdef __cplusplus
}
#endif

#endif /* ECONOMIC_DISPATCH_H */
