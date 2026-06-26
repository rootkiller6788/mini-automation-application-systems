/**
 * @file building_mpc.h
 * @brief Model Predictive Control for building thermal management
 *
 * L1 --- Definitions: MPCConfig, MPCState, MpcHorizon, CostFunction,
 *       ConstraintSet, KalmanEstimator
 * L2 --- Core Concepts: receding horizon control, prediction, optimization,
 *       constraints handling, disturbance preview, state estimation
 * L3 --- Math Structures: quadratic programming for MPC, state-space prediction
 *       matrices, Toeplitz structure for efficient MPC
 * L4 --- Fundamental Laws: certainty equivalence, separation principle,
 *       Bellman optimality for finite horizon, Lyapunov stability of MPC
 * L5 --- Algorithms: QP-based MPC, move blocking, terminal cost/constraint,
 *       offset-free MPC with disturbance model
 * L8 --- Advanced Topics: stochastic MPC with chance constraints,
 *       scenario-based MPC for weather uncertainty, economic MPC
 *
 * Course alignment:
 *   MIT 6.243 / 6.832 Nonlinear & Optimal Control
 *   Stanford ENGR 210B / AA 203 Optimal Control
 *   ETH 151-0567 Model Predictive Control
 *   Berkeley ME 237 Advanced Control / MPC
 *   Cambridge 4F3 Nonlinear and Predictive Control
 *
 * Textbook: Rawlings, Mayne, Diehl, "Model Predictive Control" (2017)
 *           Maciejowski, "Predictive Control with Constraints" (2002)
 *           Camacho & Bordons, "Model Predictive Control" (2007)
 *           Borrelli, Bemporad, Morari, "Predictive Control for Linear
 *           and Hybrid Systems" (2017)
 */

#ifndef BUILDING_MPC_H
#define BUILDING_MPC_H

#include "building_model.h"
#include "hvac_control.h"

/* -----------------------------------------------------------------------------
 * L1: MPC configuration and state types
 * ----------------------------------------------------------------------------- */

/** MPC controller configuration */
typedef struct {
    int     prediction_horizon; /**< Np: number of prediction steps */
    int     control_horizon;    /**< Nc: number of control moves (<= Np) */
    double  sampling_time_h;    /**< sampling time [hours] */
    int     n_states;           /**< number of system states */
    int     n_inputs;           /**< number of control inputs */
    int     n_outputs;          /**< number of controlled outputs */
    double  *Q;                 /**< output weight matrix [n_y x n_y] */
    double  *R;                 /**< input rate weight matrix [n_u x n_u] */
    double  *A;                 /**< discrete-time state matrix [n_x x n_x] */
    double  *B;                 /**< discrete-time input matrix [n_x x n_u] */
    double  *C;                 /**< output matrix [n_y x n_x] */
    double  *D_d;               /**< disturbance model matrix [n_x x n_d] */
    double  *u_min;             /**< input lower bounds */
    double  *u_max;             /**< input upper bounds */
    double  *du_min;            /**< input rate lower bounds */
    double  *du_max;            /**< input rate upper bounds */
    double  *y_min;             /**< output lower bounds (soft) */
    double  *y_max;             /**< output upper bounds (soft) */
    int     n_disturbances;     /**< number of disturbance inputs */
    double  *disturbance_pred;  /**< predicted disturbances over horizon */
    double  terminal_weight;    /**< terminal cost weight for stability */
} MPCConfig;

/** MPC runtime state (persistent between calls) */
typedef struct {
    double *x_hat;              /**< current state estimate [n_states] */
    double *u_prev;             /**< previous control input [n_inputs] */
    double *u_opt;              /**< optimal control sequence [Nc * n_inputs] */
    double *y_pred;             /**< predicted outputs [Np * n_outputs] */
    double *x_pred;             /**< predicted states [Np * n_states] */
    double  cost;               /**< optimal cost value */
    int     iter;               /**< iteration count for convergence */
    int     converged;          /**< 1 if QP solver converged */
} MPCState;

/** Disturbance model for offset-free tracking
 *  Augmented state: [x; d] where d is integrated disturbance
 *  y = C*x + d  with  d_{k+1} = d_k */
typedef struct {
    int    n_outputs;           /**< number of outputs with disturbance */
    double *d_hat;              /**< estimated disturbance [n_outputs] */
    double *Ld;                 /**< observer gain for disturbance */
    double  alpha;              /**< forgetting factor for disturbance update */
} DisturbanceModel;

/** Building-specific MPC problem setup */
typedef struct {
    MPCConfig        config;        /**< generic MPC configuration */
    DisturbanceModel dist_model;    /**< offset-free disturbance model */
    BuildingEnvelope envelope;      /**< building model reference */
    double          *comfort_band;  /**< allowable temp range per zone [degC] */
    double           energy_price;  /**< electricity price [$/kWh] */
    double           cop_cooling;   /**< cooling system COP */
    double           cop_heating;   /**< heating system COP */
} BuildingMPC;

/* -----------------------------------------------------------------------------
 * L2: MPC initialization and core operations
 * ----------------------------------------------------------------------------- */

/** Initialize MPC configuration from building state-space model
 *  Discretizes continuous-time model: A_d = expm(A*Ts), B_d = integral(expm(A*s))*B
 *  Uses matrix exponential via Pade approximation
 *  Returns 0 on success, -1 on error */
int mpc_init_from_building(MPCConfig *mpc, const BuildingEnvelope *bldg,
                            int Np, int Nc, double Ts_h);

/** Initialize MPC state from current building measurements */
void mpc_state_init(MPCState *state, int n_states, int n_inputs,
                    int n_outputs, int Np, int Nc);

/** Configure cost weights for comfort-energy trade-off
 *  Q = diagonal(comfort_weight, ...), R = diagonal(energy_weight * COP, ...) */
void mpc_set_weights(MPCConfig *mpc, double comfort_weight,
                      double energy_weight);

/** Set input constraints for HVAC equipment
 *  u_min[kW]: zero or minimum part-load, u_max: design capacity */
void mpc_set_input_constraints(MPCConfig *mpc, const double *u_min,
                                const double *u_max, int n_u);

/** Set comfort band constraints (soft constraints on zone temperature) */
void mpc_set_comfort_band(MPCConfig *mpc, const double *y_min,
                           const double *y_max, int n_y);

/* -----------------------------------------------------------------------------
 * L3: MPC prediction and optimization core
 * ----------------------------------------------------------------------------- */

/** Build MPC prediction matrices (Toeplitz structure)
 *  Y = Phi * x_k + Gamma * U + Psi * D
 *  where Phi = [CA; CA^2; ...; CA^Np]
 *        Gamma = Toeplitz(C*A^i*B)
 *  Returns allocated matrices (caller frees with mpc_free_prediction_matrices) */
void mpc_build_prediction_matrices(const MPCConfig *mpc,
                                    double **Phi, double **Gamma, double **Psi);

/** Free prediction matrices allocated by mpc_build_prediction_matrices */
void mpc_free_prediction_matrices(double *Phi, double *Gamma, double *Psi);

/** Build QP Hessian and gradient for unconstrained MPC
 *  H = Gamma'*Qbar*Gamma + Rbar
 *  g = Gamma'*Qbar*(Phi*x - R_ref) where Qbar = blkdiag(Q,...,Q,P)
 *  Returns 0 on success */
int mpc_build_qp(const MPCConfig *mpc, const MPCState *state,
                  const double *r,   /**< output reference trajectory */
                  double **H, double **g);

/** Solve QP using projected gradient descent (simple, no external deps)
 *  min 0.5*u'*H*u + g'*u s.t. A*u <= b
 *  Uses active-set inspired gradient projection
 *  Returns number of iterations */
int mpc_solve_qp(const double *H, const double *g,
                  const double *u_min, const double *u_max,
                  const double *du_min, const double *du_max,
                  const double *u_prev, int n_vars,
                  double *u_opt, double tol, int max_iter);

/** Compute terminal cost weight using Lyapunov equation
 *  P = Q + A'*P*A - A'*P*B*(R+B'*P*B)^{-1}*B'*P*A  (DARE)
 *  Simple iterative solution for small building problems */
double mpc_terminal_weight(const double *A, const double *B,
                            const double *Q, const double *R,
                            int n_x, int n_u);

/** Compute MPC control move: full solve -> apply first control
 *  Updates MPCState with solution
 *  Returns first optimal control input u*[0] */
void mpc_compute_control(MPCConfig *mpc, MPCState *state,
                          const double *r, double *u_out);

/* -----------------------------------------------------------------------------
 * L4: Stability and constraint satisfaction analysis
 * ----------------------------------------------------------------------------- */

/** Check recursive feasibility of MPC
 *  Verifies that terminal set is invariant under local controller
 *  Returns 1 if recursively feasible, 0 otherwise */
int mpc_check_recursive_feasibility(const MPCConfig *mpc, double tol);

/** Compute maximum output admissible set (MOAS) for constrained system
 *  O_inf = {x | y_min <= C*(A+B*K)^i*x <= y_max for all i >= 0}
 *  Finite determination for stable closed-loop systems
 *  Returns size of invariant set (number of inequalities) */
int mpc_max_output_admissible_set(const double *A, const double *B,
                                   const double *C, const double *K,
                                   const double *y_min, const double *y_max,
                                   int n_x, int n_y,
                                   double **O_inf_mat, double **O_inf_vec);

/** Compute cost improvement: J(k+1) - J(k) should be <= 0 for stability
 *  Returns cost difference */
double mpc_cost_decrease(const MPCState *state_prev, const MPCState *state_curr);

/* -----------------------------------------------------------------------------
 * L5: Building-specific MPC with disturbance handling
 * ----------------------------------------------------------------------------- */

/** Offset-free MPC: augment with disturbance model for zero steady-state error
 *  Uses: d_{k+1} = d_k + Ld * (y_meas - y_pred)
 *  Reference: Pannocchia & Rawlings (2003), Disturbance Models for Offset-Free MPC */
void mpc_disturbance_update(DisturbanceModel *dm, const double *y_meas,
                             const double *y_pred, int n_y);

/** Predict weather disturbance over horizon (persistence + trend)
 *  Simple forecast: Tout_k = Tout_0 + k * trend (from recent observations)
 *  More sophisticated would use weather forecast service */
void mpc_weather_forecast(const WeatherData *recent, int n_recent,
                           int horizon_hours, double Ts_h,
                           double *T_out_pred, double *solar_pred);

/** Compute zone temperature prediction using building model
 *  For current state and candidate control sequence
 *  Fills y_pred array */
void mpc_predict_zone_temps(const MPCConfig *mpc, const MPCState *state,
                             const double *u_candidate, int Nc);

/** Building MPC full step: estimate state, predict disturbances,
 *  solve optimization, apply first control
 *  Returns HVAC power command [kW] per zone */
void building_mpc_step(BuildingMPC *bmpc, const BuildingState *meas,
                        const WeatherData *weather,
                        const SetpointSchedule *setpoints,
                        int current_hour, double *u_cmd_kW);

/** Initialize BuildingMPC from building envelope */
int building_mpc_init(BuildingMPC *bmpc, const BuildingEnvelope *bldg,
                       int Np, int Nc, double Ts_h);

/** Free BuildingMPC resources */
void building_mpc_free(BuildingMPC *bmpc);

/** Compute energy savings vs. baseline PI control [%]
 *  Compares MPC energy consumption with PI for same comfort level */
double mpc_energy_savings(const BuildingMPC *bmpc, double pi_energy_kWh,
                           double mpc_energy_kWh);

/* -----------------------------------------------------------------------------
 * L8: Advanced MPC variants
 * ----------------------------------------------------------------------------- */

/** Scenario-based stochastic MPC with weather scenarios
 *  Solves: min_u E[J(x,u,w)] s.t. constraints for all scenarios
 *  Uses scenario tree with N_s scenarios of weather
 *  Returns robustified first control input */
void mpc_scenario_control(const MPCConfig *mpc, const MPCState *state,
                           const double **weather_scenarios, int n_scenarios,
                           const double *r, double *u_out);

/** Economic MPC: directly minimize energy cost instead of tracking error
 *  min sum_{k=0}^{Np-1} price_k * energy_k(u_k) + demand_charge * max_k(P_k)
 *  Objective is economic (cost) rather than tracking (quadratic) */
void mpc_economic_objective(const MPCConfig *mpc,
                             const double *energy_price,
                             double demand_charge,
                             double **H_econ, double **g_econ);

/** Adaptive MPC: update building model parameters online
 *  Uses recursive least squares to estimate thermal parameters
 *  Reference: privara2013 building model identification */
void mpc_adaptive_update(BuildingMPC *bmpc, const BuildingState *meas,
                          const WeatherData *weather, double u_prev,
                          double forgetting_factor);

#endif /* BUILDING_MPC_H */
