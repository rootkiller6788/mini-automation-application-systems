/**
 * @file reactor_control.h
 * @brief Process reactor control strategies
 *
 * Covers L2 (Core Concepts): feedback, cascade, feedforward, ratio, inferential control
 * Covers L4 (Fundamental Laws): Lyapunov stability for reactor control
 * Covers L5 (Computational Methods): PID tuning, IMC, autotuning for reactor
 * Covers L7 (Applications): refinery, pharma, polymerization process control
 *
 * Course Alignment:
 *   - MIT 6.302 Feedback Systems (PID, cascade design)
 *   - Purdue CHE 575 Industrial Process Control
 *   - ETH 151-0591 Control I
 *   - Cambridge 3F2 Systems & Control
 *   - Georgia Tech ECE 6550 (nonlinear reactor control)
 *   - Tsinghua 自动控制原理
 */

#ifndef REACTOR_CONTROL_H
#define REACTOR_CONTROL_H

#include "reactor_model.h"

/* ==========================================================================
 * L1: Control Structures
 * ========================================================================== */

/** PID controller state with anti-windup */
typedef struct {
    double kp;              /**< Proportional gain */
    double ki;              /**< Integral gain (1/s) */
    double kd;              /**< Derivative gain (s) */
    double setpoint;        /**< Desired setpoint */
    double integral;        /**< Integral accumulator */
    double prev_error;      /**< Previous error (for derivative) */
    double output_min;      /**< Output lower saturation limit */
    double output_max;      /**< Output upper saturation limit */
    double integral_min;    /**< Anti-windup: integral clamp min */
    double integral_max;    /**< Anti-windup: integral clamp max */
    double filter_coeff;    /**< Derivative filter coefficient (0-1) */
    double prev_filtered;   /**< Previous filtered derivative */
    double sample_time;     /**< Sampling time (s) */
    int auto_mode;          /**< 1=automatic, 0=manual */
    double manual_output;   /**< Manual output value */
} pid_controller_t;

/** Cascade control structure (primary + secondary loop) */
typedef struct {
    pid_controller_t primary;    /**< Outer (primary) PID */
    pid_controller_t secondary;  /**< Inner (secondary) PID */
    double primary_setpoint;     /**< Master setpoint */
    double secondary_setpoint;   /**< Slave setpoint (set by primary) */
    double primary_pv;           /**< Primary process variable */
    double secondary_pv;         /**< Secondary process variable */
    double secondary_output;     /**< Final control element signal */
} cascade_controller_t;

/** Feedforward + feedback controller */
typedef struct {
    pid_controller_t feedback;   /**< Feedback PID for disturbance rejection */
    double ff_gain;              /**< Feedforward static gain */
    double ff_lead;              /**< Feedforward lead time constant (s) */
    double ff_lag;               /**< Feedforward lag time constant (s) */
    double prev_ff_input;        /**< Previous disturbance measurement */
    double prev_ff_output;       /**< Previous FF output */
    double sample_time;          /**< Sample time (s) */
} feedforward_controller_t;

/** Ratio controller for blending/stoichiometric control */
typedef struct {
    double ratio_setpoint;       /**< Desired ratio R = Q_wild / Q_controlled */
    double wild_flow;            /**< Measured wild flow */
    double controlled_flow_sp;   /**< Computed controlled flow setpoint */
    pid_controller_t flow_pid;   /**< Flow controller for controlled stream */
} ratio_controller_t;

/** Inferential (soft-sensor) controller */
typedef struct {
    double inferred_value;       /**< Current inferred measurement */
    double model_params[8];      /**< Inferential model parameters */
    double primary_measurement;  /**< Directly measured variable */
    double secondary_measurements[4]; /**< Auxiliary measurements */
    pid_controller_t controller; /**< Controller acting on inferred variable */
    double (*inference_model)(const double *params,
                              double primary,
                              const double *secondary); /**< Inference function pointer */
} inferential_controller_t;

/** Gain-scheduled controller for nonlinear reactor */
typedef struct {
    int n_schedules;             /**< Number of scheduling regions */
    double *schedule_points;     /**< Scheduling variable breakpoints */
    pid_controller_t *controllers; /**< Array of PID controllers per region */
    double current_schedule_var; /**< Current scheduling variable value */
    int current_region;          /**< Active controller region */
    double blend_width;          /**< Transition blending width */
} gain_scheduled_t;

/** Split-range controller for reactor heating/cooling */
typedef struct {
    pid_controller_t controller;  /**< Single PID with split output */
    double split_point;           /**< Output value where control switches */
    double heating_output;        /**< Heating valve position (0-100%) */
    double cooling_output;        /**< Cooling valve position (0-100%) */
    int heating_action;           /**< 1=direct, -1=reverse */
    int cooling_action;           /**< 1=direct, -1=reverse */
} split_range_controller_t;

/** MPC controller configuration (simplified) */
typedef struct {
    int prediction_horizon;      /**< N_p: prediction horizon steps */
    int control_horizon;         /**< N_c: control horizon steps */
    int n_states;                /**< Number of states */
    int n_inputs;                /**< Number of manipulated variables */
    int n_outputs;               /**< Number of controlled variables */
    double sample_time;          /**< MPC sample time (s) */
    double *Q;                   /**< Output weight matrix (n_outputs × n_outputs) */
    double *R;                   /**< Input move weight matrix (n_inputs × n_inputs) */
    double *A;                   /**< Discrete state matrix (n_states × n_states) */
    double *B;                   /**< Discrete input matrix (n_states × n_inputs) */
    double *C;                   /**< Output matrix (n_outputs × n_states) */
    double *input_min;           /**< Input lower bounds */
    double *input_max;           /**< Input upper bounds */
    double *input_rate_min;      /**< Input rate-of-change lower bounds */
    double *input_rate_max;      /**< Input rate-of-change upper bounds */
} mpc_config_t;

/** Adaptive controller state (MRAC - Model Reference Adaptive Control) */
typedef struct {
    double reference_model_a;    /**< Reference model pole (continuous) */
    double reference_model_b;    /**< Reference model gain */
    double adaptation_gain;      /**< Adaptive gain gamma */
    double theta[4];             /**< Adaptive parameters */
    double prev_error;           /**< Previous tracking error */
    double prev_input;           /**< Previous control input */
    double prev_output;          /**< Previous plant output */
    double prev_ref_output;      /**< Previous reference model output */
} mrac_controller_t;

/* ==========================================================================
 * L2: PID Control Functions
 * ========================================================================== */

/** Initialize PID controller with gains and limits */
void pid_init(pid_controller_t *pid, double kp, double ki, double kd,
              double out_min, double out_max, double sample_time);

/** PID controller update: compute new output from error */
double pid_update(pid_controller_t *pid, double measurement);

/** PID controller with setpoint weighting (2-DOF PID) */
double pid_update_2dof(pid_controller_t *pid, double measurement,
                       double setpoint_weight_p, double setpoint_weight_d);

/** Reset PID integral accumulator */
void pid_reset(pid_controller_t *pid);

/** Set PID to manual mode */
void pid_set_manual(pid_controller_t *pid, double manual_output);

/** Set PID to automatic mode */
void pid_set_auto(pid_controller_t *pid);

/** PID auto-tuning: Ziegler-Nichols open-loop step response method */
void pid_ziegler_nichols_open_loop(double process_gain, double time_constant,
                                   double dead_time, pid_controller_t *pid);

/** PID auto-tuning: Ziegler-Nichols closed-loop (ultimate gain) method */
void pid_ziegler_nichols_closed_loop(double ku, double pu, pid_controller_t *pid);

/** Cohen-Coon PID tuning for first-order+dead-time process */
void pid_cohen_coon(double process_gain, double time_constant,
                    double dead_time, pid_controller_t *pid);

/** IMC-based PID tuning (Lambda tuning) */
void pid_imc_tuning(double process_gain, double time_constant,
                    double dead_time, double lambda, pid_controller_t *pid);

/** AMIGO tuning (Approximate M-constrained Integral Gain Optimization) */
void pid_amigo_tuning(double process_gain, double time_constant,
                      double dead_time, pid_controller_t *pid);

/* ==========================================================================
 * L3: Advanced Control Algorithms
 * ========================================================================== */

/** Initialize cascade controller */
void cascade_init(cascade_controller_t *cc, double primary_sp,
                  double primary_kp, double primary_ki, double primary_kd,
                  double secondary_kp, double secondary_ki, double secondary_kd,
                  double sample_time);

/** Cascade controller update */
double cascade_update(cascade_controller_t *cc, double primary_pv,
                      double secondary_pv);

/** Initialize feedforward controller */
void feedforward_init(feedforward_controller_t *ff,
                      double fb_kp, double fb_ki, double fb_kd,
                      double ff_gain, double ff_lead, double ff_lag,
                      double sample_time);

/** Feedforward+feedback update */
double feedforward_update(feedforward_controller_t *ff,
                          double measurement, double setpoint,
                          double disturbance);

/** Initialize ratio controller */
void ratio_init(ratio_controller_t *rc, double ratio_sp,
                double flow_kp, double flow_ki, double flow_kd,
                double sample_time);

/** Ratio controller update: computes controlled flow SP from wild flow */
double ratio_update(ratio_controller_t *rc, double wild_flow,
                    double controlled_flow_measurement);

/** Initialize gain-scheduled controller */
void gain_schedule_init(gain_scheduled_t *gs, int n_regions,
                        const double *schedule_pts,
                        const pid_controller_t *pid_configs,
                        double blend_width, double sample_time);

/** Gain-scheduled controller update */
double gain_schedule_update(gain_scheduled_t *gs, double measurement,
                            double setpoint, double schedule_variable);

/** Initialize split-range controller */
void split_range_init(split_range_controller_t *src,
                      double kp, double ki, double kd,
                      double split_point, int heating_action,
                      int cooling_action, double sample_time);

/** Split-range controller update: returns heating and cooling outputs */
void split_range_update(split_range_controller_t *src,
                        double measurement, double setpoint,
                        double *heating_out, double *cooling_out);

/** Initialize MPC configuration */
void mpc_config_init(mpc_config_t *mpc, int n_states, int n_inputs,
                     int n_outputs, int pred_horizon, int ctrl_horizon,
                     double sample_time);

/** MPC control computation: solve QP to get optimal input sequence */
int mpc_compute(const mpc_config_t *mpc, const double *current_state,
                const double *reference, const double *prev_input,
                double *optimal_input, double *predicted_outputs);

/** Free MPC resources */
void mpc_config_free(mpc_config_t *mpc);

/* ==========================================================================
 * L4: CSTR-Specific Control Functions
 * ========================================================================== */

/** CSTR temperature PID control: computes jacket temperature setpoint */
double cstr_temp_control(pid_controller_t *pid, double reactor_temp,
                         double setpoint_temp);

/** CSTR concentration control via feed flow manipulation */
double cstr_conc_control(pid_controller_t *pid, double conc_measurement,
                         double conc_setpoint, double base_flow,
                         double flow_min, double flow_max);

/** Cascade control for CSTR: primary=T, secondary=T_jacket */
typedef struct {
    cascade_controller_t cascade;
    double reactor_temp;
    double jacket_temp;
    double jacket_valve_position;
} cstr_cascade_t;

/** Initialize CSTR cascade control */
void cstr_cascade_init(cstr_cascade_t *ctrl, double temp_sp,
                       double primary_kp, double primary_ki, double primary_kd,
                       double secondary_kp, double secondary_ki, double secondary_kd,
                       double sample_time);

/** CSTR cascade update: primary measures reactor T, secondary measures jacket T */
double cstr_cascade_update(cstr_cascade_t *ctrl, double reactor_temp,
                           double jacket_temp);

/** CSTR runaway prevention using interlock logic */
int cstr_runaway_check(double temperature, double temperature_rate,
                       double max_temp, double max_rate,
                       double *emergency_action);

/* ==========================================================================
 * L5: Performance Metrics
 * ========================================================================== */

/** Integral of Absolute Error (IAE) */
double compute_iae(const double *error, int n_samples, double dt);

/** Integral of Squared Error (ISE) */
double compute_ise(const double *error, int n_samples, double dt);

/** Integral of Time-weighted Absolute Error (ITAE) */
double compute_itae(const double *error, const double *time, int n_samples);

/** Total variation of control signal (smoothness metric) */
double compute_tv(const double *control_signal, int n_samples);

/** Settling time: time for response to stay within +/-pct of final value */
double compute_settling_time(const double *response, const double *time,
                             int n_samples, double final_value, double pct);

/** Overshoot: percentage overshoot above final value */
double compute_overshoot(const double *response, int n_samples,
                         double final_value);

/** Steady-state error */
double compute_steady_state_error(double setpoint, double final_value);

/* ==========================================================================
 * L6: Reactor Control Benchmarks
 * ========================================================================== */

/** Simulate CSTR under PID temperature control for N steps */
int cstr_simulate_pid_control(cstr_state_t *state,
                              const double *c_in, double t_in,
                              const reaction_t *reactions, int n_rxn,
                              int n_species, const thermo_props_t *props,
                              pid_controller_t *pid, double setpoint,
                              double dt, int n_steps,
                              double *temp_history, double *jacket_history,
                              double *output_history);

/** Simulate CSTR under cascade temperature control */
int cstr_simulate_cascade_control(cstr_state_t *state,
                                  const double *c_in, double t_in,
                                  const reaction_t *reactions, int n_rxn,
                                  int n_species, const thermo_props_t *props,
                                  cstr_cascade_t *ctrl,
                                  double dt, int n_steps,
                                  double *temp_history,
                                  double *jacket_temp_history,
                                  double *valve_history);

/** MRAC initialization for CSTR temperature control */
void mrac_init(mrac_controller_t *mrac, double ref_pole, double ref_gain,
               double adapt_gain);

/** MRAC update step */
double mrac_update(mrac_controller_t *mrac, double measurement,
                   double setpoint, double dt);

/* ==========================================================================
 * L8: Advanced Control Topics
 * ========================================================================== */

/** Smith predictor for CSTR with significant dead time */
typedef struct {
    pid_controller_t primary_pid;
    double process_gain;
    double process_tau;
    double process_deadtime;
    double *delay_buffer;
    int delay_steps;
    int delay_index;
    double model_output_nodelay;
} smith_predictor_t;

/** Initialize Smith predictor */
void smith_predictor_init(smith_predictor_t *sp, double kp, double ki, double kd,
                          double proc_gain, double proc_tau, double proc_deadtime,
                          double sample_time);

/** Smith predictor update */
double smith_predictor_update(smith_predictor_t *sp, double measurement,
                              double setpoint);

/** Free Smith predictor resources */
void smith_predictor_free(smith_predictor_t *sp);

/** Fuzzy-logic based controller for CSTR temperature */
typedef struct {
    double error_mf[7];        /**< Membership function centers for error */
    double derror_mf[7];       /**< Membership function centers for error rate */
    double rule_table[7][7];   /**< Fuzzy rule table output */
    double prev_error;
    double sample_time;
} fuzzy_controller_t;

/** Initialize fuzzy controller */
void fuzzy_controller_init(fuzzy_controller_t *fc, double sample_time);

/** Fuzzy controller update */
double fuzzy_controller_update(fuzzy_controller_t *fc, double error);

/** Self-Tuning Regulator (STR) for reactor control */
typedef struct {
    int n_params;              /**< Number of model parameters */
    double forgetting_factor;  /**< RLS forgetting factor lambda */
    double *theta;             /**< Parameter estimates */
    double *P;                 /**< Covariance matrix (n_params × n_params) */
    double *phi;               /**< Regression vector */
    double prev_input;
    double prev_output;
} self_tuning_regulator_t;

/** Initialize STR */
void str_init(self_tuning_regulator_t *str, int n_params, double lambda);

/** STR recursive estimation step */
void str_estimate(self_tuning_regulator_t *str, double input, double output);

/** STR control computation */
double str_control(self_tuning_regulator_t *str, double setpoint,
                   double *pole_locations, int n_poles);

/** Free STR resources */
void str_free(self_tuning_regulator_t *str);

#endif /* REACTOR_CONTROL_H */
