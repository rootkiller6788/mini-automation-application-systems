/**
 * @file reactor_model.h
 * @brief Process reactor thermodynamic and kinetic models
 *
 * Covers L1 (Definitions): CSTR, PFR, Batch, Semi-batch reactor types
 * Covers L2 (Core Concepts): mass balance, energy balance, reaction kinetics
 * Covers L3 (Math Structures): ODE systems, Arrhenius equation, transport
 *
 * Course Alignment:
 *   - MIT 10.450 Process Dynamics, Operations, and Control
 *   - Purdue CHE 575 Industrial Process Control
 *   - Cambridge 4F3 Nonlinear & Predictive Control
 *   - Stanford CME 354 Transport & Reaction
 *
 * @module mini-process-control-reactor
 */

#ifndef REACTOR_MODEL_H
#define REACTOR_MODEL_H

#include <stddef.h>
#include <stdint.h>

/* ==========================================================================
 * L1: Core Data Structures
 * ========================================================================== */

typedef enum {
    REACTOR_CSTR,
    REACTOR_PFR,
    REACTOR_BATCH,
    REACTOR_SEMI_BATCH,
    REACTOR_PBR,
    REACTOR_CSTR_CASCADE
} reactor_type_t;

typedef enum {
    REACTION_ZERO_ORDER   = 0,
    REACTION_FIRST_ORDER  = 1,
    REACTION_SECOND_ORDER = 2,
    REACTION_MICHAELIS_MENTEN = -1,
    REACTION_LANGMUIR_HINSHELWOOD = -2
} reaction_order_t;

typedef enum {
    PHASE_LIQUID,
    PHASE_GAS,
    PHASE_SLURRY,
    PHASE_GAS_LIQUID,
    PHASE_TRICKLE_BED
} phase_type_t;

typedef struct {
    char name[32];
    double molecular_weight;
    double density;
    double specific_heat;
    double heat_of_formation;
    int is_product;
    int is_hazardous;
} species_t;

typedef struct {
    char name[64];
    reaction_order_t order;
    int n_reactants;
    int n_products;
    double stoichiometry[16];
    double pre_exponential;
    double activation_energy;
    double heat_of_reaction;
    double reference_temp;
    double v_max;
    double km;
    double k_ads[8];
    double k_surface;
    int n_ads_species;
} reaction_t;

typedef struct {
    double density;
    double heat_capacity;
    double thermal_conductivity;
    double viscosity;
    double diffusivity;
    double prandtl_number;
    double schmidt_number;
} thermo_props_t;

typedef struct {
    double volume;
    double concentrations[16];
    double temperature;
    double coolant_temp;
    double feed_flow;
    double outlet_flow;
    double heat_transfer_ua;
    int n_species;
    uint64_t time_stamp_us;
} cstr_state_t;

typedef struct {
    int n_segments;
    int n_species;
    double length;
    double diameter;
    double velocity;
    double *concentrations;
    double *temperature;
    double *pressure;
    double jacket_temp;
    double heat_transfer_ua;
    double axial_dispersion;
    double pressure_drop_coeff;
} pfr_state_t;

typedef struct {
    double volume;
    double concentrations[16];
    double temperature;
    double jacket_temp;
    double heat_transfer_ua;
    double current_time;
    double total_batch_time;
    int n_species;
} batch_state_t;

/* L2: Kinetics */
double arrhenius_rate(double pre_exp, double ea, double temp);
double arrhenius_modified(double pre_exp, double n, double ea, double temp);
double reaction_rate(const reaction_t *reaction, const double *conc, int n_species, double temp);
void reaction_rates_array(const reaction_t *reactions, int n_rxn, const double *conc, int n_species, double temp, double *rates_out);
void net_production_rates(const reaction_t *reactions, int n_rxn, const double *conc, int n_species, double temp, double *production_out);
double damkohler_number(double rxn_rate, double volume, double c0, double flow_rate);
double heat_generation_rate(const reaction_t *reactions, int n_rxn, const double *rates, double volume);
double heat_removal_rate(double ua, double temp, double jacket_temp);

/* L3: ODE Systems */
void cstr_mass_balance(const cstr_state_t *state, const double *c_in, int n_species, const reaction_t *reactions, int n_rxn, double *dcdt_out);
double cstr_energy_balance(const cstr_state_t *state, double t_in, const reaction_t *reactions, int n_rxn, const thermo_props_t *props);
double cstr_full_derivative(const cstr_state_t *state, const double *c_in, double t_in, int n_species, const reaction_t *reactions, int n_rxn, const thermo_props_t *props, double *dcdt_out);
double batch_full_derivative(const batch_state_t *state, const reaction_t *reactions, int n_rxn, const thermo_props_t *props, double *dcdt_out);
double pfr_spatial_derivative(const pfr_state_t *pfr, const reaction_t *reactions, int n_rxn, int segment, double *dcdz_out);
double cstr_rtd(double t, double tau_mean);
double pfr_dispersion_rtd(double t, double tau, double pe);
double cstr_conversion_first_order(double k_rate, double tau);
double pfr_conversion_first_order(double k_rate, double tau);

/* L4: Stability */
double semenov_number(const reaction_t *reaction, double c0, double t0, double tau, const thermo_props_t *props);
int van_heerden_stability(const cstr_state_t *state, const reaction_t *reactions, int n_rxn, const thermo_props_t *props);
int cstr_find_steady_states(const double *c_in, double t_in, double t_j, double volume, double flow, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double ua, cstr_state_t *states_out, int max_states);
void cstr_bifurcation_curve(const double *tau_range, int n_tau, const double *c_in, double t_in, double t_j, double volume, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double ua, double *temp_out, int max_ss, int *n_ss_out);

/* L5: Computation */
void cstr_euler_step(cstr_state_t *state, const double *c_in, double t_in, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double dt);
void cstr_rk4_step(cstr_state_t *state, const double *c_in, double t_in, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double dt);
void batch_rk4_step(batch_state_t *state, const reaction_t *reactions, int n_rxn, const thermo_props_t *props, double dt);
void cstr_linearize(const cstr_state_t *state, const double *c_in, double t_in, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double *A_out, double *B_out);
void cstr_linearize_full(const cstr_state_t *state, const double *c_in, double t_in, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double *A_out, double *B_out);
void cstr_transfer_function(const cstr_state_t *state, const reaction_t *reactions, int n_rxn, int n_species, const thermo_props_t *props, double *gain_out, double *tau_out, double *delay_out);
double temperature_sensitivity(const reaction_t *reaction, double temp);
double max_safe_temperature(const reaction_t *reaction, double c0, const thermo_props_t *props, double ua, double t_j);

/* L6: Canonical Systems */
void cstr_init_standard(cstr_state_t *state, double volume, double flow);
void cstr_init_van_de_vusse(cstr_state_t *state, reaction_t *reactions);
void cstr_init_ph_neutralization(cstr_state_t *state, reaction_t *reactions);
void cstr_init_polymerization(cstr_state_t *state, reaction_t *reactions);
void pfr_init_ethylene_cracker(pfr_state_t *pfr, int n_segments, double length, double diameter, const double *feed_conc, int n_species);

/* L8: Advanced */
double catalyst_activity(double a0, double kd, double time);
double catalyst_effectiveness(double thiele_modulus);
double thiele_modulus(double rate_constant, double diffusivity, double char_length);
double weisz_prater_criterion(double effectiveness, double thiele_mod);
double critical_semenov(int geometry);
double reaction_selectivity(const double *rates, int n_rxn, int desired_idx);
double reactor_yield(double conversion, double selectivity);

#endif /* REACTOR_MODEL_H */
