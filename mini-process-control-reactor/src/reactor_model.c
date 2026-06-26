/**
 * @file reactor_model.c
 * @brief Process reactor model implementations
 * Implements Arrhenius kinetics, CSTR/PFR/Batch ODEs,
 * steady-state finding, stability analysis, bifurcation tracking.
 */
#include "reactor_model.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define GAS_CONSTANT 8.314

/* ========== L2: Kinetics ========== */

double arrhenius_rate(double pre_exp, double ea, double temp) {
    if (temp <= 0.0) return 0.0;
    if (ea < 0.0) ea = 0.0;
    return pre_exp * exp(-ea / (GAS_CONSTANT * temp));
}

double arrhenius_modified(double pre_exp, double n, double ea, double temp) {
    if (temp <= 0.0) return 0.0;
    return pre_exp * pow(temp, n) * exp(-ea / (GAS_CONSTANT * temp));
}

double reaction_rate(const reaction_t *reaction,
                     const double *conc, int n_species, double temp) {
    if (!reaction || !conc) return 0.0;
    double k = arrhenius_rate(reaction->pre_exponential,
                              reaction->activation_energy * 1000.0, temp);
    double rate = 0.0;
    switch (reaction->order) {
    case REACTION_ZERO_ORDER:
        rate = k; break;
    case REACTION_FIRST_ORDER: {
        int idx = 0;
        for (int i = 0; i < n_species && i < 16; i++)
            if (reaction->stoichiometry[i] < -0.5) { idx = i; break; }
        if (idx < n_species && conc[idx] > 0.0) rate = k * conc[idx];
        break;
    }
    case REACTION_SECOND_ORDER: {
        int ix[2] = {-1,-1}, cn = 0;
        for (int i = 0; i < n_species && i < 16 && cn < 2; i++)
            if (reaction->stoichiometry[i] < -0.5) ix[cn++] = i;
        if (cn == 2 && conc[ix[0]] > 0 && conc[ix[1]] > 0)
            rate = k * conc[ix[0]] * conc[ix[1]];
        else if (cn == 1 && conc[ix[0]] > 0) rate = k * conc[ix[0]] * conc[ix[0]];
        break;
    }
    case REACTION_MICHAELIS_MENTEN: {
        int si = 0;
        for (int i = 0; i < n_species && i < 16; i++)
            if (reaction->stoichiometry[i] < -0.5) { si = i; break; }
        if (si < n_species && conc[si] > 0)
            rate = reaction->v_max * conc[si] / (reaction->km + conc[si]);
        break;
    }
    case REACTION_LANGMUIR_HINSHELWOOD: {
        double num = reaction->k_surface, denom = 1.0;
        int ac = reaction->n_ads_species; if (ac > 8) ac = 8;
        for (int i = 0; i < ac && i < n_species; i++)
            if (reaction->k_ads[i] > 0) {
                num *= reaction->k_ads[i] * conc[i];
                denom += reaction->k_ads[i] * conc[i];
            }
        rate = (denom > 1) ? num / (denom * denom) : num;
        break;
    }
    default: rate = k; break;
    }
    return rate;
}

void reaction_rates_array(const reaction_t *reactions, int n_rxn,
                          const double *conc, int n_species,
                          double temp, double *rates_out) {
    if (!reactions || !conc || !rates_out) return;
    for (int i = 0; i < n_rxn; i++)
        rates_out[i] = reaction_rate(&reactions[i], conc, n_species, temp);
}

void net_production_rates(const reaction_t *reactions, int n_rxn,
                          const double *conc, int n_species,
                          double temp, double *prod_out) {
    if (!reactions || !conc || !prod_out) return;
    for (int i = 0; i < n_species; i++) prod_out[i] = 0;
    double rates[16];
    int sn = (n_rxn < 16) ? n_rxn : 16;
    reaction_rates_array(reactions, sn, conc, n_species, temp, rates);
    for (int j = 0; j < sn; j++)
        for (int i = 0; i < n_species && i < 16; i++)
            prod_out[i] += reactions[j].stoichiometry[i] * rates[j];
}

double damkohler_number(double rxn_rate, double volume, double c0, double flow_rate) {
    if (flow_rate <= 0 || c0 <= 0) return 0;
    return (rxn_rate * volume) / (c0 * flow_rate);
}

double heat_generation_rate(const reaction_t *reactions, int n_rxn,
                            const double *rates, double volume) {
    if (!reactions || !rates) return 0;
    double q = 0;
    for (int j = 0; j < n_rxn; j++)
        q -= reactions[j].heat_of_reaction * 1000.0 * rates[j];
    return q * volume;
}

double heat_removal_rate(double ua, double temp, double jacket_temp) {
    return ua * (temp - jacket_temp);
}

/* ========== L3: ODE Balance Equations ========== */

void cstr_mass_balance(const cstr_state_t *state,
                       const double *c_in, int n_species,
                       const reaction_t *reactions, int n_rxn,
                       double *dcdt_out) {
    if (!state || !c_in || !reactions || !dcdt_out) return;
    if (state->volume <= 0.0) return;
    double D = state->feed_flow / state->volume;
    double production[16];
    net_production_rates(reactions, n_rxn, state->concentrations,
                         n_species, state->temperature, production);
    for (int i = 0; i < n_species; i++)
        dcdt_out[i] = D * (c_in[i] - state->concentrations[i]) + production[i];
}

double cstr_energy_balance(const cstr_state_t *state, double t_in,
                           const reaction_t *reactions, int n_rxn,
                           const thermo_props_t *props) {
    if (!state || !reactions || !props) return 0.0;
    if (state->volume <= 0 || props->density <= 0 || props->heat_capacity <= 0)
        return 0.0;
    double D = state->feed_flow / state->volume;
    double rhoCp = props->density * props->heat_capacity;
    double VrhoCp = state->volume * rhoCp;
    double dT_flow = D * (t_in - state->temperature);
    double rates[16];
    int sn = (n_rxn < 16) ? n_rxn : 16;
    reaction_rates_array(reactions, sn, state->concentrations,
                         state->n_species, state->temperature, rates);
    double q_rxn = heat_generation_rate(reactions, sn, rates, 1.0);
    double dT_rxn = q_rxn / rhoCp;
    double q_cool = heat_removal_rate(state->heat_transfer_ua,
                                      state->temperature, state->coolant_temp);
    double dT_cool = q_cool / VrhoCp;
    return dT_flow + dT_rxn + dT_cool;
}

double cstr_full_derivative(const cstr_state_t *state,
                            const double *c_in, double t_in, int n_species,
                            const reaction_t *reactions, int n_rxn,
                            const thermo_props_t *props, double *dcdt_out) {
    cstr_mass_balance(state, c_in, n_species, reactions, n_rxn, dcdt_out);
    return cstr_energy_balance(state, t_in, reactions, n_rxn, props);
}

double batch_full_derivative(const batch_state_t *state,
                             const reaction_t *reactions, int n_rxn,
                             const thermo_props_t *props, double *dcdt_out) {
    if (!state || !reactions || !props || !dcdt_out) return 0.0;
    if (state->volume <= 0 || props->density <= 0 || props->heat_capacity <= 0)
        return 0.0;
    net_production_rates(reactions, n_rxn, state->concentrations,
                         state->n_species, state->temperature, dcdt_out);
    double rhoCp = props->density * props->heat_capacity;
    double VrhoCp = state->volume * rhoCp;
    double rates[16];
    int sn = (n_rxn < 16) ? n_rxn : 16;
    reaction_rates_array(reactions, sn, state->concentrations,
                         state->n_species, state->temperature, rates);
    double q_rxn = heat_generation_rate(reactions, sn, rates, 1.0);
    double q_cool = heat_removal_rate(state->heat_transfer_ua,
                                      state->temperature, state->jacket_temp);
    return (q_rxn / rhoCp) + (q_cool / VrhoCp);
}

double pfr_spatial_derivative(const pfr_state_t *pfr,
                              const reaction_t *reactions, int n_rxn,
                              int segment, double *dcdz_out) {
    if (!pfr || !reactions || !dcdz_out) return 0.0;
    if (segment < 0 || segment >= pfr->n_segments) return 0.0;
    if (pfr->velocity <= 0.0) return 0.0;
    int ns = pfr->n_species, off = segment * ns;
    double lc[16] = {0};
    for (int i = 0; i < ns && i < 16; i++) lc[i] = pfr->concentrations[off + i];
    double prod[16];
    net_production_rates(reactions, n_rxn, lc, ns,
                         pfr->temperature[segment], prod);
    double iu = 1.0 / pfr->velocity;
    for (int i = 0; i < ns; i++) dcdz_out[i] = iu * prod[i];
    double rates[16];
    reaction_rates_array(reactions, n_rxn, lc, ns,
                         pfr->temperature[segment], rates);
    double qr = 0;
    for (int j = 0; j < n_rxn; j++)
        qr -= reactions[j].heat_of_reaction * 1000.0 * rates[j];
    double qc = pfr->heat_transfer_ua *
                (pfr->temperature[segment] - pfr->jacket_temp) / pfr->n_segments;
    double sv = (3.141592653589793 * pfr->diameter * pfr->diameter / 4.0)
                * (pfr->length / pfr->n_segments);
    return (qr + qc) / (1000.0 * 4200.0 * pfr->velocity * sv);
}

double cstr_rtd(double t, double tau_mean) {
    if (t < 0 || tau_mean <= 0) return 0;
    return (1.0 / tau_mean) * exp(-t / tau_mean);
}

double pfr_dispersion_rtd(double t, double tau, double pe) {
    if (t <= 0 || tau <= 0 || pe <= 0) return 0;
    double tr = t / tau;
    double pf = sqrt(pe / (4.0 * 3.141592653589793 * tr));
    return pf * (1.0 / tau) * exp(-pe * (1.0 - tr) * (1.0 - tr) / (4.0 * tr));
}

double cstr_conversion_first_order(double k_rate, double tau) {
    if (k_rate <= 0 || tau <= 0) return 0;
    double kt = k_rate * tau;
    return kt / (1.0 + kt);
}

double pfr_conversion_first_order(double k_rate, double tau) {
    if (k_rate <= 0 || tau <= 0) return 0;
    return 1.0 - exp(-k_rate * tau);
}

/* ========== L4: Stability & Thermal Analysis ========== */

double semenov_number(const reaction_t *reaction, double c0,
                      double t0, double tau, const thermo_props_t *props) {
    if (!reaction || !props) return 0.0;
    if (t0 <= 0 || props->density <= 0 || props->heat_capacity <= 0) return 0.0;
    double ea = reaction->activation_energy * 1000.0;
    double dh = -reaction->heat_of_reaction * 1000.0;
    double rhoCp = props->density * props->heat_capacity;
    double k0 = arrhenius_rate(reaction->pre_exponential, ea, t0);
    return (dh * c0 * ea * k0 * tau) / (rhoCp * GAS_CONSTANT * t0 * t0);
}

int van_heerden_stability(const cstr_state_t *state,
                          const reaction_t *reactions, int n_rxn,
                          const thermo_props_t *props) {
    if (!state || !reactions || !props) return -1;
    if (props->density <= 0 || props->heat_capacity <= 0) return -1;
    double F = state->feed_flow, V = state->volume;
    double T = state->temperature, UA = state->heat_transfer_ua;
    double rhoCp = props->density * props->heat_capacity;
    double dQrem = UA + F * rhoCp;
    double dQgen = 0.0;
    for (int j = 0; j < n_rxn; j++) {
        double ea = reactions[j].activation_energy * 1000.0;
        double dh = -reactions[j].heat_of_reaction * 1000.0;
        double rj = reaction_rate(&reactions[j], state->concentrations,
                                  state->n_species, T);
        dQgen += V * dh * rj * ea / (GAS_CONSTANT * T * T);
    }
    double diff = dQrem - dQgen;
    if (diff > 100.0) return 1;
    if (diff < -100.0) return 0;
    if (diff > 1.0) return 1;
    if (diff < -1.0) return 0;
    return -1;
}

/* Helper struct for Newton iteration */
typedef struct { double F,V,Tin,Tj,UA,rhoCp; const reaction_t *rxns; int nr; int ns; double *conc; } ss_params;

static double ss_residual(double T, void *p_) {
    ss_params *p = (ss_params*)p_;
    double res = p->F * p->rhoCp * (p->Tin - T);
    for (int j = 0; j < p->nr; j++) {
        double dh = -p->rxns[j].heat_of_reaction * 1000.0;
        double rj = reaction_rate(&p->rxns[j], p->conc, p->ns, T);
        res += p->V * dh * rj;
    }
    res += p->UA * (p->Tj - T);
    return res;
}

int cstr_find_steady_states(const double *c_in, double t_in, double t_j,
                            double volume, double flow,
                            const reaction_t *reactions, int n_rxn,
                            int n_species, const thermo_props_t *props,
                            double ua, cstr_state_t *states_out, int max_states) {
    if (!c_in || !reactions || !props || !states_out || max_states < 1) return 0;

    ss_params sp;
    sp.F = flow; sp.V = volume; sp.Tin = t_in; sp.Tj = t_j;
    sp.UA = ua; sp.rhoCp = props->density * props->heat_capacity;
    sp.rxns = reactions; sp.nr = n_rxn; sp.ns = n_species;

    int nf = 0; double prevT = -1.0;
    double conc_tmp[16];
    memcpy(conc_tmp, c_in, n_species * sizeof(double));
    sp.conc = conc_tmp;

    for (double T0 = t_in - 50.0; T0 <= t_in + 350.0 && nf < max_states; T0 += 5.0) {
        if (T0 <= 250.0) continue;
        double T = T0;
        for (int iter = 0; iter < 50; iter++) {
            double resid = ss_residual(T, &sp);
            if (fabs(resid) < 1e-6) {
                if (nf == 0 || fabs(T - prevT) > 5.0) {
                    cstr_state_t *ss = &states_out[nf];
                    ss->volume = volume; ss->feed_flow = flow;
                    ss->temperature = T; ss->coolant_temp = t_j;
                    ss->heat_transfer_ua = ua; ss->n_species = n_species;
                    double D = flow / volume;
                    for (int i = 0; i < n_species; i++) {
                        double pi = 0;
                        for (int j = 0; j < n_rxn; j++) {
                            double rj = reaction_rate(&reactions[j], conc_tmp, n_species, T);
                            pi += reactions[j].stoichiometry[i] * rj;
                        }
                        conc_tmp[i] = c_in[i] + pi / D;
                        if (conc_tmp[i] < 0) conc_tmp[i] = 0;
                        ss->concentrations[i] = conc_tmp[i];
                    }
                    prevT = T; nf++;
                }
                break;
            }
            double eps2 = 1e-3;
            double fp = ss_residual(T + eps2, &sp);
            double fm = ss_residual(T - eps2, &sp);
            double dresid = (fp - fm) / (2.0 * eps2);
            if (fabs(dresid) < 1e-12) break;
            T -= resid / dresid;
            if (T < 250.0 || T > 1500.0) break;
            if (fabs(resid / dresid) < 1e-6) break;
        }
    }
    /* sort by temperature */
    for (int i = 0; i < nf - 1; i++)
        for (int j = i + 1; j < nf; j++)
            if (states_out[i].temperature > states_out[j].temperature) {
                cstr_state_t tmp = states_out[i];
                states_out[i] = states_out[j]; states_out[j] = tmp;
            }
    return nf;
}

void cstr_bifurcation_curve(const double *tau_range, int n_tau,
                            const double *c_in, double t_in, double t_j,
                            double volume,
                            const reaction_t *reactions, int n_rxn,
                            int n_species, const thermo_props_t *props,
                            double ua, double *temp_out, int max_ss,
                            int *n_ss_out) {
    if (!tau_range || !c_in || !reactions || !props || !n_ss_out) return;
    for (int i = 0; i < n_tau; i++) {
        double tau_i = tau_range[i];
        if (tau_i <= 0) { n_ss_out[i] = 0; continue; }
        double flow_i = volume / tau_i;
        cstr_state_t sl[5];
        int n = cstr_find_steady_states(c_in, t_in, t_j, volume, flow_i,
                                        reactions, n_rxn, n_species, props,
                                        ua, sl, max_ss);
        n_ss_out[i] = n;
        for (int s = 0; s < n && s < max_ss; s++)
            temp_out[i * max_ss + s] = sl[s].temperature;
    }
}

/* ========== L5: Integration & Linearization ========== */

void cstr_euler_step(cstr_state_t *state, const double *c_in, double t_in,
                     const reaction_t *reactions, int n_rxn, int n_species,
                     const thermo_props_t *props, double dt) {
    if (!state || !c_in || !reactions || !props) return;
    if (dt <= 0.0) return;
    double dcdt[16], dTdt;
    dTdt = cstr_full_derivative(state, c_in, t_in, n_species,
                                reactions, n_rxn, props, dcdt);
    for (int i = 0; i < n_species && i < 16; i++) {
        state->concentrations[i] += dt * dcdt[i];
        if (state->concentrations[i] < 0) state->concentrations[i] = 0;
    }
    state->temperature += dt * dTdt;
    state->time_stamp_us += (uint64_t)(dt * 1e6);
}

void cstr_rk4_step(cstr_state_t *state, const double *c_in, double t_in,
                   const reaction_t *reactions, int n_rxn, int n_species,
                   const thermo_props_t *props, double dt) {
    if (!state || !c_in || !reactions || !props) return;
    if (dt <= 0.0) return;
    int ns = n_species;
    cstr_state_t tmp = *state;

    /* k1 */
    double k1_c[16], k1_T;
    k1_T = cstr_full_derivative(&tmp, c_in, t_in, ns, reactions, n_rxn, props, k1_c);

    /* k2 */
    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + 0.5 * dt * k1_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + 0.5 * dt * k1_T;
    double k2_c[16], k2_T;
    k2_T = cstr_full_derivative(&tmp, c_in, t_in, ns, reactions, n_rxn, props, k2_c);

    /* k3 */
    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + 0.5 * dt * k2_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + 0.5 * dt * k2_T;
    double k3_c[16], k3_T;
    k3_T = cstr_full_derivative(&tmp, c_in, t_in, ns, reactions, n_rxn, props, k3_c);

    /* k4 */
    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + dt * k3_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + dt * k3_T;
    double k4_c[16], k4_T;
    k4_T = cstr_full_derivative(&tmp, c_in, t_in, ns, reactions, n_rxn, props, k4_c);

    /* combine */
    double dt6 = dt / 6.0;
    for (int i = 0; i < ns; i++) {
        state->concentrations[i] += dt6 * (k1_c[i] + 2*k2_c[i] + 2*k3_c[i] + k4_c[i]);
        if (state->concentrations[i] < 0) state->concentrations[i] = 0;
    }
    state->temperature += dt6 * (k1_T + 2*k2_T + 2*k3_T + k4_T);
    state->time_stamp_us += (uint64_t)(dt * 1e6);
}

void batch_rk4_step(batch_state_t *state, const reaction_t *reactions,
                    int n_rxn, const thermo_props_t *props, double dt) {
    if (!state || !reactions || !props) return;
    if (dt <= 0.0) return;
    int ns = state->n_species;
    batch_state_t tmp = *state;

    double k1_c[16], k1_T;
    k1_T = batch_full_derivative(&tmp, reactions, n_rxn, props, k1_c);

    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + 0.5 * dt * k1_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + 0.5 * dt * k1_T;
    double k2_c[16], k2_T;
    k2_T = batch_full_derivative(&tmp, reactions, n_rxn, props, k2_c);

    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + 0.5 * dt * k2_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + 0.5 * dt * k2_T;
    double k3_c[16], k3_T;
    k3_T = batch_full_derivative(&tmp, reactions, n_rxn, props, k3_c);

    for (int i = 0; i < ns; i++) {
        tmp.concentrations[i] = state->concentrations[i] + dt * k3_c[i];
        if (tmp.concentrations[i] < 0) tmp.concentrations[i] = 0;
    }
    tmp.temperature = state->temperature + dt * k3_T;
    double k4_c[16], k4_T;
    k4_T = batch_full_derivative(&tmp, reactions, n_rxn, props, k4_c);

    double dt6 = dt / 6.0;
    for (int i = 0; i < ns; i++) {
        state->concentrations[i] += dt6 * (k1_c[i] + 2*k2_c[i] + 2*k3_c[i] + k4_c[i]);
        if (state->concentrations[i] < 0) state->concentrations[i] = 0;
    }
    state->temperature += dt6 * (k1_T + 2*k2_T + 2*k3_T + k4_T);
    state->current_time += dt;
}

void cstr_linearize(const cstr_state_t *state, const double *c_in,
                    double t_in, const reaction_t *reactions, int n_rxn,
                    int n_species, const thermo_props_t *props,
                    double *A_out, double *B_out) {
    if (!state || !c_in || !reactions || !props || !A_out || !B_out) return;
    int n = n_species + 1;
    double eps = 1e-6;
    cstr_state_t pert;

    /* A matrix via central difference */
    for (int col = 0; col < n; col++) {
        pert = *state;
        if (col < n_species) pert.concentrations[col] += eps;
        else pert.temperature += eps;
        double dcdt_p[16], dTdt_p;
        dTdt_p = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_p);

        pert = *state;
        if (col < n_species) pert.concentrations[col] -= eps;
        else pert.temperature -= eps;
        double dcdt_m[16], dTdt_m;
        dTdt_m = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_m);

        double de = 2.0 * eps;
        for (int row = 0; row < n_species; row++)
            A_out[row * n + col] = (dcdt_p[row] - dcdt_m[row]) / de;
        A_out[n_species * n + col] = (dTdt_p - dTdt_m) / de;
    }

    /* B matrix (w.r.t. T_j) */
    pert = *state; pert.coolant_temp += eps;
    double dcdt_p[16], dTdt_p;
    dTdt_p = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_p);
    pert = *state; pert.coolant_temp -= eps;
    double dcdt_m[16], dTdt_m;
    dTdt_m = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_m);
    double de = 2.0 * eps;
    for (int row = 0; row < n_species; row++)
        B_out[row] = (dcdt_p[row] - dcdt_m[row]) / de;
    B_out[n_species] = (dTdt_p - dTdt_m) / de;
}

void cstr_linearize_full(const cstr_state_t *state, const double *c_in,
                         double t_in, const reaction_t *reactions, int n_rxn,
                         int n_species, const thermo_props_t *props,
                         double *A_out, double *B_out) {
    if (!state || !c_in || !reactions || !props || !A_out || !B_out) return;
    int n = n_species + 1;
    double eps = 1e-6;
    cstr_state_t pert;

    /* A matrix */
    for (int col = 0; col < n; col++) {
        pert = *state;
        if (col < n_species) pert.concentrations[col] += eps;
        else pert.temperature += eps;
        double dcdt_p[16], dTdt_p;
        dTdt_p = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_p);
        pert = *state;
        if (col < n_species) pert.concentrations[col] -= eps;
        else pert.temperature -= eps;
        double dcdt_m[16], dTdt_m;
        dTdt_m = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_m);
        double de = 2.0 * eps;
        for (int row = 0; row < n; row++) {
            if (row < n_species) A_out[row * n + col] = (dcdt_p[row] - dcdt_m[row]) / de;
            else A_out[row * n + col] = (dTdt_p - dTdt_m) / de;
        }
    }

    /* Column 0: df/dT_j */
    pert = *state; pert.coolant_temp += eps;
    double dcdt_p1[16], dTdt_p1;
    dTdt_p1 = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_p1);
    pert = *state; pert.coolant_temp -= eps;
    double dcdt_m1[16], dTdt_m1;
    dTdt_m1 = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_m1);
    double de = 2.0 * eps;
    for (int row = 0; row < n; row++) {
        if (row < n_species) B_out[row * 2 + 0] = (dcdt_p1[row] - dcdt_m1[row]) / de;
        else B_out[row * 2 + 0] = (dTdt_p1 - dTdt_m1) / de;
    }

    /* Column 1: df/dF */
    pert = *state; pert.feed_flow += eps;
    double dcdt_p2[16], dTdt_p2;
    dTdt_p2 = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_p2);
    pert = *state; pert.feed_flow -= eps;
    double dcdt_m2[16], dTdt_m2;
    dTdt_m2 = cstr_full_derivative(&pert, c_in, t_in, n_species, reactions, n_rxn, props, dcdt_m2);
    for (int row = 0; row < n; row++) {
        if (row < n_species) B_out[row * 2 + 1] = (dcdt_p2[row] - dcdt_m2[row]) / de;
        else B_out[row * 2 + 1] = (dTdt_p2 - dTdt_m2) / de;
    }
}

void cstr_transfer_function(const cstr_state_t *state,
                            const reaction_t *reactions, int n_rxn,
                            int n_species, const thermo_props_t *props,
                            double *gain_out, double *tau_out, double *delay_out) {
    if (!state || !reactions || !props || !gain_out || !tau_out || !delay_out) return;
    int n = n_species + 1;
    double A[289], B[34];
    cstr_linearize_full(state, state->concentrations, state->temperature,
                        reactions, n_rxn, n_species, props, A, B);
    /* Steady-state gain: Kp = -C * A^{-1} * B_0 */
    double A_copy[289], b[17];
    for (int i = 0; i < n*n; i++) A_copy[i] = A[i];
    for (int i = 0; i < n; i++) b[i] = -B[i * 2 + 0];
    /* Simple Gaussian elimination for small system */
    double x_ss[17] = {0};
    int ok = 1;
    for (int k = 0; k < n && ok; k++) {
        int pivot = k;
        for (int i = k+1; i < n; i++)
            if (fabs(A_copy[i*n+k]) > fabs(A_copy[pivot*n+k])) pivot = i;
        if (fabs(A_copy[pivot*n+k]) < 1e-12) { ok = 0; break; }
        if (pivot != k) {
            for (int j = 0; j < n; j++) { double t = A_copy[k*n+j]; A_copy[k*n+j] = A_copy[pivot*n+j]; A_copy[pivot*n+j] = t; }
            double t = b[k]; b[k] = b[pivot]; b[pivot] = t;
        }
        for (int i = k+1; i < n; i++) {
            double factor = A_copy[i*n+k] / A_copy[k*n+k];
            for (int j = k; j < n; j++) A_copy[i*n+j] -= factor * A_copy[k*n+j];
            b[i] -= factor * b[k];
        }
    }
    if (ok) {
        for (int i = n-1; i >= 0; i--) {
            double sum = b[i];
            for (int j = i+1; j < n; j++) sum -= A_copy[i*n+j] * x_ss[j];
            x_ss[i] = sum / A_copy[i*n+i];
        }
        *gain_out = x_ss[n_species];
    } else *gain_out = 1.0;

    /* Time constant from dominant diagonal */
    double dom = -1.0;
    for (int i = 0; i < n; i++)
        if (A[i*n+i] < dom) dom = A[i*n+i];
    *tau_out = (dom < -1e-10) ? -1.0/dom : 100.0;

    /* Dead time (Skogestad half-rule) */
    double ss = 0;
    for (int i = 0; i < n; i++)
        if (A[i*n+i] < -1e-10 && (-1.0/A[i*n+i]) < *tau_out * 0.5)
            ss += (-1.0 / A[i*n+i]);
    *delay_out = ss / 2.0;
}

double temperature_sensitivity(const reaction_t *reaction, double temp) {
    if (!reaction || temp <= 0) return 0;
    double ea = reaction->activation_energy * 1000.0;
    return ea / (GAS_CONSTANT * temp * temp);
}

double max_safe_temperature(const reaction_t *reaction, double c0,
                            const thermo_props_t *props, double ua, double t_j) {
    if (!reaction || !props) return -1.0;
    if (props->density <= 0 || props->heat_capacity <= 0) return -1.0;
    double ea = reaction->activation_energy * 1000.0;
    double dh = -reaction->heat_of_reaction * 1000.0;
    double Tl = 300.0, Th = 800.0, Tt;
    int conv = 0;
    for (int it = 0; it < 50; it++) {
        Tt = (Tl + Th) / 2.0;
        double k = arrhenius_rate(reaction->pre_exponential, ea, Tt);
        double drdT = k * ea / (GAS_CONSTANT * Tt * Tt);
        double dQg = dh * c0 * drdT, dQr = ua;
        if (fabs(dQg - dQr) < 1e-6) { conv = 1; break; }
        if (dQg > dQr) Th = Tt; else Tl = Tt;
    }
    return conv ? Tt : -1.0;
}

/* ========== L6: Canonical Reactor Systems ========== */

void cstr_init_standard(cstr_state_t *state, double volume, double flow) {
    if (!state) return;
    memset(state, 0, sizeof(cstr_state_t));
    state->volume = volume;
    state->feed_flow = flow;
    state->n_species = 2;
    state->temperature = 350.0;
    state->coolant_temp = 340.0;
    state->heat_transfer_ua = 5000.0;
    state->concentrations[0] = 500.0;
    state->concentrations[1] = 0.0;
}

void cstr_init_van_de_vusse(cstr_state_t *state, reaction_t *reactions) {
    if (!state || !reactions) return;
    memset(state, 0, sizeof(cstr_state_t));
    state->volume = 0.01;
    state->feed_flow = 2.365e-5;
    state->n_species = 4;
    state->temperature = 387.55;
    state->coolant_temp = 385.0;
    state->heat_transfer_ua = 85.0;
    state->concentrations[0] = 5100.0;

    memset(&reactions[0], 0, sizeof(reaction_t));
    strcpy(reactions[0].name, "A_to_B");
    reactions[0].order = REACTION_FIRST_ORDER;
    reactions[0].stoichiometry[0] = -1.0;
    reactions[0].stoichiometry[1] = 1.0;
    reactions[0].pre_exponential = 1.287e12;
    reactions[0].activation_energy = 83.6;
    reactions[0].heat_of_reaction = -41.8;
    reactions[0].n_reactants = 1;
    reactions[0].n_products = 1;

    memset(&reactions[1], 0, sizeof(reaction_t));
    strcpy(reactions[1].name, "B_to_C");
    reactions[1].order = REACTION_FIRST_ORDER;
    reactions[1].stoichiometry[1] = -1.0;
    reactions[1].stoichiometry[2] = 1.0;
    reactions[1].pre_exponential = 2.129e10;
    reactions[1].activation_energy = 83.6;
    reactions[1].heat_of_reaction = -20.9;
    reactions[1].n_reactants = 1;
    reactions[1].n_products = 1;

    memset(&reactions[2], 0, sizeof(reaction_t));
    strcpy(reactions[2].name, "2A_to_D");
    reactions[2].order = REACTION_SECOND_ORDER;
    reactions[2].stoichiometry[0] = -2.0;
    reactions[2].stoichiometry[3] = 1.0;
    reactions[2].pre_exponential = 1.431e9;
    reactions[2].activation_energy = 62.7;
    reactions[2].heat_of_reaction = -62.7;
    reactions[2].n_reactants = 1;
    reactions[2].n_products = 1;
}

void cstr_init_ph_neutralization(cstr_state_t *state, reaction_t *reactions) {
    if (!state || !reactions) return;
    memset(state, 0, sizeof(cstr_state_t));
    state->volume = 1.0;
    state->feed_flow = 0.001;
    state->n_species = 4;
    state->temperature = 298.15;
    state->coolant_temp = 298.15;
    state->heat_transfer_ua = 0.0;

    memset(&reactions[0], 0, sizeof(reaction_t));
    strcpy(reactions[0].name, "neutralization");
    reactions[0].order = REACTION_SECOND_ORDER;
    reactions[0].stoichiometry[0] = -1.0;
    reactions[0].stoichiometry[1] = -1.0;
    reactions[0].stoichiometry[2] = 1.0;
    reactions[0].stoichiometry[3] = 1.0;
    reactions[0].pre_exponential = 1.0e11;
    reactions[0].activation_energy = 12.5;
    reactions[0].heat_of_reaction = -57.3;
    reactions[0].n_reactants = 2;
    reactions[0].n_products = 2;
}

void cstr_init_polymerization(cstr_state_t *state, reaction_t *reactions) {
    if (!state || !reactions) return;
    memset(state, 0, sizeof(cstr_state_t));
    state->volume = 5.0;
    state->feed_flow = 0.005;
    state->n_species = 4;
    state->temperature = 350.0;
    state->coolant_temp = 340.0;
    state->heat_transfer_ua = 25000.0;

    memset(&reactions[0], 0, sizeof(reaction_t));
    strcpy(reactions[0].name, "initiator_decomp");
    reactions[0].order = REACTION_FIRST_ORDER;
    reactions[0].stoichiometry[0] = -1.0;
    reactions[0].pre_exponential = 1.0e14;
    reactions[0].activation_energy = 125.0;
    reactions[0].heat_of_reaction = -80.0;
    reactions[0].n_reactants = 1;

    memset(&reactions[1], 0, sizeof(reaction_t));
    strcpy(reactions[1].name, "propagation");
    reactions[1].order = REACTION_SECOND_ORDER;
    reactions[1].stoichiometry[1] = -1.0;
    reactions[1].stoichiometry[3] = 1.0;
    reactions[1].pre_exponential = 2.0e7;
    reactions[1].activation_energy = 30.0;
    reactions[1].heat_of_reaction = -55.0;
    reactions[1].n_reactants = 2;

    memset(&reactions[2], 0, sizeof(reaction_t));
    strcpy(reactions[2].name, "termination");
    reactions[2].order = REACTION_SECOND_ORDER;
    reactions[2].pre_exponential = 1.0e9;
    reactions[2].activation_energy = 5.0;
    reactions[2].heat_of_reaction = 0.0;
    reactions[2].n_reactants = 1;

    memset(&reactions[3], 0, sizeof(reaction_t));
    strcpy(reactions[3].name, "chain_transfer");
    reactions[3].order = REACTION_SECOND_ORDER;
    reactions[3].stoichiometry[2] = -1.0;
    reactions[3].pre_exponential = 5.0e5;
    reactions[3].activation_energy = 40.0;
    reactions[3].heat_of_reaction = 0.0;
    reactions[3].n_reactants = 2;
}

void pfr_init_ethylene_cracker(pfr_state_t *pfr, int n_segments,
                               double length, double diameter,
                               const double *feed_conc, int n_species) {
    if (!pfr || !feed_conc) return;
    memset(pfr, 0, sizeof(pfr_state_t));
    pfr->n_segments = n_segments;
    pfr->n_species = n_species;
    pfr->length = length;
    pfr->diameter = diameter;
    pfr->velocity = 200.0;
    pfr->jacket_temp = 1300.0;
    pfr->heat_transfer_ua = 80000.0;
    pfr->axial_dispersion = 0.001;
    pfr->pressure_drop_coeff = 0.02;

    pfr->concentrations = (double*)calloc(n_segments * n_species, sizeof(double));
    pfr->temperature = (double*)calloc(n_segments, sizeof(double));
    pfr->pressure = (double*)calloc(n_segments, sizeof(double));

    if (pfr->concentrations && pfr->temperature && pfr->pressure) {
        for (int i = 0; i < n_species; i++)
            pfr->concentrations[i] = feed_conc[i];
        pfr->temperature[0] = 900.0;
        pfr->pressure[0] = 300000.0;
        for (int s = 1; s < n_segments; s++) {
            for (int i = 0; i < n_species; i++)
                pfr->concentrations[s * n_species + i] = feed_conc[i];
            pfr->temperature[s] = 900.0;
            pfr->pressure[s] = 300000.0 - s * 5000.0;
        }
    }
}

/* ========== L8: Advanced Reactor Topics ========== */

double catalyst_activity(double a0, double kd, double time) {
    if (a0 < 0) return 0;
    if (kd <= 0 || time < 0) return a0;
    return a0 * exp(-kd * time);
}

double catalyst_effectiveness(double thiele_modulus) {
    if (thiele_modulus <= 0) return 1.0;
    if (thiele_modulus > 100.0) return 1.0 / thiele_modulus;
    double p3 = 3.0 * thiele_modulus;
    double th = tanh(p3);
    return (1.0 / thiele_modulus) * (1.0 / th - 1.0 / p3);
}

double thiele_modulus(double rate_constant, double diffusivity, double char_length) {
    if (diffusivity <= 0) return 1e10;
    if (rate_constant <= 0) return 0;
    return char_length * sqrt(rate_constant / diffusivity);
}

double weisz_prater_criterion(double effectiveness, double thiele_mod) {
    return effectiveness * thiele_mod * thiele_mod;
}

double critical_semenov(int geometry) {
    switch (geometry) {
    case 0: return 0.878;
    case 1: return 2.000;
    case 2: return 3.322;
    default: return 2.000;
    }
}

double reaction_selectivity(const double *rates, int n_rxn, int desired_idx) {
    if (!rates || n_rxn <= 0 || desired_idx < 0 || desired_idx >= n_rxn) return 0;
    double total = 0;
    for (int i = 0; i < n_rxn; i++) total += fabs(rates[i]);
    return (total < 1e-15) ? 0 : fabs(rates[desired_idx]) / total;
}

double reactor_yield(double conversion, double selectivity) {
    if (conversion < 0 || conversion > 1.0) return 0;
    if (selectivity < 0 || selectivity > 1.0) return 0;
    return conversion * selectivity;
}
