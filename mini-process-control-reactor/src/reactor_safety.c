/**
 * @file reactor_safety.c
 * @brief Reactor safety analysis implementations
 * Implements Semenov theory, runaway detection, LOPA, HAZOP, SIL, relief sizing.
 */
#include "reactor_safety.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define GAS_CONSTANT 8.314

/* ========== L4: Thermal Runaway Theory ========== */

double compute_semenov(const reaction_t *reaction, double c0, double t0,
                       double tau, const thermo_props_t *props) {
    return semenov_number(reaction, c0, t0, tau, props);
}

double frank_kamenetskii_delta(int geometry) {
    return critical_semenov(geometry);
}

double critical_ambient_temp(const reaction_t *reaction, double c0,
                             const thermo_props_t *props, double ua) {
    if (!reaction || !props) return -1.0;
    double ea = reaction->activation_energy * 1000.0;
    double dh = -reaction->heat_of_reaction * 1000.0;
    double rhoCp = props->density * props->heat_capacity;
    double psi_crit = 0.368;
    /* Solve: dh*c0*ea*k(Ta)/(rhoCp*R*Ta^2) = psi_crit * ua / (V*rhoCp) */
    double Tl = 250.0, Th = 800.0, Tt;
    for (int it = 0; it < 60; it++) {
        Tt = (Tl + Th) / 2.0;
        double kt = arrhenius_rate(reaction->pre_exponential, ea, Tt);
        double psi = (dh * c0 * ea * kt) / (rhoCp * GAS_CONSTANT * Tt * Tt);
        if (psi > psi_crit) Th = Tt; else Tl = Tt;
        if (Th - Tl < 0.1) break;
    }
    return Tt;
}

double time_to_maximum_rate(const reaction_t *reaction, double c0,
                            double t0, const thermo_props_t *props) {
    /* TMRad = (rho*Cp*R*T0^2) / (q0 * Ea)
       where q0 = (-dH)*k(T0)*C0
       Reference: Townsend & Tou (1980) Thermochimica Acta */
    if (!reaction || !props) return 1e10;
    if (t0 <= 0) return 1e10;
    double ea = reaction->activation_energy * 1000.0;
    double dh = -reaction->heat_of_reaction * 1000.0;
    double rhoCp = props->density * props->heat_capacity;
    double k0 = arrhenius_rate(reaction->pre_exponential, ea, t0);
    double q0 = dh * k0 * c0;
    if (q0 <= 0) return 1e10;
    return (rhoCp * GAS_CONSTANT * t0 * t0) / (q0 * ea);
}

double adiabatic_temp_rise(const reaction_t *reaction, double c0,
                           const thermo_props_t *props) {
    if (!reaction || !props) return 0;
    double dh = -reaction->heat_of_reaction * 1000.0;
    double rhoCp = props->density * props->heat_capacity;
    if (rhoCp <= 0) return 0;
    return dh * c0 / rhoCp;
}

double runaway_risk_index(double semenov, double tm_ratio,
                          double temp_margin, double press_margin) {
    /* Composite index (0-100) combining multiple risk factors */
    double score = 0;
    if (semenov > 0.368) score += 40.0 * (semenov - 0.368) / 3.0;
    else score += 40.0 * semenov / 0.368;
    double tm_factor = 1.0 / (1.0 + tm_ratio);
    score += 30.0 * tm_factor;
    double temp_factor = (temp_margin < 100) ? (1.0 - temp_margin/100.0) : 0;
    score += 15.0 * temp_factor;
    double press_factor = (press_margin < 100000) ? (1.0 - press_margin/100000.0) : 0;
    score += 15.0 * press_factor;
    if (score > 100) score = 100;
    if (score < 0) score = 0;
    return score;
}

/* ========== L7: Safety System Functions ========== */

void safety_state_init(reactor_safety_state_t *state, const safety_limits_t *limits) {
    if (!state || !limits) return;
    memset(state, 0, sizeof(reactor_safety_state_t));
    memcpy(&state->limits, limits, sizeof(safety_limits_t));
    state->runaway_level = RUNAWAY_SAFE;
}

void safety_state_update(reactor_safety_state_t *state,
                         double temp, double temp_rate,
                         double pressure, const double *conc, int n_conc) {
    if (!state) return;
    state->current_temp = temp;
    state->current_temp_rate = temp_rate;
    state->current_pressure = pressure;
    for (int i = 0; i < n_conc && i < 8; i++) state->current_conc[i] = conc[i];
    state->safety_margin_temp = state->limits.max_temperature - temp;
    state->safety_margin_pressure = state->limits.max_pressure - pressure;
    state->runaway_level = runaway_assessment(state);
}

runaway_level_t runaway_assessment(const reactor_safety_state_t *state) {
    if (!state) return RUNAWAY_SAFE;
    int flags = 0;
    if (state->current_temp > state->limits.emergency_shutdown_temp) flags += 8;
    if (state->current_temp > state->limits.quench_activation_temp) flags += 4;
    if (state->current_temp > state->limits.max_temperature) flags += 2;
    if (state->current_temp_rate > state->limits.max_temperature_rate) flags += 1;
    if (flags >= 8) return RUNAWAY_INESCAPABLE;
    if (flags >= 4) return RUNAWAY_CRITICAL;
    if (flags >= 1) return RUNAWAY_WARNING;
    return RUNAWAY_SAFE;
}

int quench_needed(const reactor_safety_state_t *state) {
    if (!state) return 0;
    return (state->runaway_level >= RUNAWAY_CRITICAL) ? 1 : 0;
}

safety_integrity_level_t required_sil(double freq, double conseq,
                                       int exposure, int avoidability) {
    /* Simplified SIL determination per IEC 61511 */
    double risk = freq * conseq * exposure / (double)(avoidability + 1);
    if (risk > 1e-3) return SIL_4;
    if (risk > 1e-4) return SIL_3;
    if (risk > 1e-5) return SIL_2;
    if (risk > 1e-6) return SIL_1;
    return SIL_NONE;
}

double sil_pfd(safety_integrity_level_t sil) {
    switch (sil) {
    case SIL_4: return 1e-4;
    case SIL_3: return 1e-3;
    case SIL_2: return 1e-2;
    case SIL_1: return 1e-1;
    default: return 1.0;
    }
}

double sil_rrf(safety_integrity_level_t sil) {
    double pfd = sil_pfd(sil);
    return (pfd > 0) ? 1.0 / pfd : 1e10;
}

double lopa_risk(double init_freq, const double *barrier_pfds, int n,
                 double consequence) {
    double mitigated_freq = init_freq;
    for (int i = 0; i < n; i++)
        mitigated_freq *= barrier_pfds[i];
    return mitigated_freq * consequence;
}

int hazop_deviation_check(double actual, double design, double tol,
                          const char *guideword) {
    if (!guideword) return 0;
    double dev = fabs(actual - design);
    if (dev <= tol) return 0;
    /* Guideword-based severity */
    if (strcmp(guideword, "NO") == 0 || strcmp(guideword, "NONE") == 0)
        return (actual < 1e-10) ? 3 : 1;
    if (strcmp(guideword, "MORE") == 0 || strcmp(guideword, "HIGH") == 0)
        return (actual > design) ? 2 : 0;
    if (strcmp(guideword, "LESS") == 0 || strcmp(guideword, "LOW") == 0)
        return (actual < design) ? 2 : 0;
    if (strcmp(guideword, "REVERSE") == 0)
        return (actual * design < 0) ? 4 : 0;
    return (dev > tol) ? 1 : 0;
}

double relief_valve_area(double mass_flow, double Cd, double Pset,
                         double Pback, double T, double Mw, double Z) {
    /* API 520 relief valve sizing for critical flow */
    if (Cd <= 0 || Pset <= 0 || Mw <= 0) return 0;
    double k = 1.3; /* Cp/Cv for typical process fluid */
    double P1 = Pset * 1.1; /* relieving pressure (110% of set) */
    double crit_ratio = pow(2.0 / (k + 1.0), k / (k - 1.0));
    double Pb_ratio = Pback / P1;
    double C = 520.0 * sqrt(k * pow(2.0/(k+1.0), (k+1.0)/(k-1.0)));
    double Kb = (Pb_ratio > crit_ratio) ? 1.0 - 0.5 * (Pb_ratio - crit_ratio) / (1.0 - crit_ratio) : 1.0;
    if (Kb < 0.5) Kb = 0.5;
    return mass_flow / (Cd * C * Kb * P1 * sqrt(Mw / (T * Z)));
}

double dow_fire_explosion_index(double MF, double GPH, double SPH) {
    /* Dow Fire & Explosion Index (simplified) */
    double F1 = GPH; /* General Process Hazards */
    double F2 = SPH; /* Special Process Hazards */
    double F3 = F1 * F2;
    return MF * F3;
}

double sif_availability(double pfd_s, double pfd_ls, double pfd_fe, int voting) {
    /* SIF availability (1oo1, 1oo2, 2oo3 architectures) */
    double pfd_total = pfd_s + pfd_ls + pfd_fe;
    switch (voting) {
    case 1: return 1.0 - pfd_total; /* 1oo1 */
    case 2: { /* 1oo2 */
        double pfd_ind = pfd_total;
        return 1.0 - pfd_ind * pfd_ind;
    }
    case 3: { /* 2oo3 */
        double p = pfd_total;
        return 1.0 - (3*p*p - 2*p*p*p);
    }
    case 4: return 1.0 - pfd_total * pfd_total; /* 2oo4 */
    default: return 1.0 - pfd_total;
    }
}

double emergency_depress_time(double V, double P0, double Pt, double Cv,
                              double Mw, double T) {
    /* Time to depressurize from P0 to Pt through a valve
       Based on orifice flow equation for compressible gas */
    if (Cv <= 0 || P0 <= Pt || Mw <= 0 || T <= 0) return -1;
    double R = 8314.0; /* J/(kmol*K) */
    double k = 1.3;
    double rho0 = P0 * Mw / (R * T);
    double Q = Cv * 1.156e-5 * P0 * sqrt(k * Mw / T);
    double m0 = V * rho0;
    double mt = V * Pt * Mw / (R * T);
    if (Q <= 0) return -1;
    return (m0 - mt) / (Q * rho0) * 2.0;
}
