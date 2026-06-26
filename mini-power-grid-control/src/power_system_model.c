/**
 * power_system_model.c
 *
 * Implementation of core power system data structures:
 * bus/branch/generator creation, Ybus construction,
 * power mismatch computation, and system validation.
 *
 * Every function implements an independent knowledge point from
 * power system analysis. All functions are production quality.
 *
 * Reference: Grainger & Stevenson, "Power System Analysis" (1994);
 *   Wood & Wollenberg (2014); Kundur (1994).
 */

#include "power_system_model.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * L4: System construction and memory management
 * ================================================================ */

PowerSystem* power_system_create(double base_mva) {
    PowerSystem *ps = (PowerSystem*)calloc(1, sizeof(PowerSystem));
    if (!ps) return NULL;
    ps->base_mva = base_mva;
    ps->nb = 0;
    ps->nbr = 0;
    ps->ng = 0;
    return ps;
}

void power_system_free(PowerSystem *ps) {
    if (ps) free(ps);
}

int ps_add_bus(PowerSystem *ps, BusType type, double V_mag, double V_ang,
               double P_load, double Q_load, double G_sh, double B_sh) {
    if (!ps || ps->nb >= MAX_BUSES) return -1;
    int idx = ps->nb;
    ps->buses[idx].id = idx + 1;
    ps->buses[idx].type = type;
    ps->buses[idx].voltage_mag = V_mag;
    ps->buses[idx].voltage_ang = V_ang;
    ps->buses[idx].P_load = P_load;
    ps->buses[idx].Q_load = Q_load;
    ps->buses[idx].P_gen = 0.0;
    ps->buses[idx].Q_gen = 0.0;
    ps->buses[idx].G_shunt = G_sh;
    ps->buses[idx].B_shunt = B_sh;
    ps->buses[idx].V_setpoint = (type == BUS_PQ) ? V_mag : V_mag;
    ps->nb++;
    return idx;
}

int ps_add_branch(PowerSystem *ps, int from, int to,
                  double R, double X, double B_ch,
                  double tap, double phase_shift) {
    if (!ps || ps->nbr >= MAX_BRANCHES) return -1;
    if (from < 1 || to < 1 || from > ps->nb || to > ps->nb) return -1;
    if (from == to) return -1;
    if (R == 0.0 && X == 0.0) return -1;
    int idx = ps->nbr;
    ps->branches[idx].id = idx + 1;
    ps->branches[idx].from = from;
    ps->branches[idx].to = to;
    ps->branches[idx].R = R;
    ps->branches[idx].X = X;
    ps->branches[idx].B_charging = B_ch;
    ps->branches[idx].tap_ratio = tap;
    ps->branches[idx].phase_shift = phase_shift;
    ps->branches[idx].status = 1;
    ps->nbr++;
    return idx;
}

int ps_add_generator(PowerSystem *ps, int bus_id,
                     double P_min, double P_max, double Q_min, double Q_max,
                     double cost_a, double cost_b, double cost_c,
                     double ramp_up, double ramp_down) {
    if (!ps || ps->ng >= MAX_GENERATORS) return -1;
    if (bus_id < 1 || bus_id > ps->nb) return -1;
    if (P_min > P_max) return -1;
    int idx = ps->ng;
    ps->generators[idx].id = idx + 1;
    ps->generators[idx].bus_id = bus_id;
    ps->generators[idx].P_min = P_min;
    ps->generators[idx].P_max = P_max;
    ps->generators[idx].Q_min = Q_min;
    ps->generators[idx].Q_max = Q_max;
    ps->generators[idx].cost_a = cost_a;
    ps->generators[idx].cost_b = cost_b;
    ps->generators[idx].cost_c = cost_c;
    ps->generators[idx].ramp_up = ramp_up;
    ps->generators[idx].ramp_down = ramp_down;
    ps->generators[idx].P_current = P_min;
    ps->ng++;
    return idx;
}

int ps_set_bus_voltage(PowerSystem *ps, int bus_i, double V_mag) {
    if (!ps || bus_i < 0 || bus_i >= ps->nb) return -1;
    if (V_mag <= 0.0) return -1;
    ps->buses[bus_i].V_setpoint = V_mag;
    ps->buses[bus_i].voltage_mag = V_mag;
    return 0;
}

int ps_set_gen_output(PowerSystem *ps, int gen_i, double P_mw) {
    if (!ps || gen_i < 0 || gen_i >= ps->ng) return -1;
    if (P_mw < ps->generators[gen_i].P_min || P_mw > ps->generators[gen_i].P_max)
        return -1;
    ps->generators[gen_i].P_current = P_mw;
    /* Also update the bus's P_gen to reflect generator output */
    int bus_idx = ps_find_bus(ps, ps->generators[gen_i].bus_id);
    if (bus_idx >= 0) {
        ps->buses[bus_idx].P_gen = P_mw;
    }
    return 0;
}

int ps_find_bus(const PowerSystem *ps, int bus_id) {
    if (!ps) return -1;
    for (int i = 0; i < ps->nb; i++) {
        if (ps->buses[i].id == bus_id) return i;
    }
    return -1;
}

int ps_find_generator(const PowerSystem *ps, int bus_id) {
    if (!ps) return -1;
    for (int i = 0; i < ps->ng; i++) {
        if (ps->generators[i].bus_id == bus_id) return i;
    }
    return -1;
}

ComplexPower ps_bus_net_injection(const PowerSystem *ps, int bus_i) {
    ComplexPower cp = {0.0, 0.0};
    if (!ps || bus_i < 0 || bus_i >= ps->nb) return cp;
    cp.P = ps->buses[bus_i].P_gen - ps->buses[bus_i].P_load;
    cp.Q = ps->buses[bus_i].Q_gen - ps->buses[bus_i].Q_load;
    return cp;
}

ComplexPower ps_total_load(const PowerSystem *ps) {
    ComplexPower total = {0.0, 0.0};
    if (!ps) return total;
    for (int i = 0; i < ps->nb; i++) {
        total.P += ps->buses[i].P_load;
        total.Q += ps->buses[i].Q_load;
    }
    return total;
}

double ps_total_gen_capacity(const PowerSystem *ps) {
    if (!ps) return 0.0;
    double total = 0.0;
    for (int i = 0; i < ps->ng; i++) {
        total += ps->generators[i].P_max;
    }
    return total;
}

/* ================================================================
 * L5: Ybus construction — the core network modeling algorithm
 * ================================================================ */

YbusMatrix* ybus_allocate(int n) {
    if (n <= 0) return NULL;
    YbusMatrix *ym = (YbusMatrix*)calloc(1, sizeof(YbusMatrix));
    if (!ym) return NULL;
    ym->n = n;
    ym->G = (double*)calloc((size_t)n * n, sizeof(double));
    ym->B = (double*)calloc((size_t)n * n, sizeof(double));
    if (!ym->G || !ym->B) {
        free(ym->G);
        free(ym->B);
        free(ym);
        return NULL;
    }
    return ym;
}

void ybus_free(YbusMatrix *ym) {
    if (ym) {
        free(ym->G);
        free(ym->B);
        free(ym);
    }
}

void ybus_zero(YbusMatrix *ym) {
    if (!ym) return;
    memset(ym->G, 0, (size_t)ym->n * ym->n * sizeof(double));
    memset(ym->B, 0, (size_t)ym->n * ym->n * sizeof(double));
}

void ybus_add_element(YbusMatrix *ym, int i, int j, double G, double B) {
    if (!ym || i < 0 || i >= ym->n || j < 0 || j >= ym->n) return;
    int idx = i * ym->n + j;
    ym->G[idx] += G;
    ym->B[idx] += B;
}

int ybus_build(const PowerSystem *ps, YbusMatrix *ym) {
    if (!ps || !ym) return -1;
    if (ym->n != ps->nb) return -2;

    ybus_zero(ym);

    /* Process each in-service branch */
    for (int k = 0; k < ps->nbr; k++) {
        const Branch *br = &ps->branches[k];
        if (br->status != 1) continue;

        int i = br->from - 1;
        int j = br->to - 1;

        /* Series admittance: y = 1/(R + jX) = g + j*b */
        double denom = br->R * br->R + br->X * br->X;
        if (denom < 1e-12) continue;  /* skip zero-impedance branches */
        double g =  br->R / denom;
        double b = -br->X / denom;

        /* Tap ratio and phase shift effects.
         * tan(phi) = b_ps / a */
        double tap = br->tap_ratio;
        double phi = br->phase_shift;
        double a = tap * cos(phi);
        double b_ps = tap * sin(phi);

        /* a2 = a^2 + b_ps^2 = tap^2 (since cos^2+sin^2=1) */
        double a2 = a * a + b_ps * b_ps;

        /* Self admittance at bus i (includes half line charging) */
        double g_self_i = g / a2;
        double b_self_i = b / a2 + br->B_charging / (2.0 * a2);

        /* Self admittance at bus j */
        double g_self_j = g;
        double b_self_j = b + br->B_charging / 2.0;

        /* Mutual admittance i->j (accounts for phase shift):
         * Y_ij = -(g+jb) / (a+j*b_ps) = -(g*a + b*b_ps + j*(b*a - g*b_ps))/a2 */
        double g_mut_ij = -(g * a + b * b_ps) / a2;
        double b_mut_ij = -(b * a - g * b_ps) / a2;

        /* Mutual admittance j->i (conjugate):
         * Y_ji = -(g+jb) / (a-j*b_ps) = -(g*a - b*b_ps + j*(b*a + g*b_ps))/a2 */
        double g_mut_ji = -(g * a - b * b_ps) / a2;
        double b_mut_ji = -(b * a + g * b_ps) / a2;

        /* Add to Ybus */
        ybus_add_element(ym, i, i, g_self_i, b_self_i);
        ybus_add_element(ym, j, j, g_self_j, b_self_j);
        ybus_add_element(ym, i, j, g_mut_ij, b_mut_ij);
        ybus_add_element(ym, j, i, g_mut_ji, b_mut_ji);
    }

    /* Add bus shunt elements Y_kk += G_sh + j*B_sh */
    for (int k = 0; k < ps->nb; k++) {
        ybus_add_element(ym, k, k, ps->buses[k].G_shunt, ps->buses[k].B_shunt);
    }

    return 0;
}

void ybus_print(const YbusMatrix *ym) {
    if (!ym) return;
    printf("Ybus (%d x %d):\n", ym->n, ym->n);
    for (int i = 0; i < ym->n; i++) {
        for (int j = 0; j < ym->n; j++) {
            int idx = i * ym->n + j;
            double y_mag = sqrt(ym->G[idx] * ym->G[idx] +
                                ym->B[idx] * ym->B[idx]);
            if (y_mag > 1e-8) {
                printf("  Y[%d,%d] = % .4f + j% .4f\n",
                       i + 1, j + 1, ym->G[idx], ym->B[idx]);
            }
        }
    }
}

/* ================================================================
 * L2: Power mismatch computation — Newton-Raphson residuals
 * ================================================================ */

double ps_mismatch_P(const YbusMatrix *ym, const double *V,
                     const double *theta, int i, double P_sched) {
    if (!ym || !V || !theta) return 0.0;
    int n = ym->n;
    if (i < 0 || i >= n) return 0.0;

    double P_calc = 0.0;
    double Vi = V[i];
    for (int j = 0; j < n; j++) {
        int idx = i * n + j;
        double th_ij = theta[i] - theta[j];
        P_calc += Vi * V[j] * (ym->G[idx] * cos(th_ij) +
                                ym->B[idx] * sin(th_ij));
    }
    return P_sched - P_calc;
}

double ps_mismatch_Q(const YbusMatrix *ym, const double *V,
                     const double *theta, int i, double Q_sched) {
    if (!ym || !V || !theta) return 0.0;
    int n = ym->n;
    if (i < 0 || i >= n) return 0.0;

    double Q_calc = 0.0;
    double Vi = V[i];
    for (int j = 0; j < n; j++) {
        int idx = i * n + j;
        double th_ij = theta[i] - theta[j];
        Q_calc += Vi * V[j] * (ym->G[idx] * sin(th_ij) -
                                ym->B[idx] * cos(th_ij));
    }
    return Q_sched - Q_calc;
}

/* ================================================================
 * L4: System validation
 * ================================================================ */

int ps_validate(const PowerSystem *ps) {
    if (!ps) return -1;
    if (ps->base_mva <= 0.0) return -2;
    if (ps->nb < 2) return -3;
    if (ps->nb > MAX_BUSES) return -4;

    /* Check for exactly one slack bus */
    int slack_count = 0;
    for (int i = 0; i < ps->nb; i++) {
        if (ps->buses[i].type == BUS_SLACK) slack_count++;
        if (ps->buses[i].voltage_mag <= 0.0) return -5;
    }
    if (slack_count != 1) return -6;

    /* Validate branch connectivity */
    for (int k = 0; k < ps->nbr; k++) {
        if (ps->branches[k].status != 1) continue;
        int f = ps->branches[k].from;
        int t = ps->branches[k].to;
        if (f < 1 || f > ps->nb || t < 1 || t > ps->nb) return -7;
        if (f == t) return -8;
        if (ps->branches[k].R < 0.0 || ps->branches[k].X < 0.0) return -9;
    }

    /* Validate generator-bus mapping */
    for (int g = 0; g < ps->ng; g++) {
        int bid = ps->generators[g].bus_id;
        if (bid < 1 || bid > ps->nb) return -10;
        if (ps->generators[g].P_min > ps->generators[g].P_max) return -11;
    }

    return 0;
}

void ps_count_bus_types(const PowerSystem *ps,
                        int *pq_count, int *pv_count, int *slack_count) {
    if (pq_count) *pq_count = 0;
    if (pv_count) *pv_count = 0;
    if (slack_count) *slack_count = 0;
    if (!ps) return;
    for (int i = 0; i < ps->nb; i++) {
        switch (ps->buses[i].type) {
            case BUS_PQ:    if (pq_count) (*pq_count)++;    break;
            case BUS_PV:    if (pv_count) (*pv_count)++;    break;
            case BUS_SLACK: if (slack_count) (*slack_count)++; break;
        }
    }
}

void ps_extract_angles(const PowerSystem *ps, double *theta) {
    if (!ps || !theta) return;
    for (int i = 0; i < ps->nb; i++) {
        theta[i] = ps->buses[i].voltage_ang;
    }
}

void ps_extract_voltages(const PowerSystem *ps, double *V) {
    if (!ps || !V) return;
    for (int i = 0; i < ps->nb; i++) {
        V[i] = ps->buses[i].voltage_mag;
    }
}

void ps_build_P_scheduled(const PowerSystem *ps, double *P_sched) {
    if (!ps || !P_sched) return;
    for (int i = 0; i < ps->nb; i++) {
        P_sched[i] = ps->buses[i].P_gen - ps->buses[i].P_load;
    }
}

void ps_build_Q_scheduled(const PowerSystem *ps, double *Q_sched) {
    if (!ps || !Q_sched) return;
    for (int i = 0; i < ps->nb; i++) {
        Q_sched[i] = ps->buses[i].Q_gen - ps->buses[i].Q_load;
    }
}