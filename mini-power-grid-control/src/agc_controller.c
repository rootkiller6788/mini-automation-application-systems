/**
 * agc_controller.c
 *
 * Automatic Generation Control (AGC) implementation.
 * Covers Area Control Error (ACE) computation, PI-based
 * secondary frequency regulation, governor-turbine dynamics,
 * and multi-area AGC simulation.
 *
 * Every function implements one independent knowledge point
 * from power system frequency control theory.
 *
 * Reference: Kundur, "Power System Stability and Control" (1994),
 *   Ch.11; IEEE Std C37.239; NERC BAL-001-2.
 */

#include "agc_controller.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ================================================================
 * L1-L2: AGC system creation and initialization
 * ================================================================ */

AGCSystem* agc_system_create(int n_areas, double f_nominal) {
    if (n_areas <= 0) return NULL;
    AGCSystem *sys = (AGCSystem*)calloc(1, sizeof(AGCSystem));
    if (!sys) return NULL;
    sys->n_areas = n_areas;
    sys->f_nominal = f_nominal;
    sys->tie_line_K_s = 0.0;
    sys->areas = (AGCArea*)calloc((size_t)n_areas, sizeof(AGCArea));
    sys->controllers = (AGCController*)calloc((size_t)n_areas, sizeof(AGCController));
    if (!sys->areas || !sys->controllers) {
        free(sys->areas);
        free(sys->controllers);
        free(sys);
        return NULL;
    }
    return sys;
}

void agc_system_free(AGCSystem *sys) {
    if (sys) {
        free(sys->areas);
        free(sys->controllers);
        free(sys);
    }
}

void agc_area_init(AGCArea *area, double bias_B, double droop_R,
                   double inertia_H, double damping_D,
                   double P_tie_scheduled) {
    if (!area) return;
    area->bias_B = bias_B;
    area->droop_R = droop_R;
    area->inertia_H = inertia_H;
    area->damping_D = damping_D;
    area->P_tie_scheduled = P_tie_scheduled;
    area->P_tie_actual = P_tie_scheduled;
    area->delta_f = 0.0;
    area->delta_P_m = 0.0;
    area->delta_P_L = 0.0;
    area->ACE = 0.0;
}

void agc_controller_init(AGCController *ctrl, double K_p, double K_i,
                         double dt, double deadband,
                         double out_min, double out_max) {
    if (!ctrl) return;
    ctrl->K_p = K_p;
    ctrl->K_i = K_i;
    ctrl->dt = dt;
    ctrl->ace_deadband = deadband;
    ctrl->output_min = out_min;
    ctrl->output_max = out_max;
    ctrl->integral_error = 0.0;
    ctrl->output = 0.0;
}

/* ================================================================
 * L2-L3: Area Control Error (ACE) — the core feedback signal
 * ================================================================ */

double agc_compute_ACE(const AGCArea *area) {
    if (!area) return 0.0;
    /* ACE = (P_tie_actual - P_tie_scheduled) - 10 * B * delta_f */
    /* where B is in MW/0.1Hz, so multiply delta_f by 10 to get Hz->0.1Hz */
    double tie_error = area->P_tie_actual - area->P_tie_scheduled;
    double freq_error = 10.0 * area->bias_B * area->delta_f;
    return tie_error - freq_error;
}

/* ================================================================
 * L5: PI controller step with anti-windup and deadband
 * ================================================================ */

AGCStatus agc_controller_step(AGCController *ctrl, AGCArea *area) {
    if (!ctrl || !area) return AGC_NOT_CONVERGED;

    /* Compute ACE */
    double ace = agc_compute_ACE(area);
    area->ACE = ace;

    /* Deadband check */
    if (fabs(ace) < ctrl->ace_deadband) {
        return AGC_DEADBAND;
    }

    /* Proportional term */
    double P_term = ctrl->K_p * ace;

    /* Integral term with anti-windup */
    double I_term = ctrl->integral_error + ctrl->K_i * ace * ctrl->dt;
    double raw_output = P_term + I_term;

    /* Output saturation check for anti-windup */
    if (raw_output > ctrl->output_max) {
        ctrl->output = ctrl->output_max;
        /* Do not accumulate integral when saturated high */
    } else if (raw_output < ctrl->output_min) {
        ctrl->output = ctrl->output_min;
        /* Do not accumulate integral when saturated low */
    } else {
        ctrl->output = raw_output;
        /* Only update integral when not saturated (anti-windup) */
        ctrl->integral_error = I_term;
    }

    if (raw_output > ctrl->output_max || raw_output < ctrl->output_min) {
        return AGC_SATURATED;
    }

    /* Emergency frequency check */
    if (fabs(area->delta_f) > 0.5) {  /* 0.5 Hz deviation = emergency */
        return AGC_EMERGENCY;
    }

    return AGC_OK;
}

/* ================================================================
 * L4: Primary frequency response — governor droop dynamics
 * ================================================================ */

void agc_primary_response(double H, double D, double droop_R,
                          double delta_P_L, double dt,
                          double *delta_f, double *delta_P_m) {
    if (!delta_f || !delta_P_m) return;
    if (H <= 0.0 || droop_R <= 0.0) return;

    /* Swing equation for single-area primary response:
     * 2*H * d(delta_f)/dt = delta_P_m - delta_P_L - D * delta_f
     * Governor droop: delta_P_m = -(1/R) * delta_f (steady-state)
     *
     * Discrete-time approximation using forward Euler:
     * delta_f_new = delta_f_old + (dt/(2*H)) * (delta_P_m - delta_P_L - D*delta_f_old)
     */

    double df_dt = (*delta_P_m - delta_P_L - D * (*delta_f)) / (2.0 * H);
    *delta_f += df_dt * dt;

    /* Governor response (first-order lag approximation):
     * T_g * d(delta_P_m)/dt = -(1/R)*delta_f - delta_P_m
     * Simplified: instantaneous governor for very small T_g
     */
    *delta_P_m = -(*delta_f) / droop_R;
}

/* ================================================================
 * L6: Multi-area AGC simulation
 * ================================================================ */

void agc_system_simulate(AGCSystem *sys, int n_steps) {
    if (!sys || n_steps <= 0 || sys->n_areas < 1) return;

    for (int step = 0; step < n_steps; step++) {
        /* Step 1: Compute ACE and AGC commands for each area */
        for (int a = 0; a < sys->n_areas; a++) {
            agc_controller_step(&sys->controllers[a], &sys->areas[a]);
        }

        /* Step 2: Apply primary response for each area */
        for (int a = 0; a < sys->n_areas; a++) {
            AGCArea *area = &sys->areas[a];
            /* The AGC command adjusts the reference power for the governor */
            double P_ref_adjust = sys->controllers[a].output;
            double net_delta_P_L = area->delta_P_L - P_ref_adjust;

            agc_primary_response(area->inertia_H, area->damping_D,
                                 area->droop_R, net_delta_P_L,
                                 sys->controllers[a].dt,
                                 &area->delta_f, &area->delta_P_m);
        }

        /* Step 3: Update tie-line flows between areas */
        if (sys->n_areas >= 2 && sys->tie_line_K_s > 0.0) {
            for (int a = 0; a < sys->n_areas; a++) {
                /* Compute net tie-line deviation from frequency differences */
                double total_tie_dev = 0.0;
                for (int b = 0; b < sys->n_areas; b++) {
                    if (a == b) continue;
                    total_tie_dev += sys->tie_line_K_s *
                        (sys->areas[a].delta_f - sys->areas[b].delta_f) *
                        sys->controllers[a].dt;
                }
                sys->areas[a].P_tie_actual += total_tie_dev;
            }
        }
    }
}

/* ================================================================
 * L2: Steady-state frequency deviation (isolated system)
 * ================================================================ */

double agc_steady_state_freq_deviation(double delta_P_L, double D,
                                        double droop_R) {
    /* Delta_f_ss = -Delta_P_L / (D + 1/R)
     * This is the steady-state frequency drop from primary control only,
     * before secondary (AGC) action restores frequency. */
    if (droop_R <= 0.0) return 0.0;
    double beta = D + 1.0 / droop_R;   /* frequency response characteristic */
    if (fabs(beta) < 1e-12) return 0.0;
    return -delta_P_L / beta;
}

/* ================================================================
 * L5: Governor-turbine model
 * ================================================================ */

void governor_turbine_init(GovernorTurbine *gt, double T_g, double T_t,
                           double droop_R, double P_ref) {
    if (!gt) return;
    gt->T_g = T_g;
    gt->T_t = T_t;
    gt->droop_R = droop_R;
    gt->P_ref = P_ref;
    /* At steady state: x_g = x_t = P_ref = P_m.
     * Initialize states to reference for proper starting point. */
    gt->x_g = P_ref;
    gt->x_t = P_ref;
    gt->P_m = P_ref;
}

double governor_turbine_step(GovernorTurbine *gt, double delta_f, double dt) {
    if (!gt) return 0.0;

    /* Governor: dx_g/dt = ( (P_ref - (1/R)*delta_f) - x_g ) / T_g */
    double P_gov = gt->P_ref - delta_f / gt->droop_R;
    double dx_g = (P_gov - gt->x_g) / gt->T_g * dt;
    gt->x_g += dx_g;

    /* Turbine: dx_t/dt = (x_g - x_t) / T_t */
    double dx_t = (gt->x_g - gt->x_t) / gt->T_t * dt;
    gt->x_t += dx_t;

    gt->P_m = gt->x_t;
    return gt->P_m;
}

/* ================================================================
 * L3: Tie-line power computation
 * ================================================================ */

double agc_tie_line_power_step(double *P_tie, double T12,
                               double delta_f1, double delta_f2, double dt) {
    if (!P_tie) return 0.0;
    /* d(P_tie)/dt = 2*pi*T12 * (delta_f1 - delta_f2)
     * T12 = synchronizing torque coefficient (MW/rad)
     * Discrete: P_tie[k+1] = P_tie[k] + 2*pi*T12*(delta_f1 - delta_f2)*dt */
    double dP = 2.0 * 3.141592653589793 * T12 * (delta_f1 - delta_f2) * dt;
    *P_tie += dP;
    return *P_tie;
}