/**
 * @file gnc_guidance.c
 * @brief Guidance law implementations: PN, Lambert, PEG, entry guidance
 */
#include "gnc_guidance.h"
#include "gnc_orbital.h"
#include <math.h>
#include <string.h>

/* ---- Proportional Navigation ---- */
vec3_t guidance_pn_accel_cmd(const engagement_state_t *eng,
                              const pn_params_t *params,
                              double *closing_velocity_out,
                              double *time_to_go_out) {
    vec3_t r_rel = vec3_sub(eng->target_pos, eng->interceptor_pos);
    double range = vec3_norm(r_rel);
    if (range < 1e-6) { if (closing_velocity_out) *closing_velocity_out=0; if (time_to_go_out) *time_to_go_out=0; return VEC3_ZERO; }
    vec3_t los = vec3_scale(r_rel, 1.0/range);
    vec3_t v_rel = vec3_sub(eng->target_vel, eng->interceptor_vel);
    double vc = -vec3_dot(v_rel, los);
    if (closing_velocity_out) *closing_velocity_out = vc;
    double tgo = range/fmax(vc, 1e-6);
    if (time_to_go_out) *time_to_go_out = tgo;
    double N = params->navigation_ratio;
    /* LOS rate from perpendicular velocity component */
    vec3_t v_rel_perp = vec3_sub(v_rel, vec3_scale(los, vec3_dot(v_rel, los)));
    vec3_t los_rate = vec3_scale(v_rel_perp, 1.0/range);
    vec3_t a_cmd = vec3_scale(los_rate, N*vc);
    if (params->augmented) {
        vec3_t a_target_perp = vec3_sub(eng->target_accel,
            vec3_scale(los, vec3_dot(eng->target_accel, los)));
        a_cmd = vec3_add(a_cmd, vec3_scale(a_target_perp, N*0.5));
    }
    return a_cmd;
}

vec3_t guidance_los_rate(const engagement_state_t *eng) {
    vec3_t r_rel = vec3_sub(eng->target_pos, eng->interceptor_pos);
    double range = vec3_norm(r_rel);
    if (range < 1e-6) return VEC3_ZERO;
    vec3_t los = vec3_scale(r_rel, 1.0/range);
    vec3_t v_rel = vec3_sub(eng->target_vel, eng->interceptor_vel);
    vec3_t v_perp = vec3_sub(v_rel, vec3_scale(los, vec3_dot(v_rel, los)));
    return vec3_scale(v_perp, 1.0/range);
}

double guidance_closing_velocity(const engagement_state_t *eng) {
    vec3_t r_rel = vec3_sub(eng->target_pos, eng->interceptor_pos);
    double range = vec3_norm(r_rel);
    if (range < 1e-6) return 0.0;
    vec3_t los = vec3_scale(r_rel, 1.0/range);
    vec3_t v_rel = vec3_sub(eng->target_vel, eng->interceptor_vel);
    return -vec3_dot(v_rel, los);
}

double guidance_time_to_go(const engagement_state_t *eng) {
    double vc = guidance_closing_velocity(eng);
    vec3_t r_rel = vec3_sub(eng->target_pos, eng->interceptor_pos);
    double range = vec3_norm(r_rel);
    return range/fmax(vc, 1e-6);
}

/* ---- Zero-Effort Miss ---- */
vec3_t guidance_zem(const engagement_state_t *eng, double tgo) {
    vec3_t r_rel = vec3_sub(eng->target_pos, eng->interceptor_pos);
    vec3_t v_rel = vec3_sub(eng->target_vel, eng->interceptor_vel);
    return vec3_add(r_rel, vec3_scale(v_rel, tgo));
}
vec3_t guidance_zem_accel_cmd(const engagement_state_t *eng, double tgo, double gain) {
    vec3_t zem = guidance_zem(eng, tgo);
    return vec3_scale(zem, gain/(tgo*tgo+1e-6));
}

/* ---- Lambert Guidance ---- */
lambert_guidance_output_t guidance_lambert(vec3_t r_current_eci,
                                            vec3_t v_current_eci,
                                            vec3_t r_target_eci,
                                            vec3_t v_target_eci,
                                            double tgo, double mu) {
    lambert_guidance_output_t out;
    memset(&out, 0, sizeof(out));
    if (tgo < 1e-3) { out.v_go_mag=0; out.thrust_direction=VEC3_X; return out; }
    /* Predict target position at intercept time */
    vec3_t r_target_pred, v_target_pred;
    kepler_universal(r_target_eci, v_target_eci, mu, tgo, &r_target_pred, &v_target_pred);
    /* Solve Lambert from current to predicted target */
    vec3_t v1, v2;
    int ret = lambert_battin(r_current_eci, r_target_pred, tgo, mu, true, &v1, &v2);
    if (ret != 0) { out.v_go_mag=0; out.thrust_direction=VEC3_X; return out; }
    out.v_go = vec3_sub(v1, v_current_eci);
    out.v_go_mag = vec3_norm(out.v_go);
    if (out.v_go_mag > 1e-6) out.thrust_direction = vec3_normalize(out.v_go);
    else out.thrust_direction = VEC3_X;
    out.estimated_dv = out.v_go_mag;
    return out;
}

/* ---- Powered Explicit Guidance (PEG / IGM simplifed) ---- */
peg_solution_t guidance_peg(vec3_t r_eci, vec3_t v_eci, double mass,
                             const propulsion_data_t *engine,
                             double target_apogee, double target_perigee,
                             double target_inclination, double mu) {
    peg_solution_t sol; memset(&sol, 0, sizeof(sol));
    double r = vec3_norm(r_eci), v = vec3_norm(v_eci);
    double a_target = (target_apogee+target_perigee)/2.0 + R_EARTH;
    /* Estimate time-to-go using Tsiolkovsky */
    double dv_needed = sqrt(mu/a_target) - v;
    if (dv_needed < 0) dv_needed = 0;
    double thrust = engine->thrust_max;
    double mdot = engine->mass_flow_rate;
    double tgo = mass/mdot*(1.0-exp(-dv_needed/(engine->specific_impulse*G0)));
    sol.time_to_go = tgo;
    /* Pitch program: linear tangent steering */
    vec3_t radial = vec3_normalize(r_eci);
    vec3_t along_track = vec3_normalize(vec3_sub(v_eci, vec3_scale(radial, vec3_dot(v_eci, radial))));
    /* Simplified: constant pitch rate */
    sol.tan_theta_0 = 0.0;
    sol.tan_theta_dot = 0.1/tgo;
    sol.predicted_apogee = target_apogee;
    sol.predicted_perigee = target_perigee;
    sol.predicted_inclination = target_inclination;
    sol.converged = true;
    return sol;
}

/* ---- Apollo Entry Guidance ---- */
double guidance_apollo_entry(const entry_state_t *state, const aero_data_t *aero) {
    double D_ref = apollo_drag_profile(state->velocity);
    double D = state->drag_accel;
    double K_drag = 0.01; /* drag error gain */
    double sigma = M_PI*0.25; /* nominal 45 deg bank */
    sigma += K_drag*(D-D_ref);
    /* Crossrange control via bank reversal */
    double crossrange_deadband = 5000.0; /* 5 km */
    if (state->crossrange > crossrange_deadband && sigma > 0) sigma = -sigma;
    if (state->crossrange < -crossrange_deadband && sigma < 0) sigma = -sigma;
    if (sigma > M_PI) sigma = M_PI;
    if (sigma < 0) sigma = 0;
    return sigma;
}
double apollo_drag_profile(double velocity) {
    /* Simplified: D_ref = D0*exp(-vel/V_scale) */
    return 30.0*exp(-velocity/2000.0);
}

/* ---- Glideslope Rendezvous ---- */
vec3_t guidance_glideslope(vec3_t rel_pos, vec3_t rel_vel,
                            vec3_t rel_pos_ref, double k, double c, double n) {
    vec3_t pos_err = vec3_sub(rel_pos_ref, rel_pos);
    /* CW compensation for circular orbit: a_cmd = -n^2*(3x,0,-z) for x in radial */
    vec3_t cw_comp = {3.0*n*n*rel_pos.x, 0.0, -n*n*rel_pos.z};
    vec3_t a_cmd = vec3_add(vec3_scale(pos_err, k), vec3_scale(rel_vel, -c));
    a_cmd = vec3_add(a_cmd, cw_comp);
    return a_cmd;
}

/* ---- Gravity Turn Pitch ---- */
double gravity_turn_pitch(double time, double t_vertical, double t_turn_end) {
    if (time < t_vertical) return M_PI/2.0; /* vertical */
    double frac = (time-t_vertical)/(t_turn_end-t_vertical);
    if (frac > 1.0) frac = 1.0;
    return M_PI/2.0*(1.0-frac);
}
