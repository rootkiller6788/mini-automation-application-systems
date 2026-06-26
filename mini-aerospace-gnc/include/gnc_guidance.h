/**
 * @file gnc_guidance.h
 * @brief Aerospace Guidance Laws: Intercept, Rendezvous, Entry, and Launch
 *
 * Implements classical and modern guidance laws for aerospace vehicles:
 * proportional navigation and variants (missile/launch vehicle),
 * powered explicit guidance (launch vehicle ascent), orbital Lambert
 * guidance, atmospheric entry guidance (Apollo, Shuttle, Mars),
 * and zero-effort-miss formulation.
 *
 * Knowledge Coverage:
 *   L1 - guidance_law_t enum, guidance_state_t, PN parameters
 *   L2 - Guidance as two-point boundary value problem: given current
 *        state and target, compute steering to achieve objective
 *   L3 - Differential geometry of pursuit curves, line-of-sight kinematics
 *   L4 - Proportional navigation optimality (for N=3, minimizes
 *        integral of squared acceleration under linearized kinematics)
 *   L5 - PN/APN/TPN implementations, Lambert guidance (iterative),
 *        powered explicit guidance (IGM/PEG), entry guidance
 *        (Apollo final-phase, Shuttle TAEM, Mars EDL)
 *   L7 - Launch vehicle ascent guidance, missile intercept,
 *        orbital rendezvous terminal phase, Mars entry
 *
 * Ref: Zarchan, "Tactical and Tactical Missile Guidance" (2012);
 *      Battin (1999); Miele (1962)
 * School: MIT 16.31, Stanford AA271, Georgia Tech AE6530, Caltech CDS110
 */

#ifndef GNC_GUIDANCE_H
#define GNC_GUIDANCE_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — Guidance Law Type Enum
 * ========================================================================= */

typedef enum {
    GUIDANCE_PN               = 0,  /* Proportional Navigation          */
    GUIDANCE_APN              = 1,  /* Augmented PN (target accel comp) */
    GUIDANCE_TPN              = 2,  /* True PN (perpendicular to LOS)   */
    GUIDANCE_LAMBERT          = 3,  /* Lambert orbital transfer         */
    GUIDANCE_POWERED_EXPLICIT = 4,  /* PEG / IGM for launch vehicles    */
    GUIDANCE_APOLLO_ENTRY     = 5,  /* Apollo final-phase entry         */
    GUIDANCE_SHUTTLE_TAEM     = 6,  /* Shuttle Terminal Area Energy Mgmt */
    GUIDANCE_ZEM              = 7,  /* Zero-Effort-Miss based guidance  */
    GUIDANCE_OPTIMAL          = 8   /* LQR/LQI optimal guidance         */
} guidance_law_t;

/* =========================================================================
 * L1 — Guidance State and Parameters
 * ========================================================================= */

typedef struct {
    vec3_t interceptor_pos;      /* ECI position (m)          */
    vec3_t interceptor_vel;      /* ECI velocity (m/s)        */
    vec3_t target_pos;           /* ECI position (m)          */
    vec3_t target_vel;           /* ECI velocity (m/s)        */
    vec3_t target_accel;         /* ECI acceleration (m/s^2)  */
} engagement_state_t;

/* PN parameters */
typedef struct {
    double navigation_ratio;     /* N (typically 3-5)        */
    bool   augmented;            /* use target accel estimate */
    double guidance_gain;        /* effective N'              */
} pn_params_t;

/* =========================================================================
 * L5 — Proportional Navigation (PN)
 *
 * Classical PN: a_cmd = N * Vc * dlambda/dt
 * where N = navigation ratio (typically 3-5), Vc = closing velocity,
 * lambda = line-of-sight angle, dlambda/dt = LOS rate.
 *
 * Implementation:
 *   LOS = (target_pos - interceptor_pos) / |target_pos - interceptor_pos|
 *   Vc = -(v_rel * LOS)  (closing velocity, positive when closing)
 *   dLOS/dt = (v_rel_perp) / range
 *     where v_rel_perp = v_rel - (v_rel*LOS)*LOS
 *   a_cmd = N * Vc * dLOS/dt (perpendicular to LOS)
 *
 * PN variants:
 *   APN (Augmented): a_cmd = N * Vc * dlambda/dt + N/2 * a_target_perp
 *   TPN (True): a_cmd applied perpendicular to LOS (not to velocity)
 *
 * Ref: Zarchan (2012) Ch.2; Siouris, "Missile Guidance & Control" (2004)
 * ========================================================================= */

vec3_t guidance_pn_accel_cmd(const engagement_state_t *eng,
                              const pn_params_t *params,
                              double *closing_velocity_out,
                              double *time_to_go_out);

/** Compute LOS rate vector (dLOS/dt) given engagement geometry. */
vec3_t guidance_los_rate(const engagement_state_t *eng);

/** Compute closing velocity Vc = -(v_rel * LOS) */
double guidance_closing_velocity(const engagement_state_t *eng);

/** Estimated time-to-go: tgo = range / Vc (valid for near-collision). */
double guidance_time_to_go(const engagement_state_t *eng);

/* =========================================================================
 * L5 — Zero-Effort Miss (ZEM)
 *
 * ZEM is the miss distance that would result if both vehicles
 * performed no further maneuvers (ballistic flight).
 *
 * ZEM = r_perp + v_perp * tgo
 * where r_perp,v_perp are relative position/velocity perpendicular to LOS.
 *
 * ZEM-based guidance:
 *   a_cmd = K * ZEM / tgo^2
 * where K is a gain (optimal K = 3 for PN equivalence).
 *
 * Ref: Zarchan (2012) Ch.11
 * ========================================================================= */

vec3_t guidance_zem(const engagement_state_t *eng, double tgo);
vec3_t guidance_zem_accel_cmd(const engagement_state_t *eng,
                               double tgo, double gain);

/* =========================================================================
 * L5 — Lambert Guidance (Orbital Rendezvous)
 *
 * For orbital rendezvous, repeatedly solve Lambert's problem from
 * current position to target position at intercept time.
 *
 * The required velocity v_req = lambert(r_current, r_target, tgo).
 * Velocity-to-be-gained: v_go = v_req - v_current
 * Steering: thrust in direction of v_go until |v_go| = 0.
 *
 * This is the "cross-product steering" or "velocity-to-be-gained"
 * guidance used in Apollo, Space Shuttle, and modern rendezvous.
 *
 * Ref: Battin (1999) Ch.11; NASA Apollo GNC reports
 * ========================================================================= */

typedef struct {
    vec3_t v_go;              /* velocity-to-be-gained (m/s) */
    double v_go_mag;          /* |v_go| (m/s)               */
    vec3_t thrust_direction;  /* unit steering vector (body) */
    double estimated_dv;      /* total remaining delta-V    */
} lambert_guidance_output_t;

lambert_guidance_output_t guidance_lambert(vec3_t r_current_eci,
                                            vec3_t v_current_eci,
                                            vec3_t r_target_eci,
                                            vec3_t v_target_eci,
                                            double tgo, double mu);

/* =========================================================================
 * L5 — Powered Explicit Guidance (PEG) for Launch Vehicles
 *
 * Iterative Guidance Mode (IGM) or Powered Explicit Guidance (PEG)
 * used for launch vehicle ascent to orbit insertion.
 *
 * Linear tangent steering law:
 *   tan(theta(t)) = tan(theta_0) + C * t
 * where theta = pitch angle, optimized to meet orbital insertion
 * conditions (altitude, velocity, flight path angle).
 *
 * The two-point boundary value problem is solved iteratively:
 *   predict cutoff state from current state + steering profile
 *   compute miss from target orbital elements
 *   update steering parameters to null the miss
 *
 * Ref: Chandler & Smith, "IGM Development" (1967);
 *      NASA Saturn V Guidance; McHenry & Long (2015)
 * ========================================================================= */

typedef struct {
    double tan_theta_0;       /* tangent of initial pitch angle */
    double tan_theta_dot;     /* rate of tan(pitch) change     */
    double time_to_go;        /* seconds to cutoff             */
    double predicted_apogee;  /* predicted apogee altitude (m) */
    double predicted_perigee; /* predicted perigee altitude (m) */
    double predicted_inclination; /* predicted inclination (rad) */
    bool   converged;         /* guidance solution converged    */
} peg_solution_t;

peg_solution_t guidance_peg(vec3_t r_eci, vec3_t v_eci, double mass,
                             const propulsion_data_t *engine,
                             double target_apogee, double target_perigee,
                             double target_inclination, double mu);

/* =========================================================================
 * L5 — Apollo Entry Guidance
 *
 * Predictor-corrector entry guidance for lifting-body vehicles.
 * Modulates bank angle to control downrange and crossrange.
 *
 * Final phase entry (Apollo 11):
 *   Drag profile reference: D_ref(v) = D0 + D1*v + D2*v^2
 *   Bank angle modulation: sigma = sigma_ref + K_drag*(D - D_ref)
 *   Bank reversal logic for crossrange control.
 *
 * Ref: Moseley (1969) "Apollo Entry Guidance"; Graves & Harpold (1972)
 * ========================================================================= */

typedef struct {
    double altitude;           /* current altitude (m)          */
    double velocity;           /* current velocity (m/s)        */
    double flight_path_angle;  /* FPA (rad, positive up)        */
    double drag_accel;         /* sensed drag (m/s^2)           */
    double lift_accel;         /* sensed lift (m/s^2)           */
    double range_to_go;        /* downrange to target (m)       */
    double crossrange;         /* crossrange to target (m)      */
} entry_state_t;

/** Entry guidance: returns bank angle command (rad).
 *  Positive bank = lift up, roll reversals for crossrange. */
double guidance_apollo_entry(const entry_state_t *state,
                              const aero_data_t *aero);

/** Reference drag profile for Apollo-style entry. */
double apollo_drag_profile(double velocity);

/* =========================================================================
 * L5 — Penguin/Proportional Rendezvous Guidance
 *
 * Glideslope guidance for terminal rendezvous phase.
 * Range-rate control: rdot = -k * range (exponential decay)
 *
 * Ref: Fehse, "Automated Rendezvous and Docking of Spacecraft" (2003)
 * ========================================================================= */

/** Glideslope rendezvous braking:
 *  a_cmd = k*(r_ref - r) - c*rdot + n^2*r (CW compensation)
 *  Produces exponentially stable approach. */
vec3_t guidance_glideslope(vec3_t rel_pos, vec3_t rel_vel,
                            vec3_t rel_pos_ref, double k, double c,
                            double n);

/* =========================================================================
 * L7 — Launch Vehicle Ascent Guidance (Simplified)
 *
 * Gravity turn / open-loop pitch program for early ascent phases.
 * Atmosphere model: exponential density.
 * Pitch program: polynomial in time or velocity.
 * ========================================================================= */

/** Compute pitch angle for gravity turn ascent.
 *  Phase 1: vertical rise to clear tower (t_vertical seconds)
 *  Phase 2: gravity turn (thrust aligned with velocity)
 *  Phase 3: vacuum steering (linear tangent law) */
double gravity_turn_pitch(double time, double t_vertical, double t_turn_end);

#ifdef __cplusplus
}
#endif

#endif /* GNC_GUIDANCE_H */
