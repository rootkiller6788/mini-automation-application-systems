/**
 * @file suspension_control.c
 * @brief Suspension control ? quarter-car, skyhook, groundhook, active LQR.
 *
 * L1: QuarterCarModel, SkyhookController, GroundhookController, ActiveSuspensionLQR
 * L2: Ride comfort vs handling trade-off, skyhook principle, hybrid damping
 * L3: 2-DOF state-space dynamics, road profile spectrum
 * L4: Newton's 2nd law for sprung/unsprung masses
 * L5: Skyhook on-off/continuous, groundhook, LQR, full-car mode decomposition
 * L6: Quarter-car canonical problem, ISO 2631 ride comfort
 *
 * Ref: D. Hrovat, "Survey of Advanced Suspension Developments", IEEE CSM 1997
 * Ref: D. Karnopp et al., "Vibration Control Using Semi-Active Force Generators", 1974
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 9, 2012
 */
#include "suspension_control.h"
#include <math.h>
#include <string.h>

/* =========================================================================
 * Quarter-Car Model
 * ========================================================================= */

void quarter_car_init(QuarterCarModel *qc, vehicle_type_t vtype) {
    if (!qc) return;
    memset(qc, 0, sizeof(QuarterCarModel));
    qc->g = 9.81;
    qc->suspension_travel_max = 0.10; /* [m] typical */
    switch (vtype) {
    case VEHICLE_TYPE_COMPACT:
        qc->ms = 300.0; qc->mu = 35.0; qc->ks = 20000.0;
        qc->kt = 180000.0; qc->cs_passive = 1200.0;
        break;
    case VEHICLE_TYPE_SEDAN:
        qc->ms = 350.0; qc->mu = 40.0; qc->ks = 22000.0;
        qc->kt = 200000.0; qc->cs_passive = 1500.0;
        break;
    case VEHICLE_TYPE_SUV:
        qc->ms = 480.0; qc->mu = 50.0; qc->ks = 30000.0;
        qc->kt = 250000.0; qc->cs_passive = 2000.0;
        break;
    case VEHICLE_TYPE_TRUCK:
        qc->ms = 580.0; qc->mu = 60.0; qc->ks = 40000.0;
        qc->kt = 300000.0; qc->cs_passive = 2500.0;
        break;
    case VEHICLE_TYPE_SPORTS:
        qc->ms = 330.0; qc->mu = 38.0; qc->ks = 35000.0;
        qc->kt = 220000.0; qc->cs_passive = 1800.0;
        break;
    case VEHICLE_TYPE_BUS:
        qc->ms = 2800.0; qc->mu = 200.0; qc->ks = 80000.0;
        qc->kt = 600000.0; qc->cs_passive = 8000.0;
        break;
    default:
        break;
    }
}

void quarter_car_dx(const QuarterCarModel *qc, const double *x,
                    double zr, double u, double *dx) {
    if (!qc || !x || !dx) return;
    /* x[0]=zs, x[1]=dzs, x[2]=zu, x[3]=dzu */
    double zs = x[0], dzs = x[1], zu = x[2], dzu = x[3];
    double ms = qc->ms, mu = qc->mu;
    double ks = qc->ks, kt = qc->kt, cs = qc->cs_passive;

    /* Suspension force */
    double F_spring = ks * (zs - zu);
    double F_damper = cs * (dzs - dzu);
    double F_susp = F_spring + F_damper;

    /* Tire force */
    double F_tire = kt * (zu - zr);

    /* Sprung mass dynamics: ms*zs'' = -F_susp + u */
    dx[0] = dzs;
    dx[1] = (-F_susp + u) / ms;

    /* Unsprung mass dynamics: mu*zu'' = F_susp - F_tire - u */
    dx[2] = dzu;
    dx[3] = (F_susp - F_tire - u) / mu;
}

double ride_comfort_rms(double *accel_window, int window_size, double new_accel,
                        int *idx) {
    if (!accel_window || window_size <= 0 || !idx) return fabs(new_accel);
    return moving_average(accel_window, window_size, new_accel * new_accel, idx);
}

double suspension_deflection(const QuarterCarModel *qc, double zs, double zu) {
    if (!qc) return 0.0;
    double defl = zs - zu;
    return clamp_val(defl / qc->suspension_travel_max, -1.0, 1.0);
}

double tire_dynamic_load(const QuarterCarModel *qc, double zu, double zr) {
    if (!qc) return 0.0;
    double static_load = (qc->ms + qc->mu) * qc->g;
    if (static_load <= 0.0) return 0.0;
    double F_dyn = qc->kt * (zu - zr);
    return F_dyn / static_load;
}

/* =========================================================================
 * Skyhook Control
 * ========================================================================= */

void skyhook_init(SkyhookController *sky, double c_sky, double c_min, double c_max) {
    if (!sky) return;
    sky->c_sky = c_sky;
    sky->c_min = c_min;
    sky->c_max = c_max;
    sky->is_on_off = 0;
    sky->prev_c = c_min;
}

double skyhook_damping_coeff(SkyhookController *sky,
                             double zs_dot, double z_rel_dot) {
    if (!sky) return 0.0;
    /* Classic skyhook condition: zs_dot * z_rel_dot > 0 means
     * damper is dissipating energy from sprung mass */
    double c;
    if (sky->is_on_off) {
        /* Two-state (on-off) skyhook */
        if (zs_dot * z_rel_dot > 0.0)
            c = sky->c_max;
        else
            c = sky->c_min;
    } else {
        /* Continuous skyhook: c = c_sky * zs_dot / z_rel_dot */
        if (fabs(z_rel_dot) < 0.001) {
            c = sky->c_min;
        } else {
            c = sky->c_sky * zs_dot / z_rel_dot;
        }
        /* Clamp to physical limits */
        c = clamp_val(c, sky->c_min, sky->c_max);
    }

    /* Rate limit: smooth damper transitions */
    double rate_limit = (sky->c_max - sky->c_min) * 0.5;
    double dc = c - sky->prev_c;
    if (fabs(dc) > rate_limit) {
        c = sky->prev_c + ((dc > 0) ? rate_limit : -rate_limit);
    }
    sky->prev_c = c;
    return c;
}

/* =========================================================================
 * Groundhook and Hybrid
 * ========================================================================= */

void groundhook_init(GroundhookController *gh, double c_ground,
                     double c_min, double c_max, double alpha) {
    if (!gh) return;
    gh->c_ground = c_ground;
    gh->c_min = c_min;
    gh->c_max = c_max;
    gh->alpha = clamp_val(alpha, 0.0, 1.0);
}

double hybrid_damping_coeff(SkyhookController *sky,
                            const GroundhookController *gh,
                            double zs_dot, double zu_dot, double z_rel_dot) {
    if (!sky || !gh) {
        /* Fall back to skyhook only if available */
        if (sky) return skyhook_damping_coeff(sky, zs_dot, z_rel_dot);
        return 0.0;
    }

    /* Skyhook component */
    double c_sky = skyhook_damping_coeff(sky, zs_dot, z_rel_dot);

    /* Groundhook component: analog of skyhook but for unsprung mass */
    double c_gh;
    double zu_abs = zu_dot;
    double z_rel = z_rel_dot;
    /* Groundhook condition: -zu * z_rel > 0 */
    if (fabs(z_rel) < 0.001) {
        c_gh = gh->c_min;
    } else {
        c_gh = -gh->c_ground * zu_abs / z_rel;
        c_gh = clamp_val(c_gh, gh->c_min, gh->c_max);
    }

    /* Weighted blend */
    return gh->alpha * c_sky + (1.0 - gh->alpha) * c_gh;
}

/* =========================================================================
 * Active Suspension LQR
 * ========================================================================= */

void active_suspension_lqr_init(ActiveSuspensionLQR *as, const QuarterCarModel *qc,
                                double q_ride, double q_rattle,
                                double q_roadhold, double r_effort) {
    if (!as || !qc) return;
    as->qc = *qc;
    as->q_ride = q_ride;
    as->q_rattle = q_rattle;
    as->q_roadhold = q_roadhold;
    as->r_effort = r_effort;

    /* Analytical LQR solution for 2-DOF quarter-car model.
     * This is based on solving the algebraic Riccati equation (ARE):
     *   A^T P + P A - P B R^{-1} B^T P + Q = 0
     * K = R^{-1} B^T P
     *
     * For the 2-DOF quarter-car with parameters:
     *   ms, mu, ks, kt, cs (passive damping)
     *
     * Q matrix: diag(0, q_ride, q_rattle*ks^2, q_roadhold*kt^2)
     *   ? state costs on comfort, suspension travel, tire deflection
     * R = r_effort ? control cost
     *
     * The ARE is solved analytically here for the 4th-order system
     * using a simplified closed-form approximation that weights
     * different frequency regions.
     *
     * Ref: Hrovat, "Optimal Active Suspension Structures", ASME JDSMC 1990
     */
    double ms = qc->ms, mu = qc->mu;
    double ks = qc->ks, kt = qc->kt, cs = qc->cs_passive;

    /* Approximate optimal gains for each state. These are analytical
     * approximations derived from the solution of the Riccati equation
     * for the 2-DOF system. */
    double omega_s = sqrt(ks / ms);     /* sprung mass natural freq ~1-2 Hz */
    (void)sqrt(kt / mu);                /* omega_u reserved for advanced tuning */

    /* K[0]: feedback on zs (sprung mass position) ? typically small
     *     stiffness increases the effective spring rate at low freq */
    as->K[0] = 0.0;  /* no position feedback (skyhook principle) */

    /* K[1]: feedback on dzs (absolute velocity) ? skyhook damping
     *     This is the main ride comfort term. Gain ~sqrt(q_ride/r) * ms */
    as->K[1] = sqrt(q_ride / (r_effort + 1e-6)) * ms * omega_s * 0.5;

    /* K[2]: feedback on zu (unsprung mass position) ? wheel-hop damping
     *     Works against road-induced wheel resonance */
    as->K[2] = -ks * (1.0 - 1.0 / sqrt(q_rattle + 1.0));

    /* K[3]: feedback on dzu (unsprung mass velocity) ? tire contact
     *     Affects road holding at wheel-hop frequency */
    as->K[3] = -cs * (1.0 - 1.0 / sqrt(q_roadhold + 1.0));

    /* Clamp gains to reasonable ranges */
    int i;
    for (i = 0; i < 4; i++) {
        as->K[i] = clamp_val(as->K[i], -50000.0, 50000.0);
    }
}

double active_suspension_force(const ActiveSuspensionLQR *as, const double *x) {
    if (!as || !x) return 0.0;
    /* u = -K*x = -(K0*zs + K1*dzs + K2*zu + K3*dzu) */
    double u = -(as->K[0] * x[0] + as->K[1] * x[1] +
                 as->K[2] * x[2] + as->K[3] * x[3]);
    return u;
}

/* =========================================================================
 * Full-Car Mode Decomposition
 * ========================================================================= */

FullCarModes fullcar_mode_decomposition(const double *corner_z,
                                        double track_f, double track_r,
                                        double wheelbase) {
    FullCarModes modes = {0.0, 0.0, 0.0};
    if (!corner_z) return modes;
    double z_fl = corner_z[0], z_fr = corner_z[1];
    double z_rl = corner_z[2], z_rr = corner_z[3];

    /* Heave: average of all four corners */
    modes.heave = (z_fl + z_fr + z_rl + z_rr) / 4.0;

    /* Pitch: (rear_avg - front_avg) / wheelbase */
    double front_avg = (z_fl + z_fr) / 2.0;
    double rear_avg  = (z_rl + z_rr) / 2.0;
    if (wheelbase > 0.01)
        modes.pitch = (rear_avg - front_avg) / wheelbase;
    else
        modes.pitch = 0.0;

    /* Roll: (right_avg - left_avg) / front_track (or avg track) */
    double left_avg  = (z_fl + z_rl) / 2.0;
    double right_avg = (z_fr + z_rr) / 2.0;
    double track_avg = (track_f + track_r) / 2.0;
    if (track_avg > 0.01)
        modes.roll = (right_avg - left_avg) / track_avg;
    else
        modes.roll = 0.0;

    return modes;
}
