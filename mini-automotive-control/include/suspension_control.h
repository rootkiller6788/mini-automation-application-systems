/**
 * @file suspension_control.h
 * @brief Suspension control ? active, semi-active, and passive systems.
 *
 * L1: QuarterCarModel, FullCarSuspension, SkyhookController structs
 * L2: Ride comfort vs handling trade-off, skyhook damping principle
 * L3: 2-DOF quarter-car state-space, road disturbance spectrum (ISO 8608)
 * L4: Newton's 2nd law for sprung/unsprung masses, Lyapunov stability
 * L5: Skyhook control (on-off and continuous), groundhook, LQR for active suspension
 * L6: Quarter-car model canonical problem, ride quality ISO 2631
 *
 * Ref: D. Hrovat, "Survey of Advanced Suspension Developments", IEEE CSM 1997
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", Ch. 9, Springer 2012
 * Ref: ISO 2631-1:1997 "Mechanical vibration and shock ? Evaluation of human exposure"
 * Ref: ISO 8608:2016 "Mechanical vibration ? Road surface profiles"
 * MIT 6.302 Feedback / Berkeley ME232 / ETH 151-0567 MPC
 */
#ifndef SUSPENSION_CONTROL_H
#define SUSPENSION_CONTROL_H

#include "automotive_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1/L6: Quarter-Car Model ? the canonical suspension problem
 * ========================================================================= */

/**
 * Quarter-Car Model: 2-DOF vertical dynamics.
 *
 * State vector x = [zs, d(zs)/dt, zu, d(zu)/dt]^T
 *   zs: sprung mass (chassis) vertical displacement [m]
 *   zu: unsprung mass (wheel) vertical displacement [m]
 *
 * Parameters:
 *   ms: sprung mass [kg] (1/4 of vehicle body mass)
 *   mu: unsprung mass [kg] (wheel, tire, brake assembly)
 *   ks: suspension spring stiffness [N/m]
 *   kt: tire vertical stiffness [N/m]
 *   cs: suspension damping coefficient [Ns/m] (passive)
 *
 * Dynamics:
 *   ms * zs'' = -ks*(zs - zu) - cs*(zs' - zu') + u (active force)
 *   mu * zu'' =  ks*(zs - zu) + cs*(zs' - zu') - kt*(zu - zr) - u
 *
 * where zr = road profile [m], u = active control force [N].
 *
 * Ref: Rajamani Ch. 9.2, Hrovat 1997
 */
typedef struct {
    double ms;           /* [kg] sprung mass (quarter vehicle) */
    double mu;           /* [kg] unsprung mass */
    double ks;           /* [N/m] suspension spring stiffness */
    double kt;           /* [N/m] tire vertical stiffness */
    double cs_passive;   /* [Ns/m] passive damper coefficient */
    double suspension_travel_max; /* [m] max compression/extension */
    double g;            /* [m/s^2] gravity */
} QuarterCarModel;

/** Initialize quarter-car model with typical sedan parameters. Complexity: O(1) */
void quarter_car_init(QuarterCarModel *qc, vehicle_type_t vtype);

/**
 * Compute quarter-car state derivative.
 * x[4] = [zs, dzs, zu, dzu]
 * zr: road height input [m]
 * u: active control force [N] (0 for passive)
 * dx[4]: state derivative output
 * Complexity: O(1)
 * Ref: Rajamani Eq. 9.2-9.5
 */
void quarter_car_dx(const QuarterCarModel *qc, const double *x,
                    double zr, double u, double *dx);

/**
 * Compute ride comfort metrics from quarter-car state.
 * Returns RMS sprung mass acceleration [m/s^2] over the stored window.
 * Lower is better (ISO 2631 comfort thresholds: <0.315 m/s^2 = "not uncomfortable").
 * Complexity: O(window_size)
 */
double ride_comfort_rms(double *accel_window, int window_size, double new_accel,
                        int *idx);

/**
 * Compute suspension deflection (rattle space usage).
 * deflection = zs - zu. Must stay within travel limits.
 * Returns normalized deflection in [-1, 1].
 * Complexity: O(1)
 */
double suspension_deflection(const QuarterCarModel *qc, double zs, double zu);

/**
 * Compute dynamic tire load.
 * F_tire_dyn = kt * (zu - zr). Must stay positive (wheel contact).
 * Returns normalized load: F_dyn / (ms+mu)*g. Must be > -1 for contact.
 * Complexity: O(1)
 */
double tire_dynamic_load(const QuarterCarModel *qc, double zu, double zr);

/* =========================================================================
 * L5: Skyhook Control ? semi-active suspension
 * ========================================================================= */

/**
 * Skyhook damping controller for semi-active suspension.
 *
 * Principle: Imagine a damper connected between the sprung mass and
 * an inertial reference ("sky"). Apply damping force proportional to
 * absolute sprung mass velocity:
 *   F_sky = -c_sky * zs'   when zs'*(zs' - zu') > 0 (dissipative)
 *   F_sky = 0               when zs'*(zs' - zu') < 0 (would add energy)
 *
 * Since real damper connects sprung-to-unsprung, the force is modulated
 * via variable damper coefficient c(t):
 *   c(t) = c_sky * zs'/(zs' - zu')  if condition holds
 *   c(t) = c_min                     otherwise
 *
 * Clipped to [c_min, c_max] for physical realizability.
 *
 * Ref: D. Karnopp et al., "Vibration Control Using Semi-Active Force Generators",
 *      ASME J. Eng. Ind., 1974
 */
typedef struct {
    double c_sky;       /* [Ns/m] skyhook damping coefficient (virtual) */
    double c_min;       /* [Ns/m] minimum damper coefficient */
    double c_max;       /* [Ns/m] maximum damper coefficient */
    int    is_on_off;   /* 0=continuous modulation, 1=two-state (on/off) */
    double prev_c;      /* previous damping coefficient for rate limiting */
} SkyhookController;

/** Initialize skyhook controller. Complexity: O(1) */
void skyhook_init(SkyhookController *sky, double c_sky, double c_min, double c_max);

/**
 * Compute skyhook damping force.
 * zs_dot: sprung mass absolute velocity [m/s]
 * z_rel_dot: suspension relative velocity = zs_dot - zu_dot [m/s]
 * Returns damping coefficient c in [c_min, c_max].
 * Complexity: O(1)
 * Ref: Karnopp et al., 1974
 */
double skyhook_damping_coeff(SkyhookController *sky,
                             double zs_dot, double z_rel_dot);

/* =========================================================================
 * L8: Groundhook Control ? wheel-hop suppression
 * ========================================================================= */

/**
 * Groundhook controller targets unsprung mass vibration.
 * Analogous to skyhook but damps the unsprung mass to "ground":
 *   F_ground = c_ground * zu'   when -zu'*(zs' - zu') > 0
 *   c(t) = c_ground * zu'/(zu' - zs')  if condition holds
 *
 * Hybrid skyhook-groundhook blends both with weight alpha:
 *   c = alpha*c_skyhook + (1-alpha)*c_groundhook
 */
typedef struct {
    double c_ground;
    double c_min, c_max;
    double alpha;        /* [0,1] blend: 0=pure groundhook, 1=pure skyhook */
} GroundhookController;

/** Initialize groundhook controller. Complexity: O(1) */
void groundhook_init(GroundhookController *gh, double c_ground,
                     double c_min, double c_max, double alpha);

/**
 * Compute hybrid skyhook-groundhook damping.
 * Complexity: O(1)
 */
double hybrid_damping_coeff(SkyhookController *sky,
                            const GroundhookController *gh,
                            double zs_dot, double zu_dot, double z_rel_dot);

/* =========================================================================
 * L5: Active Suspension LQR
 * ========================================================================= */

/**
 * Active suspension with LQR (Linear Quadratic Regulator).
 * Minimizes: J = integral(q1*accel^2 + q2*deflection^2 + q3*tire_load^2 + r*u^2) dt
 * where q1 = ride comfort weight, q2 = rattle space weight,
 *       q3 = road holding weight, r = control effort weight.
 *
 * The LQR gain K is pre-computed for the quarter-car state-space.
 * Control law: u = -K*x (full-state feedback assumed).
 *
 * Ref: Hrovat, "Optimal Active Suspension Structures", ASME JDSMC 1990
 */
typedef struct {
    QuarterCarModel qc;
    double K[4];         /* LQR gain vector: u = -(K[0]*x0 + K[1]*x1 + K[2]*x2 + K[3]*x3) */
    double q_ride;       /* ride comfort weight */
    double q_rattle;     /* rattle space weight */
    double q_roadhold;   /* road holding weight */
    double r_effort;     /* control effort weight */
} ActiveSuspensionLQR;

/**
 * Initialize active suspension LQR controller.
 * Pre-computes K gains analytically for the 2-DOF quarter-car model.
 * Uses algebraic Riccati solution for 4th-order system.
 * Complexity: O(1)
 */
void active_suspension_lqr_init(ActiveSuspensionLQR *as, const QuarterCarModel *qc,
                                double q_ride, double q_rattle,
                                double q_roadhold, double r_effort);

/**
 * Compute active suspension control force.
 * Complexity: O(1)
 */
double active_suspension_force(const ActiveSuspensionLQR *as, const double *x);

/** Full-car bounce/pitch/roll decomposition from 4 corner measurements. */
typedef struct {
    double heave;        /* [m] vertical COG displacement */
    double pitch;        /* [rad] pitch angle */
    double roll;         /* [rad] roll angle */
} FullCarModes;

/**
 * Decompose 4 corner displacements into heave/pitch/roll modes.
 * corner_z[4]: FL, FR, RL, RR vertical displacements [m]
 * track_f, track_r: front and rear track widths [m]
 * wheelbase: distance between axles [m]
 * Complexity: O(1)
 */
FullCarModes fullcar_mode_decomposition(const double *corner_z,
                                        double track_f, double track_r,
                                        double wheelbase);

#ifdef __cplusplus
}
#endif

#endif /* SUSPENSION_CONTROL_H */
