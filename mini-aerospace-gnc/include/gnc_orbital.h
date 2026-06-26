/**
 * @file gnc_orbital.h
 * @brief Orbital Mechanics: Keplerian Motion, Perturbations, and Maneuvers
 *
 * Implements two-body orbital mechanics (Kepler's equation, state
 * propagation, element conversion), common orbit perturbations (J2,
 * atmospheric drag), and impulsive maneuvers (Hohmann, bi-elliptic,
 * plane change, phasing).
 *
 * Knowledge Coverage:
 *   L1 - orbital_state_cart_t, orbital_state_keplerian_t,
 *        orbital_state_equinoctial_t type definitions
 *   L2 - Two-body problem, orbital energy, angular momentum conservation
 *   L3 - Conic sections, vis-viva equation, Kepler's equation as
 *        transcendental algebraic equation
 *   L4 - Kepler's laws, conservation of energy/angular momentum,
 *        Newton's law of gravitation F = -GMm/r^2
 *   L5 - Kepler solver (Newton-Raphson), Keplerian/Cartesian conversion,
 *        two-body propagation (f/g functions, Goodyear), J2 secular
 *        perturbation, Gauss variational equations, Hohmann/bi-elliptic/
 *        plane-change maneuvers, Lambert solver (Battin/Gauss),
 *        Clohessy-Wiltshire relative motion
 *   L7 - Orbit maintenance, ground track repetition, sun-synchronous
 *        orbit design, geostationary station-keeping
 *
 * Ref: Vallado (2013); Bate, Mueller & White (1971); Battin (1999)
 * School: Stanford AA271, MIT 16.31, Caltech CDS 110, Georgia Tech AE6530
 */

#ifndef GNC_ORBITAL_H
#define GNC_ORBITAL_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L4 — Kepler's Equation and Universal Variables
 *
 * Elliptic: M = E - e*sin(E), solve for E given M,e (O(1) convergence
 *   with Newton-Raphson, initial guess E0 = M + e*sin(M)/(1-sin(M+e)+sin(M)))
 * Hyperbolic: Mh = e*sinh(F) - F (for e > 1)
 * Universal: uses Stumpff functions c0,c1,c2,c3 for robust propagation
 *   across all conic types. Ref: Battin (1999) Ch.4; Vallado (2013) Ch.2
 * ========================================================================= */

/** Solve Kepler's elliptic equation M = E - e*sin(E) for E.
 *  O(N) with N typically 3-5 iterations. Tolerance 1e-12. */
double kepler_solve_elliptic(double M, double e, int *iterations);

/** Solve Kepler's hyperbolic equation Mh = e*sinh(F) - F for F. */
double kepler_solve_hyperbolic(double Mh, double e, int *iterations);

/** Universal Kepler solver using Stumpff functions. Handles all conic
 *  types (elliptic, parabolic, hyperbolic) in a unified formulation.
 *  Given r0, v0, mu, dt: returns r, v at t0+dt.
 *  Ref: Battin (1999) Ch.4.5; Vallado (2013) Algorithm 8 */
void kepler_universal(vec3_t r0, vec3_t v0, double mu, double dt,
                      vec3_t *r_out, vec3_t *v_out);

/* =========================================================================
 * L5 — Keplerian <-> Cartesian Conversion
 *
 * Cartesian to Keplerian:
 *   h = r x v (angular momentum), n = K x h (node vector)
 *   e_vec = (v x h)/mu - r/|r| (eccentricity vector)
 *   a = -mu/(2*energy), e = |e_vec|, i = acos(hz/|h|)
 *   Omega = acos(nx/|n|), omega = acos(n*e_vec/(|n|*|e_vec|))
 *   nu = acos(e_vec*r/(|e_vec|*|r|))
 *
 * Keplerian to Cartesian:
 *   r_pqw = [r*cos(nu), r*sin(nu), 0] where r = a*(1-e^2)/(1+e*cos(nu))
 *   v_pqw = [-sqrt(mu/p)*sin(nu), sqrt(mu/p)*(e+cos(nu)), 0]
 *   r_eci = DCM * r_pqw, v_eci = DCM * v_pqw
 *
 * Ref: Vallado (2013) Algorithm 9, 10
 * ========================================================================= */

orbital_state_cart_t keplerian_to_cartesian(const orbital_state_keplerian_t *kep,
                                              double mu);
orbital_state_keplerian_t cartesian_to_keplerian(const orbital_state_cart_t *cart,
                                                   double mu);

/* =========================================================================
 * L5 — Orbit Propagation
 *
 * Two-body propagation using Lagrange coefficients (f,g series):
 *   r(t) = f*r0 + g*v0, v(t) = fdot*r0 + gdot*v0
 * where f,g depend on universal anomaly chi.
 *
 * Also supports numerical integration of equations of motion with
 * perturbations (J2, drag, third-body). See gauss_vop below.
 * ========================================================================= */

/** Two-body propagation using universal variables (Goodyear method).
 *  Handles all conic types. The recommended general-purpose propagator. */
void orbit_propagate_two_body(vec3_t r0, vec3_t v0, double mu, double dt,
                               vec3_t *r_out, vec3_t *v_out);

/** f/g series computation for given r0,v0,dt. Returns Lagrange coefficients. */
void orbit_fg_series(vec3_t r0, vec3_t v0, double mu, double dt,
                     double *f, double *g, double *fdot, double *gdot);

/* =========================================================================
 * L5 — Orbital Period, Energy, Angular Momentum
 * ========================================================================= */

double orbit_period(double a, double mu);
double orbit_energy(vec3_t r, vec3_t v, double mu);
vec3_t  orbit_angular_momentum(vec3_t r, vec3_t v);
double orbit_eccentricity(vec3_t r, vec3_t v, double mu);
double orbit_semi_major_axis(vec3_t r, vec3_t v, double mu);

/* =========================================================================
 * L5 — J2 Perturbation (Earth Oblateness)
 *
 * J2 is the dominant gravitational perturbation for LEO satellites.
 * Acceleration due to J2 in ECI (approximate): a_J2 = -grad(U_J2)
 * U_J2 = mu/r * J2 * (R_earth/r)^2 * P2(sin(phi))
 * where P2(x) = (3x^2 - 1)/2, phi = geocentric latitude.
 *
 * Secular effects: dOmega/dt (RAAN precession), domega/dt (apsidal rotation)
 *   dOmega/dt = -3/2 * n * J2 * (R_e/p)^2 * cos(i)
 *   domega/dt  = 3/4 * n * J2 * (R_e/p)^2 * (5*cos^2(i) - 1)
 * where n = sqrt(mu/a^3), p = a*(1-e^2).
 *
 * Ref: Vallado (2013) Ch.8; Kaula (1966)
 * ========================================================================= */

vec3_t perturbation_accel_j2(vec3_t r_eci, double mu, double J2, double R_eq);

/** Secular RAAN precession rate (rad/s) due to J2. */
double j2_raan_rate(double a, double e, double i, double mu, double J2, double R_eq);

/** Secular apsidal rotation rate (rad/s) due to J2. */
double j2_aop_rate(double a, double e, double i, double mu, double J2, double R_eq);

/** Sun-synchronous orbit: dOmega/dt = dOmega_sun/dt = 1.991e-7 rad/s.
 *  Compute inclination for sun-synchronous condition given a,e. */
double sun_sync_inclination(double a, double e, double mu, double J2, double R_eq);

/* =========================================================================
 * L5 — Atmospheric Drag Perturbation
 *
 * Simplified exponential atmosphere model (scale height H).
 * Density: rho = rho0 * exp(-(alt - alt0)/H)
 *
 * Acceleration: a_drag = -0.5 * rho * |v_rel| * (C_D * A / m) * v_rel
 * where v_rel = v - omega_earth x r (atmosphere co-rotates).
 * ========================================================================= */

double atmosphere_density_exponential(double altitude_m);
vec3_t perturbation_accel_drag(vec3_t r_eci, vec3_t v_eci, double cd,
                                double area, double mass, double omega_earth);

/* =========================================================================
 * L5 — Gauss Variational Equations (GVE)
 *
 * Time variation of Keplerian elements under perturbation accelerations
 * expressed in RSW (Radial-Transverse-Normal) frame.
 *
 * da/dt = 2*a^2/h * (e*sin(nu)*a_R + p/r*a_S)
 * de/dt = 1/h * (p*sin(nu)*a_R + ((p+r)*cos(nu)+r*e)*a_S)
 * di/dt = r*cos(u)/h * a_W
 * dOmega/dt = r*sin(u)/(h*sin(i)) * a_W
 * domega/dt = 1/(h*e) * (-p*cos(nu)*a_R + (p+r)*sin(nu)*a_S) - cos(i)*dOmega/dt
 * dnu/dt = h/r^2 + 1/(h*e) * (p*cos(nu)*a_R - (p+r)*sin(nu)*a_S)
 *
 * where p = a*(1-e^2), h = |r x v|, u = omega + nu, r = p/(1+e*cos(nu))
 *
 * Ref: Vallado (2013) Algorithm 65; Battin (1999) Ch.10
 * ========================================================================= */

/** Compute Keplerian element rates given perturbation acceleration in RSW.
 *  accel_rsw[0]=radial, [1]=transverse, [2]=normal. */
void gauss_variational_equations(const orbital_state_keplerian_t *kep,
                                  const double accel_rsw[3], double mu,
                                  double *da, double *de, double *di,
                                  double *dOmega, double *domega, double *dnu);

/* =========================================================================
 * L5 — Impulsive Orbital Maneuvers (Hohmann, Bi-elliptic, Plane Change)
 *
 * Hohmann transfer: most efficient coplanar circular-to-circular transfer.
 *   DeltaV1 = sqrt(mu/r1)*(sqrt(2*r2/(r1+r2)) - 1)
 *   DeltaV2 = sqrt(mu/r2)*(1 - sqrt(2*r1/(r1+r2)))
 *
 * Bi-elliptic transfer: more efficient than Hohmann when r2/r1 > ~11.94.
 *
 * Plane change: pure inclination change at given orbital position.
 *   DeltaV = 2*v*sin(delta_i/2)
 *   Most efficient at apoapsis (lowest v).
 *
 * Combined maneuver (plane change + altitude change):
 *   DeltaV = sqrt(v1^2 + v2^2 - 2*v1*v2*cos(delta_i))
 *
 * Ref: Vallado (2013) Ch.6; Bate, Mueller & White (1971) Ch.7
 * ========================================================================= */

/** Hohmann transfer delta-V. r1=initial radius, r2=final radius (either >r1). */
void hohmann_transfer(double r1, double r2, double mu,
                      double *dv1, double *dv2, double *tof);

/** Bi-elliptic transfer delta-V. r1=init, r2=final, rb=intermediate apogee. */
void bielliptic_transfer(double r1, double r2, double rb, double mu,
                          double *dv_total, double *tof);

/** Simple plane change delta-V at given orbital speed. */
double plane_change_dv(double v, double delta_i_rad);

/** Combined plane change and circularization from transfer ellipse. */
double combined_maneuver_dv(double v1, double v2, double delta_i_rad);

/* =========================================================================
 * L5 — Lambert's Problem (Two-Point Boundary Value Problem)
 *
 * Given r1, r2, and time-of-flight dt, find the transfer orbit.
 * Uses Battin's method (robust for all geometries, including 180-deg
 * transfer and multi-revolution cases).
 *
 * Ref: Battin (1999) Ch.7; Vallado (2013) Algorithm 55
 * ========================================================================= */

/** Solve Lambert's problem. Returns 0 on success. v1,v2 are initial
 *  and final velocity vectors of the transfer orbit. */
int lambert_battin(vec3_t r1, vec3_t r2, double dt, double mu,
                   bool prograde, vec3_t *v1, vec3_t *v2);

/* =========================================================================
 * L5 — Clohessy-Wiltshire (HCW) Relative Motion
 *
 * Linearized relative motion in LVLH frame for circular reference orbit:
 *   xddot - 2*n*ydot - 3*n^2*x = a_x
 *   yddot + 2*n*xdot = a_y
 *   zddot + n^2*z = a_z
 * where n = mean motion of reference orbit.
 *
 * Closed-form solution for unforced motion (a=0):
 *   x(t) = xdot0/n * sin(nt) - (3*x0 + 2*ydot0/n) * cos(nt) + (4*x0 + 2*ydot0/n)
 *   y(t) = (6*x0 + 4*ydot0/n) * sin(nt) + 2*xdot0/n * cos(nt)
 *          - (6*n*x0 + 3*ydot0)*t + (y0 - 2*xdot0/n)
 *   z(t) = z0 * cos(nt) + zdot0/n * sin(nt)
 *
 * Ref: Clohessy & Wiltshire, JASS 27(9):653-658 (1960)
 * ========================================================================= */

/** Propagate relative motion using HCW closed-form solution.
 *  n = sqrt(mu/a^3) is reference orbit mean motion.
 *  Input: rel_pos0, rel_vel0 in LVLH frame at t=0.
 *  Output: rel_pos, rel_vel at time t. */
void hcw_propagate(vec3_t rel_pos0, vec3_t rel_vel0, double n, double t,
                   vec3_t *rel_pos, vec3_t *rel_vel);

/** Initial condition for passive safety ellipse (no along-track drift).
 *  ydot0 = -2*n*x0 ensures bounded relative motion. */
void hcw_passive_safety_ic(double n, double x0, double z0, double phase,
                            vec3_t *rel_pos0, vec3_t *rel_vel0);

/* =========================================================================
 * L5 — Orbit Visibility and Access
 * ========================================================================= */

/** Compute eclipse entry/exit for circular orbit. Returns fraction of
 *  orbit in shadow (0 = no eclipse, 1 = fully eclipsed). */
double eclipse_fraction(double a, double i, double sun_ra, double sun_dec,
                         double R_earth);

/** Visibility duration between two satellites (minutes per orbit). */
double intersat_visibility(double a1, double i1, double raan1,
                            double a2, double i2, double raan2,
                            double R_earth);

#ifdef __cplusplus
}
#endif

#endif /* GNC_ORBITAL_H */
