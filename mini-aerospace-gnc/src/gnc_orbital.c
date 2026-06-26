/**
 * @file gnc_orbital.c
 * @brief Orbital mechanics implementations: Kepler, propagation, maneuvers
 */
#include "gnc_orbital.h"
#include <math.h>
#include <string.h>

/* Stumpff functions for universal Kepler solver. Ref: Battin (1999) Ch.4 */
static double stumpff_c2(double psi) {
    if (psi > 1e-6) return (1.0 - cos(sqrt(psi))) / psi;
    if (psi < -1e-6) return (cosh(sqrt(-psi)) - 1.0) / (-psi);
    return 0.5;
}
static double stumpff_c3(double psi) {
    if (psi > 1e-6) return (sqrt(psi) - sin(sqrt(psi))) / (psi*sqrt(psi));
    if (psi < -1e-6) return (sinh(sqrt(-psi)) - sqrt(-psi)) / ((-psi)*sqrt(-psi));
    return 1.0/6.0;
}

double kepler_solve_elliptic(double M, double e, int *iterations) {
    double E = M + e*sin(M)/(1.0 - sin(M+e) + sin(M));
    if (!isfinite(E)) E = M;
    int iter;
    for (iter = 0; iter < 20; iter++) {
        double dE = (E - e*sin(E) - M) / (1.0 - e*cos(E));
        E -= dE;
        if (fabs(dE) < 1e-12) break;
    }
    if (iterations) *iterations = iter;
    return E;
}

double kepler_solve_hyperbolic(double Mh, double e, int *iterations) {
    double F = Mh;
    int iter;
    for (iter = 0; iter < 20; iter++) {
        double dF = (e*sinh(F) - F - Mh) / (e*cosh(F) - 1.0);
        F -= dF;
        if (fabs(dF) < 1e-12) break;
    }
    if (iterations) *iterations = iter;
    return F;
}

void kepler_universal(vec3_t r0, vec3_t v0, double mu, double dt,
                      vec3_t *r_out, vec3_t *v_out) {
    double r0_mag = vec3_norm(r0);
    double v0_sq = vec3_norm_sq(v0);
    double alpha = 2.0*mu/r0_mag - v0_sq;
    double rdotv = vec3_dot(r0, v0);
    /* Initial guess for chi */
    double chi = sqrt(mu)*fabs(alpha)*dt;
    if (fabs(alpha) > 1e-10) chi /= alpha;
    int iter;
    for (iter = 0; iter < 50; iter++) {
        double chi2 = chi*chi;
        double psi = alpha*chi2;
        double c2 = stumpff_c2(psi);
        double c3 = stumpff_c3(psi);
        double r = chi2*c2 + rdotv/sqrt(mu)*chi*(1.0 - psi*c3) + r0_mag*(1.0 - psi*c2);
        double dchi = (sqrt(mu)*dt - chi2*chi*c3 - rdotv/sqrt(mu)*chi2*c2 - r0_mag*chi*(1.0-psi*c3)) / r;
        chi += dchi;
        if (fabs(dchi) < 1e-12) break;
    }
    double chi2 = chi*chi;
    double psi = alpha*chi2;
    double c2 = stumpff_c2(psi), c3 = stumpff_c3(psi);
    double r = chi2*c2 + rdotv/sqrt(mu)*chi*(1.0-psi*c3) + r0_mag*(1.0-psi*c2);
    double f = 1.0 - chi2/r0_mag*c2;
    double g = dt - chi2*chi/sqrt(mu)*c3;
    double fdot = sqrt(mu)/(r*r0_mag)*chi*(psi*c3 - 1.0);
    double gdot = 1.0 - chi2/r*c2;
    r_out->x = f*r0.x + g*v0.x;
    r_out->y = f*r0.y + g*v0.y;
    r_out->z = f*r0.z + g*v0.z;
    v_out->x = fdot*r0.x + gdot*v0.x;
    v_out->y = fdot*r0.y + gdot*v0.y;
    v_out->z = fdot*r0.z + gdot*v0.z;
}

void orbit_propagate_two_body(vec3_t r0, vec3_t v0, double mu, double dt,
                               vec3_t *r_out, vec3_t *v_out) {
    kepler_universal(r0, v0, mu, dt, r_out, v_out);
}

void orbit_fg_series(vec3_t r0, vec3_t v0, double mu, double dt,
                     double *f, double *g, double *fdot, double *gdot) {
    double r0_mag = vec3_norm(r0);
    double alpha = 2.0*mu/r0_mag - vec3_norm_sq(v0);
    double rdotv = vec3_dot(r0, v0);
    double chi = sqrt(mu)*fabs(alpha)*dt;
    if (fabs(alpha) > 1e-10) chi /= alpha;
    double chi2 = chi*chi, psi = alpha*chi2;
    double c2 = stumpff_c2(psi), c3 = stumpff_c3(psi);
    double r = chi2*c2 + rdotv/sqrt(mu)*chi*(1.0-psi*c3) + r0_mag*(1.0-psi*c2);
    *f = 1.0 - chi2/r0_mag*c2;
    *g = dt - chi2*chi/sqrt(mu)*c3;
    *fdot = sqrt(mu)/(r*r0_mag)*chi*(psi*c3-1.0);
    *gdot = 1.0 - chi2/r*c2;
}

double orbit_period(double a, double mu) { return 2.0*M_PI*sqrt(a*a*a/mu); }
double orbit_energy(vec3_t r, vec3_t v, double mu) { return 0.5*vec3_norm_sq(v) - mu/vec3_norm(r); }
vec3_t orbit_angular_momentum(vec3_t r, vec3_t v) { return vec3_cross(r,v); }
double orbit_eccentricity(vec3_t r, vec3_t v, double mu) {
    vec3_t h = vec3_cross(r,v);
    vec3_t e = vec3_sub(vec3_scale(vec3_cross(v,h),1.0/mu), vec3_normalize(r));
    return vec3_norm(e);
}
double orbit_semi_major_axis(vec3_t r, vec3_t v, double mu) {
    double E = orbit_energy(r,v,mu);
    return (fabs(E) > 1e-30) ? -mu/(2.0*E) : 1e30;
}

/* J2 perturbation acceleration */
vec3_t perturbation_accel_j2(vec3_t r_eci, double mu, double J2, double R_eq) {
    double r = vec3_norm(r_eci);
    if (r < 1.0) return VEC3_ZERO;
    double factor = -1.5*J2*mu*R_eq*R_eq/(r*r*r*r*r);
    double z_r = r_eci.z/r;
    double z_r2 = z_r*z_r;
    vec3_t a;
    a.x = factor * r_eci.x/r * (1.0 - 5.0*z_r2);
    a.y = factor * r_eci.y/r * (1.0 - 5.0*z_r2);
    a.z = factor * r_eci.z/r * (3.0 - 5.0*z_r2);
    return a;
}

double j2_raan_rate(double a, double e, double i, double mu, double J2, double R_eq) {
    double n = sqrt(mu/(a*a*a));
    double p = a*(1.0-e*e);
    return -1.5*n*J2*(R_eq*R_eq)/(p*p)*cos(i);
}
double j2_aop_rate(double a, double e, double i, double mu, double J2, double R_eq) {
    double n = sqrt(mu/(a*a*a));
    double p = a*(1.0-e*e);
    return 0.75*n*J2*(R_eq*R_eq)/(p*p)*(5.0*cos(i)*cos(i)-1.0);
}
double sun_sync_inclination(double a, double e, double mu, double J2, double R_eq) {
    double n = sqrt(mu/(a*a*a));
    double p = a*(1.0-e*e);
    double cos_i = 1.991e-7 * (-2.0*p*p) / (3.0*n*J2*R_eq*R_eq);
    if (cos_i < -1.0) cos_i = -1.0; if (cos_i > 1.0) cos_i = 1.0;
    return acos(cos_i);
}

double atmosphere_density_exponential(double altitude_m) {
    /* Simplified exponential atmosphere: rho0 = 1.225 kg/m^3 at 0 km, H = 8.5 km */
    double rho0 = 1.225, H = 8500.0;
    return rho0 * exp(-altitude_m / H);
}
vec3_t perturbation_accel_drag(vec3_t r_eci, vec3_t v_eci, double cd,
                                double area, double mass, double omega_earth) {
    vec3_t v_atm = vec3_sub(v_eci, vec3_cross((vec3_t){0,0,omega_earth}, r_eci));
    double v_rel = vec3_norm(v_atm);
    if (v_rel < 1e-6) return VEC3_ZERO;
    double alt = vec3_norm(r_eci) - R_EARTH;
    double rho = atmosphere_density_exponential(alt);
    double accel = 0.5*rho*v_rel*v_rel*cd*area/mass;
    return vec3_scale(vec3_normalize(v_atm), -accel);
}

void gauss_variational_equations(const orbital_state_keplerian_t *kep,
                                  const double accel_rsw[3], double mu,
                                  double *da, double *de, double *di,
                                  double *dOmega, double *domega, double *dnu) {
    double a = kep->a, e = kep->e, i = kep->i;
    double nu = kep->true_anomaly;
    double p = a*(1.0-e*e);
    double r = p/(1.0+e*cos(nu));
    double h = sqrt(mu*p);
    double u = kep->aop + nu;
    double aR = accel_rsw[0], aS = accel_rsw[1], aW = accel_rsw[2];
    *da = 2.0*a*a/h*(e*sin(nu)*aR + p/r*aS);
    *de = 1.0/h*(p*sin(nu)*aR + ((p+r)*cos(nu)+r*e)*aS);
    *di = r*cos(u)/h*aW;
    *dOmega = r*sin(u)/(h*sin(i))*aW;
    *domega = 1.0/(h*e)*(-p*cos(nu)*aR+(p+r)*sin(nu)*aS) - cos(i)*(*dOmega);
    *dnu = h/(r*r) + 1.0/(h*e)*(p*cos(nu)*aR-(p+r)*sin(nu)*aS);
}

void hohmann_transfer(double r1, double r2, double mu, double *dv1, double *dv2, double *tof) {
    double a_t = (r1+r2)/2.0;
    double v1 = sqrt(mu/r1);
    double v_t1 = sqrt(2.0*mu/r1 - mu/a_t);
    double v2 = sqrt(mu/r2);
    double v_t2 = sqrt(2.0*mu/r2 - mu/a_t);
    *dv1 = v_t1 - v1;
    *dv2 = v2 - v_t2;
    *tof = M_PI*sqrt(a_t*a_t*a_t/mu);
}
void bielliptic_transfer(double r1, double r2, double rb, double mu,
                          double *dv_total, double *tof) {
    double dv1a, dv2a, tof1, dv1b, dv2b, tof2;
    hohmann_transfer(r1, rb, mu, &dv1a, &dv2a, &tof1);
    hohmann_transfer(rb, r2, mu, &dv1b, &dv2b, &tof2);
    *dv_total = dv1a + dv2a + dv1b + dv2b;
    *tof = tof1 + tof2;
}
double plane_change_dv(double v, double delta_i_rad) { return 2.0*v*sin(delta_i_rad/2.0); }
double combined_maneuver_dv(double v1, double v2, double delta_i_rad) {
    return sqrt(v1*v1+v2*v2-2.0*v1*v2*cos(delta_i_rad));
}

int lambert_battin(vec3_t r1, vec3_t r2, double dt, double mu,
                   bool prograde, vec3_t *v1, vec3_t *v2) {
    double r1_mag = vec3_norm(r1), r2_mag = vec3_norm(r2);
    double c12 = vec3_dot(r1, r2)/(r1_mag*r2_mag);
    double theta = acos(c12);
    double A = sin(theta)*sqrt(r1_mag*r2_mag/(1.0-c12));
    if (A < 1e-30) return -1;
    double z_low = -1e6, z_up = 1e6;
    double z = 0.0;
    for (int iter = 0; iter < 30; iter++) {
        double S, C;
        if (z > 1e-6) {
            double sz = sqrt(z);
            S = (sz - sin(sz))/(sz*sz*sz);
            C = (1.0-cos(sz))/z;
        } else if (z < -1e-6) {
            double sz = sqrt(-z);
            S = (sinh(sz)-sz)/(sz*sz*(-z));
            C = (cosh(sz)-1.0)/(-z);
        } else { S = 1.0/6.0; C = 0.5; }
        double y = r1_mag+r2_mag+A*(z*S-1.0)/sqrt(C);
        double x = sqrt(y/C);
        double t = (x*x*x*S+A*sqrt(y))/sqrt(mu);
        if (t < dt) z_low = z; else z_up = z;
        z = (z_low+z_up)/2.0;
        if (fabs(z_up-z_low) < 1e-10) break;
    }
    double S, C;
    if (z > 1e-6) { double sz=sqrt(z); S=(sz-sin(sz))/(sz*sz*sz); C=(1.0-cos(sz))/z; }
    else if (z < -1e-6) { double sz=sqrt(-z); S=(sinh(sz)-sz)/(sz*sz*(-z)); C=(cosh(sz)-1.0)/(-z); }
    else { S=1.0/6.0; C=0.5; }
    double y = r1_mag+r2_mag+A*(z*S-1.0)/sqrt(C);
    double f = 1.0-y/r1_mag, g = A*sqrt(y/mu), gdot = 1.0-y/r2_mag;
    v1->x=(r2.x-f*r1.x)/g; v1->y=(r2.y-f*r1.y)/g; v1->z=(r2.z-f*r1.z)/g;
    v2->x=(gdot*r2.x-r1.x)/g; v2->y=(gdot*r2.y-r1.y)/g; v2->z=(gdot*r2.z-r1.z)/g;
    return 0;
}

void hcw_propagate(vec3_t rel_pos0, vec3_t rel_vel0, double n, double t,
                   vec3_t *rel_pos, vec3_t *rel_vel) {
    double x0=rel_pos0.x, y0=rel_pos0.y, z0=rel_pos0.z;
    double dx0=rel_vel0.x, dy0=rel_vel0.y, dz0=rel_vel0.z;
    double nt=n*t, s=sin(nt), c=cos(nt);
    rel_pos->x = dx0/n*s - (3.0*x0+2.0*dy0/n)*c + (4.0*x0+2.0*dy0/n);
    rel_pos->y = (6.0*x0+4.0*dy0/n)*s + 2.0*dx0/n*c - (6.0*n*x0+3.0*dy0)*t + (y0-2.0*dx0/n);
    rel_pos->z = z0*c + dz0/n*s;
    rel_vel->x = dx0*c + (3.0*n*x0+2.0*dy0)*s;
    rel_vel->y = (6.0*n*x0+4.0*dy0)*c - 2.0*dx0*s - (6.0*n*x0+3.0*dy0);
    rel_vel->z = -z0*n*s + dz0*c;
}
void hcw_passive_safety_ic(double n, double x0, double z0, double phase,
                            vec3_t *rel_pos0, vec3_t *rel_vel0) {
    rel_pos0->x = x0; rel_pos0->y = 0; rel_pos0->z = z0*cos(phase);
    rel_vel0->x = 0; rel_vel0->y = -2.0*n*x0; rel_vel0->z = -z0*n*sin(phase);
}

double eclipse_fraction(double a, double i, double sun_ra, double sun_dec, double R_earth) {
    double R = a, beta = M_PI/2.0-acos(sin(i)*sin(sun_dec)+cos(i)*cos(sun_dec)*cos(sun_ra));
    double rho = asin(R_earth/(R_earth+R));
    if (beta > rho) return 0.0;
    if (beta < -rho) return 1.0;
    return acos(cos(rho)/cos(beta))/M_PI;
}
double intersat_visibility(double a1, double i1, double raan1,
                            double a2, double i2, double raan2, double R_earth) {
    /* Approximate: visibility when inter-satellite range < 2*sqrt(a^2-R_earth^2) */
    double a = (a1+a2)/2.0;
    return M_PI*sqrt(a*a*a/MU_EARTH)/60.0; /* simplified */
}
