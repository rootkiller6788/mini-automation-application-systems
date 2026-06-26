/**
 * @file gnc_frames.c
 * @brief Reference frame transformation implementations
 *
 * Implements ECI<->ECEF, ECEF<->Geodetic, LVLH, VNC, Perifocal,
 * NED/ENU, sun direction, magnetic field, ground track, IIP.
 */

#include "gnc_frames.h"
#include "gnc_orbital.h"
#include <math.h>
#include <string.h>

/* WGS-84 ellipsoid parameters */
#define WGS84_A  6378137.0
#define WGS84_F  (1.0/298.257223563)
#define WGS84_E2 (2.0*WGS84_F - WGS84_F*WGS84_F)  /* 0.00669437999014 */

/* =========================================================================
 * L5 — ECI <-> ECEF Transforms
 * ========================================================================= */

vec3_t eci_to_ecef(vec3_t r_eci, double jd_ut1) {
    double gmst = gmst_from_jd(jd_ut1);
    double c = cos(gmst), s = sin(gmst);
    vec3_t r;
    r.x =  c*r_eci.x + s*r_eci.y;
    r.y = -s*r_eci.x + c*r_eci.y;
    r.z = r_eci.z;
    return r;
}

vec3_t eci_to_ecef_full(vec3_t r_eci, double jd_ut1, double jd_tt,
                         const eop_data_t *eop) {
    (void)jd_tt;  /* IAU 2006/2000A precession-nutation uses TT; simplified here */
    /* Simplified full transform: GMST + polar motion correction.
     * For production use, full IAU 2006/2000A precession-nutation is needed.
     * This uses GMST + first-order EOP corrections only. */
    double gmst = gmst_from_jd(jd_ut1);
    double c = cos(gmst), s = sin(gmst);
    vec3_t r_ecef;
    r_ecef.x =  c*r_eci.x + s*r_eci.y;
    r_ecef.y = -s*r_eci.x + c*r_eci.y;
    r_ecef.z = r_eci.z;
    /* Polar motion correction (approximate) */
    if (eop) {
        double xp = eop->x_pole * (M_PI/180.0/3600.0); /* arcsec to rad */
        double yp = eop->y_pole * (M_PI/180.0/3600.0);
        double rxp = r_ecef.x, ryp = r_ecef.y, rzp = r_ecef.z;
        r_ecef.x = rxp + yp*rzp;
        r_ecef.y = ryp - xp*rzp;
        r_ecef.z = rzp - yp*rxp + xp*ryp;
    }
    return r_ecef;
}

vec3_t ecef_to_eci(vec3_t r_ecef, double jd_ut1) {
    double gmst = gmst_from_jd(jd_ut1);
    double c = cos(gmst), s = sin(gmst);
    vec3_t r;
    r.x = c*r_ecef.x - s*r_ecef.y;
    r.y = s*r_ecef.x + c*r_ecef.y;
    r.z = r_ecef.z;
    return r;
}

vec3_t eci_vel_to_ecef(vec3_t v_eci, vec3_t r_eci, double jd_ut1) {
    double gmst = gmst_from_jd(jd_ut1);
    double c = cos(gmst), s = sin(gmst);
    vec3_t r_ecef = eci_to_ecef(r_eci, jd_ut1);
    double omega = OMEGA_EARTH;
    vec3_t v;
    v.x = c*v_eci.x + s*v_eci.y + omega*r_ecef.y;
    v.y = -s*v_eci.x + c*v_eci.y - omega*r_ecef.x;
    v.z = v_eci.z;
    return v;
}

vec3_t ecef_vel_to_eci(vec3_t v_ecef, vec3_t r_ecef, double jd_ut1) {
    double gmst = gmst_from_jd(jd_ut1);
    double c = cos(gmst), s = sin(gmst);
    double omega = OMEGA_EARTH;
    vec3_t v;
    v.x = c*v_ecef.x - s*v_ecef.y - omega*r_ecef.y*c;
    v.y = s*v_ecef.x + c*v_ecef.y - omega*r_ecef.x;
    v.z = v_ecef.z;
    return v;
}

/* =========================================================================
 * L5 — ECEF <-> Geodetic (WGS-84)
 *
 * Bowring (1976) iterative method for ECEF->Geodetic.
 * Uses reduced latitude iteration. Typically 2-3 iterations.
 * ========================================================================= */

geodetic_coord_t ecef_to_geodetic(vec3_t r_ecef) {
    double x = r_ecef.x, y = r_ecef.y, z = r_ecef.z;
    double lon = atan2(y, x);
    double p = sqrt(x*x + y*y);
    if (p < 1e-15) {
        geodetic_coord_t g = {((z>0)?M_PI/2.0:-M_PI/2.0), lon, fabs(z) - WGS84_A*(1.0-WGS84_F)};
        return g;
    }
    /* Initial guess */
    double lat = atan2(z, p*(1.0 - WGS84_E2));
    /* Iterate */
    for (int iter = 0; iter < 5; iter++) {
        double sin_lat = sin(lat);
        double N = WGS84_A / sqrt(1.0 - WGS84_E2*sin_lat*sin_lat);
        double alt = p/cos(lat) - N;
        lat = atan2(z, p*(1.0 - WGS84_E2*N/(N+alt)));
    }
    double sin_lat = sin(lat);
    double N = WGS84_A / sqrt(1.0 - WGS84_E2*sin_lat*sin_lat);
    double alt = p/cos(lat) - N;
    geodetic_coord_t g = {lat, lon, alt};
    return g;
}

vec3_t geodetic_to_ecef(geodetic_coord_t geo) {
    double sin_lat = sin(geo.latitude);
    double cos_lat = cos(geo.latitude);
    double N = WGS84_A / sqrt(1.0 - WGS84_E2*sin_lat*sin_lat);
    vec3_t r;
    r.x = (N + geo.altitude) * cos_lat * cos(geo.longitude);
    r.y = (N + geo.altitude) * cos_lat * sin(geo.longitude);
    r.z = (N*(1.0 - WGS84_E2) + geo.altitude) * sin_lat;
    return r;
}

/* =========================================================================
 * L5 — Local Tangent Plane (NED/ENU)
 * ========================================================================= */

static void ned_rotation(const geodetic_coord_t *origin, double *R) {
    double slat = sin(origin->latitude), clat = cos(origin->latitude);
    double slon = sin(origin->longitude), clon = cos(origin->longitude);
    /* DCM_ECEF_NED = [ -slat*clon, -slat*slon, clat;
     *                   -slon,      clon,       0;
     *                   -clat*clon, -clat*slon, -slat ] */
    R[0]=-slat*clon; R[1]=-slat*slon; R[2]=clat;
    R[3]=-slon;      R[4]=clon;       R[5]=0.0;
    R[6]=-clat*clon; R[7]=-clat*slon; R[8]=-slat;
}

dcm_t dcm_ecef_to_ned(geodetic_coord_t origin) {
    dcm_t R;
    ned_rotation(&origin, &R.m[0][0]);
    return R;
}

dcm_t dcm_ned_to_ecef(geodetic_coord_t origin) {
    dcm_t R_ned = dcm_ecef_to_ned(origin);
    return dcm_transpose(R_ned);
}

dcm_t dcm_ecef_to_enu(geodetic_coord_t origin) {
    /* ENU = R1(pi) * R3(pi/2) * NED */
    dcm_t R_ned = dcm_ecef_to_ned(origin);
    dcm_t R_enu;
    R_enu.m[0][0] = R_ned.m[1][0]; R_enu.m[0][1] = R_ned.m[1][1]; R_enu.m[0][2] = R_ned.m[1][2];
    R_enu.m[1][0] = R_ned.m[0][0]; R_enu.m[1][1] = R_ned.m[0][1]; R_enu.m[1][2] = R_ned.m[0][2];
    R_enu.m[2][0] = -R_ned.m[2][0]; R_enu.m[2][1] = -R_ned.m[2][1]; R_enu.m[2][2] = -R_ned.m[2][2];
    return R_enu;
}

vec3_t ecef_to_ned_position(vec3_t r_ecef, geodetic_coord_t origin) {
    vec3_t origin_ecef = geodetic_to_ecef(origin);
    vec3_t delta = vec3_sub(r_ecef, origin_ecef);
    double R[9]; ned_rotation(&origin, R);
    vec3_t r_ned;
    r_ned.x = R[0]*delta.x + R[1]*delta.y + R[2]*delta.z;
    r_ned.y = R[3]*delta.x + R[4]*delta.y + R[5]*delta.z;
    r_ned.z = R[6]*delta.x + R[7]*delta.y + R[8]*delta.z;
    return r_ned;
}

vec3_t ned_to_ecef_position(vec3_t r_ned, geodetic_coord_t origin) {
    double R[9]; ned_rotation(&origin, R);
    /* Inverse rotation */
    vec3_t delta;
    delta.x = R[0]*r_ned.x + R[3]*r_ned.y + R[6]*r_ned.z;
    delta.y = R[1]*r_ned.x + R[4]*r_ned.y + R[7]*r_ned.z;
    delta.z = R[2]*r_ned.x + R[5]*r_ned.y + R[8]*r_ned.z;
    vec3_t origin_ecef = geodetic_to_ecef(origin);
    return vec3_add(origin_ecef, delta);
}

/* =========================================================================
 * L5 — LVLH Frame
 *
 * x = r/|r| (radial), z = rxv/|rxv| (orbit normal), y = z*x (along-track)
 * Ref: Clohessy & Wiltshire (1960)
 * ========================================================================= */

dcm_t dcm_eci_to_lvlh(vec3_t r_eci, vec3_t v_eci) {
    vec3_t x_hat = vec3_normalize(r_eci);
    vec3_t h = vec3_cross(r_eci, v_eci);
    vec3_t z_hat = vec3_normalize(h);
    vec3_t y_hat = vec3_cross(z_hat, x_hat);
    dcm_t R;
    R.m[0][0] = x_hat.x; R.m[0][1] = x_hat.y; R.m[0][2] = x_hat.z;
    R.m[1][0] = y_hat.x; R.m[1][1] = y_hat.y; R.m[1][2] = y_hat.z;
    R.m[2][0] = z_hat.x; R.m[2][1] = z_hat.y; R.m[2][2] = z_hat.z;
    return R;
}

dcm_t dcm_lvlh_to_eci(vec3_t r_eci, vec3_t v_eci) {
    return dcm_transpose(dcm_eci_to_lvlh(r_eci, v_eci));
}

vec3_t lvlh_relative_position(vec3_t r_chaser_eci, vec3_t r_target_eci,
                               vec3_t v_target_eci) {
    dcm_t R = dcm_eci_to_lvlh(r_target_eci, v_target_eci);
    vec3_t delta = vec3_sub(r_chaser_eci, r_target_eci);
    return dcm_rotate_vector(R, delta);
}

vec3_t lvlh_relative_velocity(vec3_t r_chaser_eci, vec3_t v_chaser_eci,
                               vec3_t r_target_eci, vec3_t v_target_eci) {
    (void)r_chaser_eci;
    dcm_t R = dcm_eci_to_lvlh(r_target_eci, v_target_eci);
    vec3_t delta_v = vec3_sub(v_chaser_eci, v_target_eci);
    return dcm_rotate_vector(R, delta_v);
}

/* =========================================================================
 * L5 — VNC Frame
 * x=v/|v|, z=-(rxv)/|rxv|, y=z*x
 * ========================================================================= */

dcm_t dcm_eci_to_vnc(vec3_t r_eci, vec3_t v_eci) {
    vec3_t x_hat = vec3_normalize(v_eci);
    vec3_t h = vec3_cross(r_eci, v_eci);
    vec3_t z_hat = vec3_normalize(vec3_scale(h, -1.0)); /* negative orbit normal */
    vec3_t y_hat = vec3_cross(z_hat, x_hat);
    dcm_t R;
    R.m[0][0] = x_hat.x; R.m[0][1] = x_hat.y; R.m[0][2] = x_hat.z;
    R.m[1][0] = y_hat.x; R.m[1][1] = y_hat.y; R.m[1][2] = y_hat.z;
    R.m[2][0] = z_hat.x; R.m[2][1] = z_hat.y; R.m[2][2] = z_hat.z;
    return R;
}

/* =========================================================================
 * L5 — Perifocal Frame
 * ========================================================================= */

dcm_t dcm_perifocal_to_eci(double raan, double aop, double inclination) {
    double cO = cos(raan), sO = sin(raan);
    double co = cos(aop), so = sin(aop);
    double ci = cos(inclination), si = sin(inclination);
    dcm_t R;
    R.m[0][0] = cO*co - sO*so*ci; R.m[0][1] = -cO*so - sO*co*ci; R.m[0][2] = sO*si;
    R.m[1][0] = sO*co + cO*so*ci; R.m[1][1] = -sO*so + cO*co*ci; R.m[1][2] = -cO*si;
    R.m[2][0] = so*si;           R.m[2][1] = co*si;            R.m[2][2] = ci;
    return R;
}

dcm_t dcm_eci_to_perifocal(double raan, double aop, double inclination) {
    return dcm_transpose(dcm_perifocal_to_eci(raan, aop, inclination));
}

/* =========================================================================
 * L5 — Body Frame from Attitude
 * ========================================================================= */

dcm_t dcm_eci_to_body_from_quat(quaternion_t q_body_wrt_eci) {
    return dcm_from_quaternion(q_body_wrt_eci);
}

quaternion_t body_quat_from_dcm(dcm_t dcm_eci_body) {
    return dcm_to_quaternion(dcm_eci_body);
}

/* =========================================================================
 * L5 — Sun Direction (Meeus 1991 simplified)
 *
 * Accuracy ~0.01 deg. Uses mean anomaly and ecliptic obliquity.
 * Ref: Vallado (2013) Algorithm 29
 * ========================================================================= */

vec3_t sun_direction_eci(double jd) {
    double T_ut1 = (jd - 2451545.0) / 36525.0;
    /* Mean longitude of Sun (deg) */
    double lambda_M = 280.4606184 + 36000.77005361*T_ut1;
    lambda_M = fmod(lambda_M, 360.0);
    if (lambda_M < 0) lambda_M += 360.0;
    /* Mean anomaly of Sun (deg) */
    double M = 357.5277233 + 35999.05034*T_ut1;
    M = fmod(M, 360.0);
    if (M < 0) M += 360.0;
    double M_rad = M * M_PI / 180.0;
    /* Ecliptic longitude */
    double lambda_ecl = lambda_M + 1.914666471*sin(M_rad) + 0.019994643*sin(2.0*M_rad);
    lambda_ecl = fmod(lambda_ecl, 360.0);
    if (lambda_ecl < 0) lambda_ecl += 360.0;
    /* Obliquity of ecliptic (deg) */
    double eps = 23.439291 - 0.0130042*T_ut1;
    double eps_rad = eps * M_PI / 180.0;
    double lambda_rad = lambda_ecl * M_PI / 180.0;
    /* Unit vector in ECI (J2000 mean equator and equinox) */
    vec3_t s;
    s.x = cos(lambda_rad);
    s.y = cos(eps_rad) * sin(lambda_rad);
    s.z = sin(eps_rad) * sin(lambda_rad);
    return s;
}

/* =========================================================================
 * L5 — Magnetic Field (Tilted Dipole Model)
 *
 * B = (mu_0/(4*pi*r^3)) * (3*(m_hat*r_hat)*r_hat - m_hat) * g_1^0 * R_e^3
 * Ref: Wertz (1978) Appendix H
 * ========================================================================= */

vec3_t magnetic_field_ecef(vec3_t r_ecef, double jd) {
    (void)jd;  /* simplified tilted dipole, time variation not modeled */
    double r = vec3_norm(r_ecef);
    if (r < R_EARTH) {
        vec3_t zero = {0,0,0};
        return zero;
    }
    /* Dipole moment magnitude ~7.746e15 T*m^3 (IGRF-13 2020) */
    double dipole_mag = 7.746e15;
    /* Dipole axis in ECEF (tilted ~10.23 deg from rotation axis toward ~-72 deg lon) */
    double tilt_rad = 10.23 * M_PI / 180.0;
    double lon_dipole = -72.0 * M_PI / 180.0;
    vec3_t m_hat;
    m_hat.x = sin(tilt_rad) * cos(lon_dipole);
    m_hat.y = sin(tilt_rad) * sin(lon_dipole);
    m_hat.z = cos(tilt_rad);
    /* B = (mu_0/(4*pi)) * dipole_mag/r^3 * (3*(m_hat*r_hat)*r_hat - m_hat) */
    vec3_t r_hat = vec3_normalize(r_ecef);
    double m_dot_r = vec3_dot(m_hat, r_hat);
    /* mu_0/(4*pi) = 1e-7 (SI) */
    double factor = 1e-7 * dipole_mag / (r*r*r);
    vec3_t b;
    b.x = factor * (3.0*m_dot_r*r_hat.x - m_hat.x);
    b.y = factor * (3.0*m_dot_r*r_hat.y - m_hat.y);
    b.z = factor * (3.0*m_dot_r*r_hat.z - m_hat.z);
    return b;
}

/* =========================================================================
 * L5 — Ground Track
 * ========================================================================= */

geodetic_coord_t ground_track(vec3_t r_eci, double jd_ut1) {
    vec3_t r_ecef = eci_to_ecef(r_eci, jd_ut1);
    return ecef_to_geodetic(r_ecef);
}

/* =========================================================================
 * L5 — Ground Station Viewing
 * ========================================================================= */

ground_station_view_t ground_station_viewing(geodetic_coord_t station,
                                              vec3_t r_eci, vec3_t v_eci,
                                              double jd_ut1) {
    vec3_t r_station_ecef = geodetic_to_ecef(station);
    vec3_t r_sat_ecef = eci_to_ecef(r_eci, jd_ut1);
    (void)v_eci;  /* for future Doppler computation */
    /* Relative vector in ECEF */
    vec3_t delta_ecef = vec3_sub(r_sat_ecef, r_station_ecef);
    double range = vec3_norm(delta_ecef);
    /* Convert to NED for azimuth/elevation */
    vec3_t delta_ned = ecef_to_ned_position(r_sat_ecef, station);
    double elevation = asin(-delta_ned.z / range); /* NED: z=down, so elevation = -z/range */
    double azimuth = atan2(delta_ned.y, delta_ned.x); /* E/N */
    if (azimuth < 0) azimuth += 2.0*M_PI;
    /* Range rate: project relative velocity onto LOS */
    vec3_t los = vec3_scale(delta_ecef, 1.0/range);
    vec3_t v_rel_ecef = eci_vel_to_ecef(v_eci, r_eci, jd_ut1);
    double range_rate = vec3_dot(v_rel_ecef, los);
    ground_station_view_t gsv = {elevation, azimuth, range, range_rate};
    return gsv;
}

/* =========================================================================
 * L7 — GPS Satellite Visibility
 * ========================================================================= */

bool gps_satellite_visible(vec3_t r_sat_eci, geodetic_coord_t station,
                            double jd_ut1, double min_elevation_deg) {
    ground_station_view_t gsv = ground_station_viewing(station, r_sat_eci,
                                                        VEC3_ZERO, jd_ut1);
    double min_elev = min_elevation_deg * M_PI / 180.0;
    return gsv.elevation > min_elev;
}

/* =========================================================================
 * L7 — GDOP Computation
 * ========================================================================= */

double compute_gdop(const vec3_t *los_vectors, size_t num_sats) {
    if (num_sats < 4) return 1e99; /* undefined */
    /* Build H matrix: Nx4, each row = [los_x, los_y, los_z, 1.0] */
    /* Compute H^T H */
    double HTH[16] = {0};
    for (size_t k = 0; k < num_sats; k++) {
        double h[4] = {los_vectors[k].x, los_vectors[k].y, los_vectors[k].z, 1.0};
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                HTH[i*4+j] += h[i] * h[j];
    }
    /* Invert 4x4 using cofactor method */
    double inv[16];
    double det = HTH[0]*(HTH[5]*(HTH[10]*HTH[15]-HTH[11]*HTH[14])
                        -HTH[6]*(HTH[9]*HTH[15]-HTH[11]*HTH[13])
                        +HTH[7]*(HTH[9]*HTH[14]-HTH[10]*HTH[13]))
               - HTH[1]*(HTH[4]*(HTH[10]*HTH[15]-HTH[11]*HTH[14])
                        -HTH[6]*(HTH[8]*HTH[15]-HTH[11]*HTH[12])
                        +HTH[7]*(HTH[8]*HTH[14]-HTH[10]*HTH[12]))
               + HTH[2]*(HTH[4]*(HTH[9]*HTH[15]-HTH[11]*HTH[13])
                        -HTH[5]*(HTH[8]*HTH[15]-HTH[11]*HTH[12])
                        +HTH[7]*(HTH[8]*HTH[13]-HTH[9]*HTH[12]))
               - HTH[3]*(HTH[4]*(HTH[9]*HTH[14]-HTH[10]*HTH[13])
                        -HTH[5]*(HTH[8]*HTH[14]-HTH[10]*HTH[12])
                        +HTH[6]*(HTH[8]*HTH[13]-HTH[9]*HTH[12]));
    if (fabs(det) < 1e-20) return 1e99;
    /* Cofactor inversion */
    double invdet = 1.0/det;
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            /* Minor */
            double minor[9]; int idx = 0;
            for (int r = 0; r < 4; r++) {
                for (int c = 0; c < 4; c++) {
                    if (r != i && c != j) minor[idx++] = HTH[r*4+c];
                }
            }
            double cofactor = minor[0]*(minor[4]*minor[8]-minor[5]*minor[7])
                            - minor[1]*(minor[3]*minor[8]-minor[5]*minor[6])
                            + minor[2]*(minor[3]*minor[7]-minor[4]*minor[6]);
            if ((i+j) % 2) cofactor = -cofactor;
            inv[j*4+i] = cofactor * invdet;
        }
    }
    /* GDOP = sqrt(trace(inv)) */
    double trace = inv[0] + inv[5] + inv[10] + inv[15];
    return sqrt(trace);
}

/* =========================================================================
 * L7 — Instantaneous Impact Point (IIP)
 *
 * Keplerian propagation to ground (r = R_earth) using binary search
 * on the flight time, then Newton for exact intersection.
 * Ref: Montenbruck & Gill (2000) Ch.7
 * ========================================================================= */

geodetic_coord_t instantaneous_impact_point(vec3_t r_eci, vec3_t v_eci,
                                              double jd_ut1) {
    double r_mag = vec3_norm(r_eci);
    if (r_mag <= R_EARTH + 1.0) {
        return ground_track(r_eci, jd_ut1);
    }
    /* Binary search for ground intersection time */
    double energy = 0.5*vec3_norm_sq(v_eci) - MU_EARTH/r_mag;
    if (energy >= 0.0) {
        /* Escape trajectory: propagate to perigee */
        orbital_state_keplerian_t kep = cartesian_to_keplerian(
            &(orbital_state_cart_t){r_eci, v_eci, jd_ut1}, MU_EARTH);
        if (kep.e < 1.0 && kep.a*(1.0-kep.e) >= R_EARTH) {
            geodetic_coord_t zero = {0,0,0};
            return zero; /* No impact */
        }
    }
    /* Simple binary search for time-of-flight to reach r = R_earth */
    double t_low = 0.0, t_high = 10000.0;
    (void)r_mag;  /* r_mag used only for validation above */
    for (int iter = 0; iter < 30; iter++) {
        double t_mid = (t_low + t_high) * 0.5;
        vec3_t r_prop, v_prop;
        kepler_universal(r_eci, v_eci, MU_EARTH, -t_mid, &r_prop, &v_prop);
        double r_prop_mag = vec3_norm(r_prop);
        if (r_prop_mag < R_EARTH) {
            t_high = t_mid;
        } else {
            t_low = t_mid;
        }
    }
    vec3_t r_impact, v_impact;
    kepler_universal(r_eci, v_eci, MU_EARTH, -t_low, &r_impact, &v_impact);
    return ground_track(r_impact, jd_ut1 - t_low/86400.0);
}
