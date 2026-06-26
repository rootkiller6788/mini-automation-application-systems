/**
 * @file gnc_frames.h
 * @brief Reference Frame Transformations for Aerospace GNC
 *
 * Implements transformations between ECI, ECEF, NED/ENU, LVLH, VNC,
 * Perifocal, body, and celestial frames. Essential for all GNC
 * subsystems that operate in multiple coordinate frames.
 *
 * Knowledge Coverage:
 *   L1 - geodetic_coord_t, ground_station_view_t type definitions
 *   L2 - Frame transformation chains: ECI->ECEF->NED, LVLH from orbit
 *   L3 - SO(3) rotation composition, Earth rotation as R3(GMST)
 *   L4 - GMST formula (Aoki et al., 1982), IAU 2006 precession-nutation
 *   L5 - ECI<->ECEF via GMST, ECEF<->geodetic (Bowring 1976),
 *        LVLH/VNC/Perifocal DCM construction, sun direction (Meeus 1991),
 *        magnetic field dipole, ground track
 *   L7 - GPS satellite visibility, GDOP, IIP for range safety
 *
 * Ref: Vallado (2013) Ch.3; Wertz (1978) Ch.3; IAU SOFA
 * School: MIT 16.31, Stanford AA271, Caltech CDS 110, ETH 151-0591
 */

#ifndef GNC_FRAMES_H
#define GNC_FRAMES_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* L1 - Geodetic Coordinate (WGS-84)
 * a=6378137.0, f=1/298.257223563, e^2=2f-f^2=0.00669437999014 */

typedef struct {
    double latitude;
    double longitude;
    double altitude;
} geodetic_coord_t;

/* L5 - ECI (J2000) <-> ECEF (WGS-84)
 * Simplified: r_ecef = R3(GMST) * r_eci
 * Full IAU 2006/2000A: r_ecef = W * R3(-ERA) * N * P * r_eci
 * Velocity includes Earth rotation correction. */

vec3_t eci_to_ecef(vec3_t r_eci, double jd_ut1);
vec3_t eci_to_ecef_full(vec3_t r_eci, double jd_ut1, double jd_tt,
                         const eop_data_t *eop);
vec3_t ecef_to_eci(vec3_t r_ecef, double jd_ut1);
vec3_t eci_vel_to_ecef(vec3_t v_eci, vec3_t r_eci, double jd_ut1);
vec3_t ecef_vel_to_eci(vec3_t v_ecef, vec3_t r_ecef, double jd_ut1);

/* L5 - ECEF <-> Geodetic (WGS-84)
 * Cart->Geod: iterative Bowring (1976), converges in 2-3 iterations.
 * Geod->Cart: N=a/sqrt(1-e^2*sin^2(lat));
 *   x=(N+alt)*cos(lat)*cos(lon); y=(N+alt)*cos(lat)*sin(lon);
 *   z=(N*(1-e^2)+alt)*sin(lat) */

geodetic_coord_t ecef_to_geodetic(vec3_t r_ecef);
vec3_t geodetic_to_ecef(geodetic_coord_t geo);

/* L5 - Local Tangent Plane (NED/ENU)
 * DCM_ECEF_NED = R2(pi/2+lat) * R3(lon)
 * NED: North-East-Down, ENU: East-North-Up */

dcm_t dcm_ecef_to_ned(geodetic_coord_t origin);
dcm_t dcm_ned_to_ecef(geodetic_coord_t origin);
dcm_t dcm_ecef_to_enu(geodetic_coord_t origin);
vec3_t ecef_to_ned_position(vec3_t r_ecef, geodetic_coord_t origin);
vec3_t ned_to_ecef_position(vec3_t r_ned, geodetic_coord_t origin);

/* L5 - LVLH Frame (Hill/RTN frame)
 * x=r/|r| (radial), z=rxv/|rxv| (orbit normal), y=z*x (along-track)
 * Key for: HCW relative motion, rendezvous, formation flying.
 * Ref: Clohessy & Wiltshire, JASS 27(9):653-658 (1960) */

dcm_t dcm_eci_to_lvlh(vec3_t r_eci, vec3_t v_eci);
dcm_t dcm_lvlh_to_eci(vec3_t r_eci, vec3_t v_eci);
vec3_t lvlh_relative_position(vec3_t r_chaser_eci, vec3_t r_target_eci,
                               vec3_t v_target_eci);
vec3_t lvlh_relative_velocity(vec3_t r_chaser_eci, vec3_t v_chaser_eci,
                               vec3_t r_target_eci, vec3_t v_target_eci);

/* L5 - VNC Frame (Flight-Path Frame)
 * x=v/|v|, z=-(rxv)/|rxv|, y=z*x. For atmospheric entry guidance. */

dcm_t dcm_eci_to_vnc(vec3_t r_eci, vec3_t v_eci);

/* L5 - Perifocal Frame (PQW)
 * DCM PQW->ECI = R3(-Omega)*R1(-i)*R3(-omega) */

dcm_t dcm_perifocal_to_eci(double raan, double aop, double inclination);
dcm_t dcm_eci_to_perifocal(double raan, double aop, double inclination);

/* L5 - Body Frame from Attitude */

dcm_t        dcm_eci_to_body_from_quat(quaternion_t q_body_wrt_eci);
quaternion_t body_quat_from_dcm(dcm_t dcm_eci_body);

/* L5 - Sun Direction (Meeus 1991 simplified, ~0.01 deg accuracy) */

vec3_t sun_direction_eci(double jd);

/* L5 - Magnetic Field (Tilted Dipole, ~10% rms vs IGRF-13)
 * Moment=7.746e15 T*m^3, tilt=10.23 deg */

vec3_t magnetic_field_ecef(vec3_t r_ecef, double jd);

/* L5 - Ground Track (sub-satellite point on WGS-84) */

geodetic_coord_t ground_track(vec3_t r_eci, double jd_ut1);

/* L5 - Ground Station Viewing Geometry */

typedef struct {
    double elevation;
    double azimuth;
    double range;
    double range_rate;
} ground_station_view_t;

ground_station_view_t ground_station_viewing(geodetic_coord_t station,
                                              vec3_t r_eci, vec3_t v_eci,
                                              double jd_ut1);

/* L7 - GPS Satellite Visibility and GDOP
 * GPS orbit ~20200 km, Earth blockage ~13.9 deg half-angle.
 * GDOP = sqrt(trace((H^T H)^{-1})), H is Nx4 (LOS + clock). */

bool   gps_satellite_visible(vec3_t r_sat_eci, geodetic_coord_t station,
                              double jd_ut1, double min_elevation_deg);
double compute_gdop(const vec3_t *los_vectors, size_t num_sats);

/* L7 - Instantaneous Impact Point (Launch Vehicle Range Safety)
 * Keplerian propagation to WGS-84 ellipsoid intersection.
 * Ref: Montenbruck & Gill (2000) Ch.7 */

geodetic_coord_t instantaneous_impact_point(vec3_t r_eci, vec3_t v_eci,
                                              double jd_ut1);

#ifdef __cplusplus
}
#endif

#endif /* GNC_FRAMES_H */
