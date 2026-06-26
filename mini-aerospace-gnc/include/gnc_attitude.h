/**
 * @file gnc_attitude.h
 * @brief Spacecraft Attitude Representation, Kinematics, and Dynamics
 *
 * Implements all major attitude parameterizations (quaternion, DCM,
 * Euler angles, Rodrigues/Gibbs vector, Modified Rodrigues Parameters),
 * attitude kinematics, rigid-body attitude dynamics, and disturbance
 * torque models for spacecraft GNC.
 *
 * Knowledge Coverage:
 *   L1 - quaternion_t, dcm_t, euler_angles_t, rodrigues_t, mrp_t,
 *        attitude_error_t, sc_geometry_t type definitions
 *   L2 - Attitude as SO(3) element; representations as charts on SO(3)
 *        manifold; kinematic equations as differential of chart map
 *   L3 - SO(3) Lie group structure: exponential map (Rodrigues formula),
 *        logarithm map, Lie algebra so(3) ~= R^3 (cross-product matrix)
 *   L4 - Euler's rotation theorem, Euler's equations
 *        (I*dw/dt + w x (I*w) = tau), conservation of angular momentum
 *   L5 - Quaternion/DCM/MRP/Euler kinematics integration; disturbance
 *        torque computation (gravity-gradient, magnetic, SRP, aero);
 *        eigenaxis slew maneuver planning; MRP shadow switching
 *   L6 - Reaction wheel momentum management, CMG steering logic
 *   L7 - Sun-acquisition mode, Earth-pointing mode, inertial hold
 *   L8 - MRP global non-singular representation via shadow set switching
 *
 * Ref: Markley & Crassidis (2014); Wie (2008); Hughes (1986);
 *      Schaub & Junkins (2003)
 * School: Stanford AA271/272, MIT 16.31, Caltech CDS 110, ETH 151-0591
 */

#ifndef GNC_ATTITUDE_H
#define GNC_ATTITUDE_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — Rodrigues (Gibbs) Parameters and MRP
 *
 * Rodrigues (Gibbs) vector: g = tan(theta/2) * u
 *   Singular at theta = pi (180 deg).
 *
 * Modified Rodrigues Parameters (MRP):
 *   sigma = tan(theta/4) * u
 *   Singular at theta = 2*pi (360 deg). Shadow set:
 *   sigma^S = -sigma / (sigma^T sigma) for |sigma| > 1.
 *   This yields global non-singular attitude representation via switching.
 *
 * Ref: Schaub & Junkins (2003) Ch.3; Shuster (1993)
 * ========================================================================= */

typedef struct {
    double g1, g2, g3;  /* Rodrigues (Gibbs) vector components */
} rodrigues_t;

typedef struct {
    double s1, s2, s3;  /* MRP components */
} mrp_t;

/* =========================================================================
 * L1 — Attitude Error Metrics
 *
 * quat_error = q_meas * conj(q_ref) = relative quaternion
 * principal_angle = 2*acos(|dot(q_meas, q_ref)|) = geodesic distance on S^3
 * pointing_error = acos(body_z_dir * target_dir)
 * ========================================================================= */

typedef struct {
    double principal_angle_rad;
    vec3_t error_axis;
    quaternion_t relative_quat;
} attitude_error_t;

/* =========================================================================
 * L1 — Kinematics Representation Selector
 * ========================================================================= */

typedef enum {
    ATT_KIN_QUATERNION = 0,
    ATT_KIN_DCM        = 1,
    ATT_KIN_MRP        = 2,
    ATT_KIN_EULER_321  = 3
} att_kinematics_type_t;

/* =========================================================================
 * L1 — Disturbance Torque Selector
 * ========================================================================= */

typedef enum {
    DISTURB_NONE              = 0,
    DISTURB_GRAVITY_GRADIENT  = 1,
    DISTURB_MAGNETIC_DIPOLE   = 2,
    DISTURB_SOLAR_RADIATION   = 3,
    DISTURB_AERODYNAMIC       = 4
} disturbance_type_t;

/* Spacecraft geometry for disturbance torque computation */
typedef struct {
    vec3_t cm_offset;
    vec3_t cp_offset;
    vec3_t residual_dipole;
    double front_area;
    double solar_area;
    double reflectivity_coeff;
} sc_geometry_t;

/* =========================================================================
 * L3 — so(3) Lie Algebra: Cross-Product (Hat) Map
 *
 * The Lie algebra so(3) is isomorphic to R^3 via:
 *   [w]^ = [  0  -wz   wy ]
 *          [  wz   0  -wx ]
 *          [ -wy   wx   0  ]
 *
 * [w]^ * v = w x v for all v in R^3.
 *
 * Exponential map exp: so(3) -> SO(3) (Rodrigues formula):
 *   exp([w]^) = I + sin(|w|)/|w| * [w]^ + (1-cos(|w|))/|w|^2 * [w]^2
 *
 * Logarithm map log: SO(3) -> so(3):
 *   theta = acos((trace(R)-1)/2), w = theta/(2*sin(theta)) * (R - R^T)
 * ========================================================================= */

void so3_hat(const vec3_t *w, double out[9]);
dcm_t so3_exp(const vec3_t *w);
vec3_t so3_log(const dcm_t *R);

/* =========================================================================
 * L5 — Attitude Kinematics (Differential Equations)
 *
 * Quaternion:  dq/dt = 0.5 * q * [0; omega]
 * DCM:  dR/dt = -[omega]^ * R
 * MRP:  dsigma/dt = 0.25 * B(sigma) * omega
 *   B(sigma) = (1-sigma^T sigma)*I + 2*[sigma]^ + 2*sigma*sigma^T
 * Euler 3-2-1 (singular at theta=+/-pi/2):
 *   dphi/dt = wx + sin(phi)*tan(theta)*wy + cos(phi)*tan(theta)*wz
 *   dtheta/dt = cos(phi)*wy - sin(phi)*wz
 *   dpsi/dt = sin(phi)/cos(theta)*wy + cos(phi)/cos(theta)*wz
 * ========================================================================= */

quaternion_t att_kin_quat_derivative(quaternion_t q, vec3_t omega);
void att_kin_dcm_derivative(const dcm_t *R, vec3_t omega, dcm_t *dRdt);
mrp_t att_kin_mrp_derivative(mrp_t sigma, vec3_t omega);
euler_angles_t att_kin_euler321_derivative(euler_angles_t euler, vec3_t omega);

/** Quaternion integration (1st-order Euler), normalize after step. */
quaternion_t att_kin_quat_integrate(quaternion_t q, vec3_t omega, double dt);

/** Exact integration for constant omega using exponential map:
 *  q_{k+1} = q_k * [cos(|w|dt/2), sin(|w|dt/2)*w/|w|] */
quaternion_t att_kin_quat_integrate_exact(quaternion_t q, vec3_t omega, double dt);

/* =========================================================================
 * L5 — Attitude Dynamics (Euler's Rotational Equations)
 *
 * I * domega/dt + omega x (I * omega) = tau_control + tau_disturb
 *
 * Angular acceleration: domega/dt = I^{-1} * (tau - omega x (I*omega))
 * Kinetic energy: T_rot = 0.5 * omega^T * I * omega
 * Angular momentum: h = I * omega
 *
 * Ref: Goldstein, Poole & Safko (2002) Ch.5; Wie (2008) Ch.6
 * ========================================================================= */

vec3_t att_dyn_angular_accel(const inertia_tensor_t *I, vec3_t omega,
                              vec3_t tau_net);
double att_dyn_kinetic_energy(const inertia_tensor_t *I, vec3_t omega);
vec3_t att_dyn_angular_momentum(const inertia_tensor_t *I, vec3_t omega);
void att_dyn_step(rigid_body_state_t *state, vec3_t tau_net, double dt);

/* =========================================================================
 * L5 — Attitude Conversion Functions
 * ========================================================================= */

quaternion_t rodrigues_to_quat(rodrigues_t g);
rodrigues_t  quat_to_rodrigues(quaternion_t q);
mrp_t        quat_to_mrp(quaternion_t q);
quaternion_t mrp_to_quat(mrp_t sigma);
mrp_t        mrp_shadow(mrp_t sigma);
dcm_t        mrp_to_dcm(mrp_t sigma);
mrp_t        dcm_to_mrp(dcm_t R);

/* =========================================================================
 * L5 — Attitude Error Computation
 * ========================================================================= */

attitude_error_t attitude_error_compute(quaternion_t q_meas, quaternion_t q_ref);

/* =========================================================================
 * L5 — Disturbance Torque Models
 *
 * Gravity-gradient (largest LEO disturbance, ~10^-5 Nm):
 *   tau_gg = 3*mu/r^3 * (u_e x (I * u_e))
 *   where u_e = nadir unit vector in body frame.
 *
 * Magnetic dipole (~10^-6 Nm):
 *   tau_mag = m_residual x B_body
 *
 * Solar radiation pressure (~10^-9 Nm at 1 AU):
 *   tau_srp = -P_sun * A_sun * (1+rho) * (s x cp_offset)
 *   where P_sun = 4.56e-6 N/m^2.
 *
 * Aerodynamic (LEO, ~10^-4 Nm at 400 km):
 *   tau_aero = 0.5*rho*V^2 * C_D * A_front * (v_hat x cp_offset)
 *
 * Ref: Wertz (1978) Ch.17; Hughes (1986) Ch.7
 * ========================================================================= */

vec3_t disturb_gravity_gradient(vec3_t r_eci, double mu,
                                 const dcm_t *dcm_body_eci,
                                 const inertia_tensor_t *I);
vec3_t disturb_magnetic_dipole(vec3_t b_body, vec3_t residual_dipole);
vec3_t disturb_solar_radiation(vec3_t sun_body, double area,
                                double reflectivity, vec3_t cp_offset);
vec3_t disturb_aerodynamic(vec3_t v_body, double rho, double cd,
                            double front_area, vec3_t cp_offset);

/* =========================================================================
 * L5 — Slew Maneuver: Eigenaxis Rotation
 *
 * Shortest angular path between two attitudes (Wie, Barba & Quan, 1989).
 * eigenaxis = normalized(q_current_vec x q_target_vec)
 * slew_angle = 2*acos(|dot(q_current, q_target)|)
 * ========================================================================= */

quaternion_t slew_eigenaxis(quaternion_t q_current, quaternion_t q_target);
double       slew_angle(quaternion_t q_current, quaternion_t q_target);
vec3_t       slew_axis(quaternion_t q_current, quaternion_t q_target);

/* =========================================================================
 * L7 — Sun-Acquisition Mode
 *
 * When attitude is lost, spin about body axis and detect sun sensor
 * crossings to re-establish attitude reference.
 * ========================================================================= */

double sun_acq_spin_rate(double sun_sensor_fov_half_deg, double search_time_s);

/* =========================================================================
 * L7 — Earth-Pointing Mode
 *
 * Align body z-axis with nadir (negative radial) for communications.
 * ========================================================================= */

quaternion_t earth_pointing_attitude(vec3_t r_eci, vec3_t v_eci,
                                      quaternion_t q_current);

#ifdef __cplusplus
}
#endif

#endif /* GNC_ATTITUDE_H */
