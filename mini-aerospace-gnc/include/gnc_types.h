/**
 * @file gnc_types.h
 * @brief Core type definitions for Aerospace Guidance, Navigation & Control
 *
 * Defines fundamental 3D vector, quaternion, direction cosine matrix,
 * orbital state, rigid-body state, and time system types used across
 * all GNC subsystems.
 *
 * Knowledge Coverage (L1 — Definitions):
 *   - vec3_t: 3D Cartesian vector with dot/cross/norm operations
 *   - quaternion_t: Unit quaternion for singularity-free attitude (SU(2))
 *   - dcm_t: Direction Cosine Matrix (SO(3) rotation matrix, 3x3)
 *   - orbital_state_cart_t: Cartesian orbital state (r,v) in ECI
 *   - orbital_state_keplerian_t: 6 Keplerian orbital elements
 *   - orbital_state_equinoctial_t: Non-singular equinoctial elements
 *   - euler_angles_t: Euler angles with sequence enum
 *   - rigid_body_state_t: Full 6-DOF rigid body state + mass/inertia
 *   - gps_time_t: GPS week/seconds representation
 *   - eop_data_t: Earth orientation parameters
 *   - reference_frame_t: 10 standard aerospace reference frames
 *   - sensor_measurement_t: Generic sensor data container
 *   - actuator_spec_t / actuator_array_t: Actuator models
 *   - aero_data_t: Aerodynamic coefficients
 *   - propulsion_data_t: Rocket engine parameters
 *
 * School Alignment:
 *   MIT 16.31/16.30, Stanford AA271/272, Caltech CDS 110/212,
 *   Georgia Tech AE 6530, ETH 151-0563, Cambridge 4F2, Tsinghua GNC
 *
 * 9-layer: L1 Complete — all core definitions for aerospace GNC
 */

#ifndef GNC_TYPES_H
#define GNC_TYPES_H

#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — 3D Vector (R^3)
 *
 * A 3-dimensional Cartesian vector used for all physical vector quantities:
 * position (m), velocity (m/s), acceleration (m/s^2), angular velocity (rad/s),
 * torque (N*m), force (N), magnetic field (T), etc.
 *
 * Operations follow standard R^3 vector algebra with Euclidean norm.
 * All operations are stack-based (non-allocating), O(1).
 * ========================================================================= */

typedef struct {
    double x;   /**< First component  */
    double y;   /**< Second component */
    double z;   /**< Third component  */
} vec3_t;

extern const vec3_t VEC3_ZERO;   /**< (0, 0, 0) */
extern const vec3_t VEC3_X;      /**< (1, 0, 0) */
extern const vec3_t VEC3_Y;      /**< (0, 1, 0) */
extern const vec3_t VEC3_Z;      /**< (0, 0, 1) */

/* =========================================================================
 * L1 — Quaternion (SU(2) double cover of SO(3))
 *
 * Unit quaternion representing rigid-body attitude.
 * Convention: q = [w, x, y, z] where w = scalar part.
 * Rotation of angle theta about unit axis u:
 *   q = [cos(theta/2), u*sin(theta/2)]
 * Rotation operator: v' = q ⊗ v ⊗ q* (where v is pure quaternion [0, v])
 *
 * Quaternion multiplication (Hamilton product) q3 = q1 ⊗ q2:
 *   w3 = w1*w2 - x1*x2 - y1*y2 - z1*z2
 *   x3 = w1*x2 + x1*w2 + y1*z2 - z1*y2
 *   y3 = w1*y2 - x1*z2 + y1*w2 + z1*x2
 *   z3 = w1*z2 + x1*y2 - y1*x2 + z1*w2
 *
 * Advantages: no singularity (gimbal lock), computationally efficient
 * (4 multiplies vs 9 for DCM), elegant SLERP interpolation.
 *
 * Ref: Markley & Crassidis, "Fundamentals of Spacecraft Attitude
 *      Determination and Control" (2014), Ch.2.2
 * Ref: Kuipers, "Quaternions and Rotation Sequences" (1999)
 * ========================================================================= */

typedef struct {
    double w;    /**< Scalar (real) part             */
    double x;    /**< First vector (i) component     */
    double y;    /**< Second vector (j) component    */
    double z;    /**< Third vector (k) component     */
} quaternion_t;

extern const quaternion_t QUAT_IDENTITY;  /**< (1, 0, 0, 0) — no rotation */

/* =========================================================================
 * L1 — Direction Cosine Matrix (SO(3))
 *
 * A 3x3 proper orthogonal matrix (determinant = +1) that maps vectors
 * between reference frames.
 *
 * If R = DCM_A_to_B, then v_B = R * v_A transforms coordinates of vector v
 * from frame A to frame B. The columns of R^T are the unit vectors of
 * frame A expressed in frame B coordinates.
 *
 * Row-major storage: entry[i][j] = R.m[i][j] is the direction cosine
 * of source-axis j in destination-axis i.
 *
 * Ref: Wertz, "Spacecraft Attitude Determination and Control" (1978), Ch.12
 * ========================================================================= */

typedef struct {
    double m[3][3];   /**< Row-major 3x3 matrix */
} dcm_t;

/* =========================================================================
 * L1 — Euler Angles
 *
 * Parameterize SO(3) by three successive principal-axis rotations.
 * The sequence (first-second-third) defines which axes are used.
 *
 * 3-2-1 (Yaw-Pitch-Roll) is the standard aerospace sequence:
 *   R = R1(phi) * R2(theta) * R3(psi)
 *   phi = roll (about body x), theta = pitch (about body y),
 *   psi = yaw (about body z)
 *
 * Singularity: gimbal lock at theta = +/- 90 deg in 3-2-1 sequence.
 *
 * Ref: Wie, "Space Vehicle Dynamics and Control" (2008), Ch.5.1
 * ========================================================================= */

typedef enum {
    EULER_SEQ_321 = 0,   /**< Z-Y-X: Yaw-Pitch-Roll (aerospace standard) */
    EULER_SEQ_313 = 1,   /**< Z-X-Z: RAAN-Inclination-AOP (orbital)      */
    EULER_SEQ_323 = 2,   /**< Z-Y-Z sequence                              */
    EULER_SEQ_123 = 3,   /**< X-Y-Z: Roll-Pitch-Yaw (robotics standard)   */
    EULER_SEQ_312 = 4    /**< Z-X-Y sequence                              */
} euler_sequence_t;

typedef struct {
    double phi;          /**< First rotation angle (rad)   */
    double theta;        /**< Second rotation angle (rad)  */
    double psi;          /**< Third rotation angle (rad)   */
} euler_angles_t;

/* =========================================================================
 * L1 — Reference Frames
 *
 * Standard coordinate frames used in aerospace systems.
 * Transformations require Earth Orientation Parameters (EOP),
 * precession/nutation (IAU 2006/2000A), and polar motion.
 *
 * Ref: Vallado, "Fundamentals of Astrodynamics and Applications" (2013), Ch.3
 * ========================================================================= */

typedef enum {
    FRAME_ECI_J2000    = 0, /**< Earth-Centered Inertial, J2000.0 epoch      */
    FRAME_ECEF         = 1, /**< Earth-Centered Earth-Fixed, WGS-84           */
    FRAME_NED           = 2, /**< North-East-Down, local tangent plane        */
    FRAME_ENU           = 3, /**< East-North-Up, local tangent plane          */
    FRAME_BODY          = 4, /**< Vehicle body-fixed frame                    */
    FRAME_LVLH          = 5, /**< Local-Vertical Local-Horizontal (orbit)     */
    FRAME_VNC            = 6, /**< Velocity-Normal-Co-normal (flight path)    */
    FRAME_PERIFOCAL     = 7, /**< Perifocal (PQW) frame                       */
    FRAME_SUN_CENTERED  = 8, /**< Heliocentric inertial frame                 */
    FRAME_MOON_CENTERED = 9  /**< Lunar-centered inertial frame               */
} reference_frame_t;

/* =========================================================================
 * L1 — Orbital State Representations
 *
 * Two fundamental representations of orbital state:
 * 1. Cartesian: position and velocity vectors in an inertial frame
 * 2. Keplerian: 6 classical orbital elements (a, e, i, Omega, omega, nu)
 *
 * The mapping is bijective for elliptical orbits (0 < e < 1, a > 0)
 * with proper handling of singularities at e=0 (circular) and i=0
 * (equatorial). Equinoctial elements provide complete non-singularity.
 *
 * Ref: Bate, Mueller & White (1971) Ch.1; Vallado (2013) Ch.2
 * ========================================================================= */

typedef struct {
    vec3_t  r;          /**< Position vector (m, ECI)      */
    vec3_t  v;          /**< Velocity vector (m/s, ECI)    */
    double  epoch;      /**< Epoch as Julian date          */
} orbital_state_cart_t;

typedef struct {
    double  a;               /**< Semi-major axis (m)            */
    double  e;               /**< Eccentricity (dimensionless)   */
    double  i;               /**< Inclination (rad, [0, pi])     */
    double  raan;            /**< RAAN = Omega (rad, [0, 2pi])   */
    double  aop;             /**< Argument of periapsis = omega (rad) */
    double  true_anomaly;    /**< True anomaly = nu (rad)         */
    double  epoch;           /**< Epoch (Julian date)             */
} orbital_state_keplerian_t;

/** Equinoctial elements — non-singular for e=0, i=0, i=pi.
 *  h = e*sin(omega+Omega), k = e*cos(omega+Omega)
 *  p = tan(i/2)*sin(Omega), q = tan(i/2)*cos(Omega)
 *  lambda = M + omega + Omega (mean longitude)
 *  Ref: Broucke & Cefola, Celestial Mechanics 5:303-310 (1972) */
typedef struct {
    double  a;                /**< Semi-major axis (m)           */
    double  h;                /**< h = e * sin(varpi)            */
    double  k;                /**< k = e * cos(varpi)            */
    double  p;                /**< p = tan(i/2) * sin(Omega)    */
    double  q;                /**< q = tan(i/2) * cos(Omega)    */
    double  lambda;           /**< Mean longitude = M+omega+Omega  */
    double  epoch;            /**< Epoch (Julian date)           */
} orbital_state_equinoctial_t;

/* =========================================================================
 * L1 — Rigid Body Dynamics State (6-DOF)
 *
 * Full 6-degree-of-freedom state for a rigid body in space.
 * Translation: CM position and velocity in reference frame.
 * Rotation: attitude quaternion (body rel. reference) and angular
 * velocity of body frame relative to reference frame in body axes.
 *
 * Euler's rotational equations: I * dω/dt + ω × (I ω) = τ_ext
 * Translational: m * d²r/dt² = F_ext
 *
 * Ref: Goldstein, Poole & Safko, "Classical Mechanics" (2002) Ch.5
 *      Wie, "Space Vehicle Dynamics and Control" (2008) Ch.6
 * ========================================================================= */

typedef struct {
    double Ixx, Iyy, Izz;   /**< Moments of inertia (kg*m^2) */
    double Ixy, Ixz, Iyz;   /**< Products of inertia (kg*m^2) */
} inertia_tensor_t;

typedef struct {
    quaternion_t      attitude;   /**< Body-to-reference quaternion       */
    vec3_t            omega;      /**< Angular velocity (rad/s, body frame) */
    vec3_t            position;   /**< CM position (m, reference frame)   */
    vec3_t            velocity;   /**< CM velocity (m/s, reference frame) */
    double            mass;       /**< Total mass (kg)                    */
    inertia_tensor_t  inertia;    /**< Inertia tensor about CM            */
} rigid_body_state_t;

/* =========================================================================
 * L1 — Aerodynamic Model
 *
 * Linear aerodynamic model for atmospheric flight phases.
 * Forces:  D = qbar * S_ref * CD,  L = qbar * S_ref * CL
 * Moments: M = qbar * S_ref * L_ref * CM
 * Dynamic pressure: qbar = 0.5 * rho * V^2
 *
 * Ref: Miele, "Flight Mechanics, Vol.1: Theory of Flight Paths" (1962)
 * ========================================================================= */

typedef struct {
    double reference_area;      /**< S_ref (m^2)                 */
    double reference_length;    /**< L_ref (m)                   */
    double cd0;                 /**< Zero-lift drag coefficient  */
    double cl_alpha;            /**< Lift curve slope (per rad)  */
    double cm_alpha;            /**< Pitch moment slope (per rad) */
    double clq;                 /**< Pitch rate lift derivative  */
    double cmq;                 /**< Pitch damping derivative    */
    double cldelta;             /**< Elevator lift derivative    */
    double cmdelt_a;            /**< Elevator moment derivative  */
} aero_data_t;

/* =========================================================================
 * L1 — Propulsion Model (Rocket Engine)
 *
 * Tsiolkovsky rocket equation: DeltaV = Isp * g0 * ln(m0 / mf)
 * Thrust: T = mdot * Isp * g0 (constant Isp model)
 * Mass: m(t) = m0 - mdot * t (constant mass flow)
 *
 * Ref: Sutton & Biblarz, "Rocket Propulsion Elements" 9th ed. (2016)
 * ========================================================================= */

typedef struct {
    double  thrust_max;            /**< Maximum thrust (N)               */
    double  specific_impulse;      /**< Vacuum I_sp (seconds)            */
    double  dry_mass;              /**< Structural mass (kg)             */
    double  propellant_mass;       /**< Initial propellant mass (kg)     */
    double  mass_flow_rate;        /**< Nominal mass flow (kg/s)         */
    double  gimbal_max_angle;      /**< Max TVC gimbal angle (rad)       */
    vec3_t  thrust_axis_body;      /**< Nominal thrust direction (body)  */
    vec3_t  engine_position;       /**< Gimbal mount point (body frame)  */
} propulsion_data_t;

/* =========================================================================
 * L1 — Time and Coordinate Systems
 *
 * GPS Time: continuous since 1980-01-06 00:00:00 UTC (no leap seconds).
 * Julian Date: continuous day count from noon 4713 BC Jan 1.
 * GMST: Greenwich Mean Sidereal Time, angle from vernal equinox to
 *       Greenwich meridian, essential for ECI-ECEF transforms.
 *
 * Ref: IS-GPS-200 (2021); Vallado (2013) Ch.3.4; IAU 2006 Resolutions
 * ========================================================================= */

typedef struct {
    int16_t  gps_week;         /**< GPS week number (0-1023, mod 1024) */
    double   gps_seconds;      /**< Seconds of GPS week (0..604799)    */
} gps_time_t;

typedef struct {
    double ut1_utc;            /**< UT1 - UTC offset (seconds)          */
    double x_pole;             /**< X polar motion coordinate (arcsec)  */
    double y_pole;             /**< Y polar motion coordinate (arcsec)  */
    double tai_utc;            /**< TAI - UTC offset (seconds)          */
} eop_data_t;

/* =========================================================================
 * L1 — Sensor Measurement
 *
 * Generic measurement structure for all sensor types:
 *   GPS: pseudorange (m), carrier phase, Doppler
 *   Gyro: 3-axis angular rate (rad/s)
 *   Accel: 3-axis specific force (m/s^2)
 *   Star tracker: attitude quaternion estimate
 *   Sun sensor: unit vector to sun in body frame
 *   Magnetometer: magnetic field vector (nT) in body frame
 *
 * Ref: Groves, "Principles of GNSS, Inertial, and Multisensor
 *      Integrated Navigation Systems" (2013), Ch.4-8
 * ========================================================================= */

typedef enum {
    SENSOR_GPS_PSEUDORANGE      = 0,
    SENSOR_GPS_DELTARANGE       = 1,
    SENSOR_GYRO_ANGULAR_RATE    = 2,
    SENSOR_ACCEL_SPECIFIC_FORCE = 3,
    SENSOR_STAR_TRACKER_QUAT    = 4,
    SENSOR_SUN_SENSOR_VEC       = 5,
    SENSOR_MAGNETOMETER_VEC     = 6,
    SENSOR_HORIZON_SENSOR       = 7,
    SENSOR_LIDAR_RANGE          = 8,
    SENSOR_RADAR_RANGE_RATE     = 9
} sensor_type_t;

typedef struct {
    sensor_type_t type;        /**< Sensor type identifier              */
    double        timestamp;   /**< Measurement epoch (Julian date)     */
    double        values[8];   /**< Raw measurement data                */
    size_t        num_values;  /**< Number of valid entries in values[] */
    double        noise_std;   /**< Measurement white-noise std dev     */
} sensor_measurement_t;

/* =========================================================================
 * L1 — Actuator Models
 *
 * Actuator types for spacecraft/launch vehicle control:
 *   Reaction Wheel: momentum exchange, precision torque
 *   CMG: Control Moment Gyro, high-torque momentum exchange
 *   Magnetic Torquer: interacts with Earth B-field
 *   Thruster: RCS jets, on-off control
 *   Thrust Vector Control: engine gimbal, continuous
 *   Aerodynamic Fin: control surface (atmosphere only)
 *
 * Ref: Sidi, "Spacecraft Dynamics and Control" (1997) Ch.7
 * ========================================================================= */

typedef enum {
    ACTUATOR_REACTION_WHEEL     = 0,
    ACTUATOR_CONTROL_MOMENT_GYRO = 1,
    ACTUATOR_MAGNETIC_TORQUER   = 2,
    ACTUATOR_THRUSTER           = 3,
    ACTUATOR_THRUST_VECTOR      = 4,
    ACTUATOR_AERODYNAMIC_FIN    = 5,
    ACTUATOR_RCS_JET            = 6
} actuator_type_t;

typedef struct {
    actuator_type_t type;         /**< Actuator category               */
    vec3_t          axis;         /**< Action axis in body frame       */
    double          max_output;   /**< Max torque (Nm) or force (N)   */
    double          max_rate;     /**< Max rate of change              */
    vec3_t          position;     /**< Mount location (body frame, m)  */
    double          time_constant; /**< First-order lag time constant (s) */
} actuator_spec_t;

typedef struct {
    actuator_spec_t *actuators;   /**< Array of actuator specifications */
    size_t           count;       /**< Number of actuators              */
} actuator_array_t;

/* =========================================================================
 * L1 — Physical Constants (WGS-84 / IAU)
 * ========================================================================= */

extern const double MU_EARTH;       /**< GM = 3.986004418e14 m^3/s^2    */
extern const double R_EARTH;        /**< a_eq = 6378137.0 m              */
extern const double OMEGA_EARTH;    /**< ω = 7.2921150e-5 rad/s          */
extern const double J2_EARTH;       /**< J2 = 1.082626683e-3            */
extern const double G0;             /**< g0 = 9.80665 m/s^2             */
extern const double C_LIGHT;        /**< c = 2.99792458e8 m/s           */
extern const double AU;             /**< 1 AU = 1.495978707e11 m        */

/* =========================================================================
 * L1 — Vector Operations (R^3 Linear Algebra)
 *
 * All operations are stack-based (non-allocating), O(1) complexity.
 * vec3_dot:  a·b = ax*bx + ay*by + az*bz
 * vec3_cross: a×b = [ay*bz-az*by, az*bx-ax*bz, ax*by-ay*bx]
 * vec3_norm:  |a| = sqrt(ax^2 + ay^2 + az^2)
 * vec3_rot{x,y,z}: elementary rotation about principal axis
 * ========================================================================= */

vec3_t  vec3_add(vec3_t a, vec3_t b);
vec3_t  vec3_sub(vec3_t a, vec3_t b);
vec3_t  vec3_scale(vec3_t a, double s);
double  vec3_dot(vec3_t a, vec3_t b);
vec3_t  vec3_cross(vec3_t a, vec3_t b);
double  vec3_norm(vec3_t a);
double  vec3_norm_sq(vec3_t a);
vec3_t  vec3_normalize(vec3_t a);
bool    vec3_is_finite(vec3_t a);
vec3_t  vec3_lerp(vec3_t a, vec3_t b, double t);
vec3_t  vec3_rotx(vec3_t v, double angle);
vec3_t  vec3_roty(vec3_t v, double angle);
vec3_t  vec3_rotz(vec3_t v, double angle);

/* =========================================================================
 * L1 — Quaternion Algebra (SU(2) ~ S^3 unit sphere)
 *
 * quat_multiply: Hamilton product (non-commutative).
 * quat_slerp: spherical linear interpolation on S^3 great circle,
 *             shortest path between two orientations.
 * quat_angular_error = 2*acos(|dot(q_meas, q_ref)|) — geodesic metric.
 * ========================================================================= */

quaternion_t   quat_from_axis_angle(vec3_t axis, double angle);
quaternion_t   quat_multiply(quaternion_t q1, quaternion_t q2);
quaternion_t   quat_conjugate(quaternion_t q);
quaternion_t   quat_inverse(quaternion_t q);
vec3_t         quat_rotate_vector(quaternion_t q, vec3_t v);
double         quat_norm(quaternion_t q);
quaternion_t   quat_normalize(quaternion_t q);
quaternion_t   quat_slerp(quaternion_t q0, quaternion_t q1, double t);
double         quat_angular_error(quaternion_t q_meas, quaternion_t q_ref);
quaternion_t   quat_from_euler(euler_sequence_t seq, double phi, double theta, double psi);
euler_angles_t quat_to_euler(quaternion_t q, euler_sequence_t seq);
quaternion_t   quat_from_two_vectors(vec3_t a, vec3_t b);

/* =========================================================================
 * L1 — DCM Algebra (SO(3), 3x3 orthogonal matrices)
 *
 * dcm_from_quaternion: q → R using the Rodrigues formula.
 * dcm_orthogonalize: re-orthogonalize a drifted DCM (Gram-Schmidt).
 * ========================================================================= */

dcm_t        dcm_identity(void);
dcm_t        dcm_from_quaternion(quaternion_t q);
dcm_t        dcm_from_euler(euler_sequence_t seq, double phi, double theta, double psi);
dcm_t        dcm_from_axis_angle(vec3_t axis, double angle);
dcm_t        dcm_transpose(dcm_t R);
dcm_t        dcm_multiply(dcm_t R1, dcm_t R2);
vec3_t       dcm_rotate_vector(dcm_t R, vec3_t v);
quaternion_t dcm_to_quaternion(dcm_t R);
double       dcm_determinant(dcm_t R);
bool         dcm_is_orthogonal(dcm_t R, double tol);
dcm_t        dcm_orthogonalize(dcm_t R);

/* =========================================================================
 * L1 — Rigid Body State Lifecycle
 * ========================================================================= */

rigid_body_state_t rigid_body_state_zero(void);
void rigid_body_state_init(rigid_body_state_t *s, double mass,
                            const inertia_tensor_t *I);

/* =========================================================================
 * L5 — Time System Conversion Utilities
 *
 * julian_date_from_ymdhms: calendar → JD (Fliegel & Van Flandern, 1968).
 *   JD = 367*year - 7*(year+(month+9)/12)/4 - 3*((year+(month-9)/7)/100+1)/4
 *        + 275*month/9 + day + 1721028.5 + (hour+min/60+sec/3600)/24
 * gmst_from_jd: GMST in radians at UT1 JD.
 * GPS↔JD: GPS epoch 1980-01-06 = JD 2444244.5, 1024-week cycle.
 * ========================================================================= */

double     julian_date_from_gps(const gps_time_t *gps);
gps_time_t gps_from_julian_date(double jd);
double     julian_date_from_ymdhms(int year, int month, int day,
                                    int hour, int minute, double second);
double     gmst_from_jd(double jd_ut1);

#ifdef __cplusplus
}
#endif

#endif /* GNC_TYPES_H */
