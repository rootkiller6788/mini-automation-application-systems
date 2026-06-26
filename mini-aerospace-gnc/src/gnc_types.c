/**
 * @file gnc_types.c
 * @brief Core type implementations: vec3, quaternion, DCM, time, constants
 *
 * Implements all fundamental 3D vector operations, quaternion algebra,
 * DCM (direction cosine matrix) operations, rigid body state initialization,
 * and time system conversions.
 *
 * L1 — All core definitions implemented
 * L5 — Time conversions (JD↔GPS, JD↔calendar, GMST)
 */

#include "gnc_types.h"
#include <math.h>
#include <string.h>
#include <float.h>

/* =========================================================================
 * L1 — Physical Constants (WGS-84 / IAU)
 * ========================================================================= */

const double MU_EARTH    = 3.986004418e14;   /* m^3/s^2 */
const double R_EARTH     = 6378137.0;         /* m */
const double OMEGA_EARTH = 7.2921150e-5;      /* rad/s */
const double J2_EARTH    = 1.082626683e-3;
const double G0          = 9.80665;            /* m/s^2 */
const double C_LIGHT     = 2.99792458e8;       /* m/s */
const double AU          = 1.495978707e11;     /* m */

/* =========================================================================
 * L1 — Constant Vectors
 * ========================================================================= */

const vec3_t VEC3_ZERO = {0.0, 0.0, 0.0};
const vec3_t VEC3_X    = {1.0, 0.0, 0.0};
const vec3_t VEC3_Y    = {0.0, 1.0, 0.0};
const vec3_t VEC3_Z    = {0.0, 0.0, 1.0};

/* =========================================================================
 * L1 — Constant Quaternions
 * ========================================================================= */

const quaternion_t QUAT_IDENTITY = {1.0, 0.0, 0.0, 0.0};

/* =========================================================================
 * L1 — 3D Vector Operations
 *
 * All operations are stack-based (non-allocating), O(1) complexity.
 * Safe against NaN/Inf via vec3_is_finite check where appropriate.
 * ========================================================================= */

vec3_t vec3_add(vec3_t a, vec3_t b) {
    vec3_t r = {a.x + b.x, a.y + b.y, a.z + b.z};
    return r;
}

vec3_t vec3_sub(vec3_t a, vec3_t b) {
    vec3_t r = {a.x - b.x, a.y - b.y, a.z - b.z};
    return r;
}

vec3_t vec3_scale(vec3_t a, double s) {
    vec3_t r = {a.x * s, a.y * s, a.z * s};
    return r;
}

double vec3_dot(vec3_t a, vec3_t b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

vec3_t vec3_cross(vec3_t a, vec3_t b) {
    vec3_t r;
    r.x = a.y * b.z - a.z * b.y;
    r.y = a.z * b.x - a.x * b.z;
    r.z = a.x * b.y - a.y * b.x;
    return r;
}

double vec3_norm(vec3_t a) {
    return sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
}

double vec3_norm_sq(vec3_t a) {
    return a.x * a.x + a.y * a.y + a.z * a.z;
}

vec3_t vec3_normalize(vec3_t a) {
    double n = vec3_norm(a);
    if (n < 1e-30) return VEC3_ZERO;  /* avoid division by zero */
    double inv_n = 1.0 / n;
    vec3_t r = {a.x * inv_n, a.y * inv_n, a.z * inv_n};
    return r;
}

bool vec3_is_finite(vec3_t a) {
    return isfinite(a.x) && isfinite(a.y) && isfinite(a.z);
}

vec3_t vec3_lerp(vec3_t a, vec3_t b, double t) {
    vec3_t r;
    r.x = a.x + t * (b.x - a.x);
    r.y = a.y + t * (b.y - a.y);
    r.z = a.z + t * (b.z - a.z);
    return r;
}

vec3_t vec3_rotx(vec3_t v, double angle) {
    double c = cos(angle), s = sin(angle);
    vec3_t r;
    r.x = v.x;
    r.y = c * v.y - s * v.z;
    r.z = s * v.y + c * v.z;
    return r;
}

vec3_t vec3_roty(vec3_t v, double angle) {
    double c = cos(angle), s = sin(angle);
    vec3_t r;
    r.x =  c * v.x + s * v.z;
    r.y = v.y;
    r.z = -s * v.x + c * v.z;
    return r;
}

vec3_t vec3_rotz(vec3_t v, double angle) {
    double c = cos(angle), s = sin(angle);
    vec3_t r;
    r.x = c * v.x - s * v.y;
    r.y = s * v.x + c * v.y;
    r.z = v.z;
    return r;
}

/* =========================================================================
 * L1 — Quaternion Operations (Hamilton convention)
 *
 * quat_multiply: q3 = q1 * q2 (q1 applied after q2).
 *   w3 = w1*w2 - x1*x2 - y1*y2 - z1*z2
 *   x3 = w1*x2 + x1*w2 + y1*z2 - z1*y2
 *   y3 = w1*y2 - x1*z2 + y1*w2 + z1*x2
 *   z3 = w1*z2 + x1*y2 - y1*x2 + z1*w2
 *
 * quat_rotate_vector: v' = q * v * q*  (active rotation)
 *   Equivalent to: v' = v + 2*qv x (qv x v + qw*v)
 *   where qv = [x,y,z], qw = w.
 *
 * quat_slerp: spherical linear interpolation on S^3.
 *   q(t) = (sin((1-t)*omega)*q0 + sin(t*omega)*q1) / sin(omega)
 *   where cos(omega) = dot(q0, q1).
 *   Takes shortest path (flips q1 if dot < 0).
 *
 * quat_from_two_vectors: shortest rotation aligning a to b.
 *   If a||b: identity. If a||-b: 180 deg about perpendicular axis.
 *   Otherwise: axis = a x b, angle = acos(a*b/(|a||b|)).
 * Ref: Markley & Crassidis (2014) Ch.2
 * ========================================================================= */

quaternion_t quat_from_axis_angle(vec3_t axis, double angle) {
    vec3_t u = vec3_normalize(axis);
    double half = 0.5 * angle;
    double s = sin(half);
    quaternion_t q;
    q.w = cos(half);
    q.x = u.x * s;
    q.y = u.y * s;
    q.z = u.z * s;
    return q;
}

quaternion_t quat_multiply(quaternion_t q1, quaternion_t q2) {
    quaternion_t q;
    q.w = q1.w*q2.w - q1.x*q2.x - q1.y*q2.y - q1.z*q2.z;
    q.x = q1.w*q2.x + q1.x*q2.w + q1.y*q2.z - q1.z*q2.y;
    q.y = q1.w*q2.y - q1.x*q2.z + q1.y*q2.w + q1.z*q2.x;
    q.z = q1.w*q2.z + q1.x*q2.y - q1.y*q2.x + q1.z*q2.w;
    return q;
}

quaternion_t quat_conjugate(quaternion_t q) {
    quaternion_t r = {q.w, -q.x, -q.y, -q.z};
    return r;
}

quaternion_t quat_inverse(quaternion_t q) {
    double n2 = q.w*q.w + q.x*q.x + q.y*q.y + q.z*q.z;
    if (n2 < 1e-30) return QUAT_IDENTITY;
    double inv_n2 = 1.0 / n2;
    quaternion_t r = {q.w * inv_n2, -q.x * inv_n2, -q.y * inv_n2, -q.z * inv_n2};
    return r;
}

vec3_t quat_rotate_vector(quaternion_t q, vec3_t v) {
    /* Efficient formula avoiding full quaternion multiplication:
     * v' = v + 2*qv x (qv x v + qw*v) */
    vec3_t qv = {q.x, q.y, q.z};
    vec3_t t = vec3_scale(vec3_cross(qv, v), 2.0);
    vec3_t r;
    r.x = v.x + q.w * t.x + (q.y * t.z - q.z * t.y);
    r.y = v.y + q.w * t.y + (q.z * t.x - q.x * t.z);
    r.z = v.z + q.w * t.z + (q.x * t.y - q.y * t.x);
    return r;
}

double quat_norm(quaternion_t q) {
    return sqrt(q.w*q.w + q.x*q.x + q.y*q.y + q.z*q.z);
}

quaternion_t quat_normalize(quaternion_t q) {
    double n = quat_norm(q);
    if (n < 1e-30) return QUAT_IDENTITY;
    double inv = 1.0 / n;
    quaternion_t r = {q.w*inv, q.x*inv, q.y*inv, q.z*inv};
    return r;
}

quaternion_t quat_slerp(quaternion_t q0, quaternion_t q1, double t) {
    double dot = q0.w*q1.w + q0.x*q1.x + q0.y*q1.y + q0.z*q1.z;
    /* Take shortest path */
    quaternion_t q1m = q1;
    if (dot < 0.0) { dot = -dot; q1m.w = -q1.w; q1m.x = -q1.x; q1m.y = -q1.y; q1m.z = -q1.z; }
    /* Clamp dot to [-1,1] for numerical safety */
    if (dot > 1.0) dot = 1.0;
    if (dot < -1.0) dot = -1.0;
    double omega = acos(dot);
    if (omega < 1e-10) {
        /* Use linear interpolation for very small angles */
        quaternion_t r = {q0.w + t*(q1m.w - q0.w), q0.x + t*(q1m.x - q0.x),
                          q0.y + t*(q1m.y - q0.y), q0.z + t*(q1m.z - q0.z)};
        return quat_normalize(r);
    }
    double sin_omega = sin(omega);
    double s0 = sin((1.0 - t) * omega) / sin_omega;
    double s1 = sin(t * omega) / sin_omega;
    quaternion_t r;
    r.w = s0 * q0.w + s1 * q1m.w;
    r.x = s0 * q0.x + s1 * q1m.x;
    r.y = s0 * q0.y + s1 * q1m.y;
    r.z = s0 * q0.z + s1 * q1m.z;
    return r;
}

double quat_angular_error(quaternion_t q_meas, quaternion_t q_ref) {
    double dot = q_meas.w*q_ref.w + q_meas.x*q_ref.x
               + q_meas.y*q_ref.y + q_meas.z*q_ref.z;
    if (dot > 1.0) dot = 1.0;
    if (dot < -1.0) dot = -1.0;
    return 2.0 * acos(fabs(dot));
}

quaternion_t quat_from_euler(euler_sequence_t seq,
                              double phi, double theta, double psi) {
    /* Build quaternion from elementary rotations */
    quaternion_t q_phi, q_theta, q_psi, q_out;
    /* Default: Z-Y-X (321) */
    double a1 = psi, a2 = theta, a3 = phi;  /* default mapping */
    switch (seq) {
        case EULER_SEQ_321: a1 = psi; a2 = theta; a3 = phi; break;
        case EULER_SEQ_313: a1 = phi; a2 = theta; a3 = psi; break;
        case EULER_SEQ_323: a1 = phi; a2 = theta; a3 = psi; break;
        case EULER_SEQ_123: a1 = phi; a2 = theta; a3 = psi; break;
        case EULER_SEQ_312: a1 = psi; a2 = phi; a3 = theta; break;
    }
    /* Build as 3 successive quaternions and multiply */
    q_psi   = quat_from_axis_angle(VEC3_Z, a1);
    q_theta = quat_from_axis_angle(VEC3_Y, a2);
    q_out   = quat_multiply(q_psi, q_theta);
    switch (seq) {
        case EULER_SEQ_321: case EULER_SEQ_313: case EULER_SEQ_312:
            q_phi = quat_from_axis_angle(VEC3_X, a3); break;
        case EULER_SEQ_323:
            q_phi = quat_from_axis_angle(VEC3_Z, a3); break;
        default:
            q_phi = quat_from_axis_angle(VEC3_X, a3); break;
    }
    return quat_multiply(q_out, q_phi);
}

euler_angles_t quat_to_euler(quaternion_t q, euler_sequence_t seq) {
    /* Convert quaternion to DCM first, then extract Euler angles */
    dcm_t R = dcm_from_quaternion(q);
    euler_angles_t e = {0, 0, 0};
    switch (seq) {
        case EULER_SEQ_321:
            e.theta = asin(-R.m[0][2]);
            if (fabs(cos(e.theta)) > 1e-10) {
                e.phi = atan2(R.m[1][2], R.m[2][2]);
                e.psi = atan2(R.m[0][1], R.m[0][0]);
            } else {
                e.phi = atan2(-R.m[2][1], R.m[1][1]);
                e.psi = 0.0;
            }
            break;
        case EULER_SEQ_123:
            e.theta = asin(R.m[0][2]);
            if (fabs(cos(e.theta)) > 1e-10) {
                e.phi = atan2(-R.m[1][2], R.m[2][2]);
                e.psi = atan2(-R.m[0][1], R.m[0][0]);
            }
            break;
        default:
            break;
    }
    return e;
}

quaternion_t quat_from_two_vectors(vec3_t a, vec3_t b) {
    vec3_t a_n = vec3_normalize(a);
    vec3_t b_n = vec3_normalize(b);
    double dot = vec3_dot(a_n, b_n);
    if (dot > 0.999999) return QUAT_IDENTITY;
    if (dot < -0.999999) {
        /* 180 deg rotation: find perpendicular axis */
        vec3_t perp;
        if (fabs(a_n.x) < 0.9) perp = vec3_cross(a_n, VEC3_X);
        else                     perp = vec3_cross(a_n, VEC3_Y);
        return quat_from_axis_angle(vec3_normalize(perp), M_PI);
    }
    vec3_t axis = vec3_cross(a_n, b_n);
    double angle = acos(dot);
    return quat_from_axis_angle(axis, angle);
}

/* =========================================================================
 * L1 — DCM Operations
 *
 * dcm_from_quaternion: Rodrigues parameterization
 *   R = I + 2*qw*[qv]^ + 2*[qv]^2
 *   = [1-2(qy^2+qz^2), 2(qx*qy-qw*qz), 2(qx*qz+qw*qy);
 *      2(qx*qy+qw*qz), 1-2(qx^2+qz^2), 2(qy*qz-qw*qx);
 *      2(qx*qz-qw*qy), 2(qy*qz+qw*qx), 1-2(qx^2+qy^2)]
 *
 * dcm_orthogonalize: Gram-Schmidt re-orthogonalization.
 *   x' = normalize(x), y' = normalize(y - dot(y,x')*x'), z' = x' x y'
 * ========================================================================= */

dcm_t dcm_identity(void) {
    dcm_t R;
    memset(&R, 0, sizeof(R));
    R.m[0][0] = 1.0; R.m[1][1] = 1.0; R.m[2][2] = 1.0;
    return R;
}

dcm_t dcm_from_quaternion(quaternion_t q) {
    dcm_t R;
    double w = q.w, x = q.x, y = q.y, z = q.z;
    double xx = x*x, yy = y*y, zz = z*z;
    double xy = x*y, xz = x*z, yz = y*z;
    double wx = w*x, wy = w*y, wz = w*z;
    R.m[0][0] = 1.0 - 2.0*(yy + zz);
    R.m[0][1] = 2.0*(xy - wz);
    R.m[0][2] = 2.0*(xz + wy);
    R.m[1][0] = 2.0*(xy + wz);
    R.m[1][1] = 1.0 - 2.0*(xx + zz);
    R.m[1][2] = 2.0*(yz - wx);
    R.m[2][0] = 2.0*(xz - wy);
    R.m[2][1] = 2.0*(yz + wx);
    R.m[2][2] = 1.0 - 2.0*(xx + yy);
    return R;
}

dcm_t dcm_from_euler(euler_sequence_t seq, double phi, double theta, double psi) {
    quaternion_t q = quat_from_euler(seq, phi, theta, psi);
    return dcm_from_quaternion(q);
}

dcm_t dcm_from_axis_angle(vec3_t axis, double angle) {
    quaternion_t q = quat_from_axis_angle(axis, angle);
    return dcm_from_quaternion(q);
}

dcm_t dcm_transpose(dcm_t R) {
    dcm_t T;
    T.m[0][0] = R.m[0][0]; T.m[0][1] = R.m[1][0]; T.m[0][2] = R.m[2][0];
    T.m[1][0] = R.m[0][1]; T.m[1][1] = R.m[1][1]; T.m[1][2] = R.m[2][1];
    T.m[2][0] = R.m[0][2]; T.m[2][1] = R.m[1][2]; T.m[2][2] = R.m[2][2];
    return T;
}

dcm_t dcm_multiply(dcm_t R1, dcm_t R2) {
    dcm_t R;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            R.m[i][j] = R1.m[i][0]*R2.m[0][j]
                      + R1.m[i][1]*R2.m[1][j]
                      + R1.m[i][2]*R2.m[2][j];
        }
    }
    return R;
}

vec3_t dcm_rotate_vector(dcm_t R, vec3_t v) {
    vec3_t r;
    r.x = R.m[0][0]*v.x + R.m[0][1]*v.y + R.m[0][2]*v.z;
    r.y = R.m[1][0]*v.x + R.m[1][1]*v.y + R.m[1][2]*v.z;
    r.z = R.m[2][0]*v.x + R.m[2][1]*v.y + R.m[2][2]*v.z;
    return r;
}

quaternion_t dcm_to_quaternion(dcm_t R) {
    double trace = R.m[0][0] + R.m[1][1] + R.m[2][2];
    quaternion_t q;
    if (trace > 0.0) {
        double s = sqrt(trace + 1.0) * 2.0;
        q.w = 0.25 * s;
        q.x = (R.m[2][1] - R.m[1][2]) / s;
        q.y = (R.m[0][2] - R.m[2][0]) / s;
        q.z = (R.m[1][0] - R.m[0][1]) / s;
    } else if (R.m[0][0] > R.m[1][1] && R.m[0][0] > R.m[2][2]) {
        double s = sqrt(1.0 + R.m[0][0] - R.m[1][1] - R.m[2][2]) * 2.0;
        q.w = (R.m[2][1] - R.m[1][2]) / s;
        q.x = 0.25 * s;
        q.y = (R.m[0][1] + R.m[1][0]) / s;
        q.z = (R.m[0][2] + R.m[2][0]) / s;
    } else if (R.m[1][1] > R.m[2][2]) {
        double s = sqrt(1.0 + R.m[1][1] - R.m[0][0] - R.m[2][2]) * 2.0;
        q.w = (R.m[0][2] - R.m[2][0]) / s;
        q.x = (R.m[0][1] + R.m[1][0]) / s;
        q.y = 0.25 * s;
        q.z = (R.m[1][2] + R.m[2][1]) / s;
    } else {
        double s = sqrt(1.0 + R.m[2][2] - R.m[0][0] - R.m[1][1]) * 2.0;
        q.w = (R.m[1][0] - R.m[0][1]) / s;
        q.x = (R.m[0][2] + R.m[2][0]) / s;
        q.y = (R.m[1][2] + R.m[2][1]) / s;
        q.z = 0.25 * s;
    }
    return quat_normalize(q);
}

double dcm_determinant(dcm_t R) {
    return R.m[0][0]*(R.m[1][1]*R.m[2][2] - R.m[1][2]*R.m[2][1])
         - R.m[0][1]*(R.m[1][0]*R.m[2][2] - R.m[1][2]*R.m[2][0])
         + R.m[0][2]*(R.m[1][0]*R.m[2][1] - R.m[1][1]*R.m[2][0]);
}

bool dcm_is_orthogonal(dcm_t R, double tol) {
    dcm_t RT = dcm_transpose(R);
    dcm_t I = dcm_identity();
    dcm_t prod = dcm_multiply(R, RT);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            if (fabs(prod.m[i][j] - I.m[i][j]) > tol) return false;
    return true;
}

dcm_t dcm_orthogonalize(dcm_t R) {
    /* Gram-Schmidt on columns */
    double x[3] = {R.m[0][0], R.m[1][0], R.m[2][0]};
    double y[3] = {R.m[0][1], R.m[1][1], R.m[2][1]};
    /* Normalize x */
    double nx = sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
    if (nx > 1e-30) { x[0]/=nx; x[1]/=nx; x[2]/=nx; }
    /* Remove x component from y and normalize */
    double dot_xy = x[0]*y[0] + x[1]*y[1] + x[2]*y[2];
    y[0] -= dot_xy*x[0]; y[1] -= dot_xy*x[1]; y[2] -= dot_xy*x[2];
    double ny = sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]);
    if (ny > 1e-30) { y[0]/=ny; y[1]/=ny; y[2]/=ny; }
    /* z = x x y */
    double z[3] = {x[1]*y[2] - x[2]*y[1],
                   x[2]*y[0] - x[0]*y[2],
                   x[0]*y[1] - x[1]*y[0]};
    dcm_t out;
    out.m[0][0]=x[0]; out.m[0][1]=y[0]; out.m[0][2]=z[0];
    out.m[1][0]=x[1]; out.m[1][1]=y[1]; out.m[1][2]=z[1];
    out.m[2][0]=x[2]; out.m[2][1]=y[2]; out.m[2][2]=z[2];
    return out;
}

/* =========================================================================
 * L1 — Rigid Body State Lifecycle
 * ========================================================================= */

rigid_body_state_t rigid_body_state_zero(void) {
    rigid_body_state_t s;
    memset(&s, 0, sizeof(s));
    s.attitude = QUAT_IDENTITY;
    return s;
}

void rigid_body_state_init(rigid_body_state_t *s, double mass,
                            const inertia_tensor_t *I) {
    memset(s, 0, sizeof(*s));
    s->attitude = QUAT_IDENTITY;
    s->mass = mass;
    if (I) s->inertia = *I;
}

/* =========================================================================
 * L5 — Time System Conversions
 *
 * Julian Date from calendar: Fliegel & Van Flandern (1968)
 *   JD = 367*y - 7*(y+(m+9)/12)/4 - 3*((y+(m-9)/7)/100+1)/4
 *        + 275*m/9 + d + 1721028.5 + (h+min/60+sec/3600)/24
 *
 * GPS time reference: 1980-01-06 00:00:00 = JD 2444244.5
 * GPS week rollover: 1024 weeks (~19.7 years)
 *
 * GMST: Greenwich Mean Sidereal Time
 *   GMST = 280.46061837 + 360.98564736629 * (JD_UT1 - 2451545.0) [deg]
 *   Ref: Aoki et al., A&A 105(2):359-361 (1982)
 * ========================================================================= */

double julian_date_from_ymdhms(int year, int month, int day,
                                int hour, int minute, double second) {
    /* Fliegel & Van Flandern (1968) formula */
    long a = (14 - month) / 12;
    long y = year + 4800 - a;
    long m = month + 12*a - 3;
    double jdn = day + (153L*m + 2)/5 + 365L*y + y/4
                 - y/100 + y/400 - 32045;
    double jd = jdn + (hour - 12.0)/24.0 + minute/1440.0 + second/86400.0;
    return jd;
}

double julian_date_from_gps(const gps_time_t *gps) {
    /* GPS epoch: 1980-01-06 = JD 2444244.5
     * GPS time = weeks*604800 + seconds since epoch */
    double gps_epoch = 2444244.5;
    double days = (gps->gps_week * 604800.0 + gps->gps_seconds) / 86400.0;
    return gps_epoch + days;
}

gps_time_t gps_from_julian_date(double jd) {
    double gps_epoch = 2444244.5;
    double days = jd - gps_epoch;
    double total_seconds = days * 86400.0;
    gps_time_t t;
    t.gps_week = (int16_t)(total_seconds / 604800.0);
    t.gps_seconds = total_seconds - t.gps_week * 604800.0;
    if (t.gps_seconds < 0) { t.gps_seconds += 604800.0; t.gps_week--; }
    return t;
}

double gmst_from_jd(double jd_ut1) {
    /* GMST in radians. Ref: Aoki et al. (1982), Vallado (2013) Eq.3-47 */
    double T_ut1 = (jd_ut1 - 2451545.0) / 36525.0;
    double gmst_sec = 67310.54841
                    + (876600.0*3600.0 + 8640184.812866)*T_ut1
                    + 0.093104*T_ut1*T_ut1
                    - 6.2e-6*T_ut1*T_ut1*T_ut1;
    /* Convert seconds to radians: 1 revolution = 86400 seconds = 2*pi rad */
    double gmst_rev = gmst_sec / 86400.0;
    double gmst_rad = (gmst_rev - floor(gmst_rev)) * 2.0 * M_PI;
    return gmst_rad;
}

/* =========================================================================
 * L5 — Orbital State Conversion (basic support)
 *
 * Keplerian to Cartesian:
 *   1. Compute perifocal position/velocity
 *   2. Rotate to ECI via DCM
 *
 * Cartesian to Keplerian:
 *   h = r x v, n = K x h, e_vec = (v x h)/mu - r/|r|
 *   a = -mu/(2*E), e = |e_vec|, i = acos(hz/|h|), etc.
 *
 * Ref: Vallado (2013) Algorithms 9 and 10
 * ========================================================================= */

orbital_state_cart_t keplerian_to_cartesian(const orbital_state_keplerian_t *kep,
                                              double mu) {
    double a = kep->a, e = kep->e, i = kep->i;
    double Omega = kep->raan, omega = kep->aop, nu = kep->true_anomaly;
    double p = a * (1.0 - e*e);
    if (p < 1e-30) {
        orbital_state_cart_t zero; memset(&zero, 0, sizeof(zero)); return zero;
    }
    double r_mag = p / (1.0 + e*cos(nu));
    /* Position in perifocal frame */
    double r_pqw[3] = {r_mag*cos(nu), r_mag*sin(nu), 0.0};
    /* Velocity in perifocal frame */
    double sqrt_mu_p = sqrt(mu / p);
    double v_pqw[3] = {-sqrt_mu_p*sin(nu), sqrt_mu_p*(e + cos(nu)), 0.0};
    /* DCM from perifocal to ECI */
    double cOm = cos(Omega), sOm = sin(Omega);
    double co = cos(omega), so = sin(omega);
    double ci = cos(i), si = sin(i);
    /* R = R3(-Omega)*R1(-i)*R3(-omega) */
    double R11 = cOm*co - sOm*so*ci;
    double R12 = -cOm*so - sOm*co*ci;
    double R13 = sOm*si;
    double R21 = sOm*co + cOm*so*ci;
    double R22 = -sOm*so + cOm*co*ci;
    double R23 = -cOm*si;
    double R31 = so*si;
    double R32 = co*si;
    double R33 = ci;
    orbital_state_cart_t cart;
    cart.r.x = R11*r_pqw[0] + R12*r_pqw[1] + R13*r_pqw[2];
    cart.r.y = R21*r_pqw[0] + R22*r_pqw[1] + R23*r_pqw[2];
    cart.r.z = R31*r_pqw[0] + R32*r_pqw[1] + R33*r_pqw[2];
    cart.v.x = R11*v_pqw[0] + R12*v_pqw[1] + R13*v_pqw[2];
    cart.v.y = R21*v_pqw[0] + R22*v_pqw[1] + R23*v_pqw[2];
    cart.v.z = R31*v_pqw[0] + R32*v_pqw[1] + R33*v_pqw[2];
    cart.epoch = kep->epoch;
    return cart;
}

orbital_state_keplerian_t cartesian_to_keplerian(const orbital_state_cart_t *cart,
                                                   double mu) {
    orbital_state_keplerian_t kep;
    memset(&kep, 0, sizeof(kep));
    vec3_t r = cart->r, v = cart->v;
    kep.epoch = cart->epoch;
    /* Angular momentum */
    vec3_t h = vec3_cross(r, v);
    double h_mag = vec3_norm(h);
    if (h_mag < 1e-30) return kep;
    /* Node vector */
    vec3_t n = vec3_cross(VEC3_Z, h);
    double n_mag = vec3_norm(n);
    /* Eccentricity vector */
    double r_mag = vec3_norm(r);
    double v_mag = vec3_norm(v);
    vec3_t e_vec = vec3_sub(vec3_scale(vec3_cross(v, h), 1.0/mu),
                            vec3_scale(r, 1.0/r_mag));
    kep.e = vec3_norm(e_vec);
    /* Specific mechanical energy */
    double energy = 0.5*v_mag*v_mag - mu/r_mag;
    if (fabs(kep.e - 1.0) > 1e-10 && fabs(energy) > 1e-30)
        kep.a = -mu / (2.0*energy);
    else
        kep.a = 1e30; /* parabolic/near-parabolic */
    /* Inclination */
    kep.i = acos(h.z / h_mag);
    /* RAAN */
    if (n_mag > 1e-30) {
        kep.raan = acos(n.x / n_mag);
        if (n.y < 0) kep.raan = 2.0*M_PI - kep.raan;
    }
    /* Argument of periapsis */
    if (n_mag > 1e-30 && kep.e > 1e-10) {
        kep.aop = acos(vec3_dot(n, e_vec) / (n_mag * kep.e));
        if (e_vec.z < 0) kep.aop = 2.0*M_PI - kep.aop;
    }
    /* True anomaly */
    if (kep.e > 1e-10) {
        kep.true_anomaly = acos(vec3_dot(e_vec, r) / (kep.e * r_mag));
        if (vec3_dot(r, v) < 0) kep.true_anomaly = 2.0*M_PI - kep.true_anomaly;
    } else {
        /* Circular orbit: use argument of latitude */
        if (n_mag > 1e-30) {
            kep.true_anomaly = acos(vec3_dot(n, r) / (n_mag * r_mag));
            if (r.z < 0) kep.true_anomaly = 2.0*M_PI - kep.true_anomaly;
        }
    }
    return kep;
}
