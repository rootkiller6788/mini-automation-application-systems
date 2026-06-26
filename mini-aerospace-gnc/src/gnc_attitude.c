/**
 * @file gnc_attitude.c
 * @brief Attitude kinematics, dynamics, disturbance torques, conversions
 */
#include "gnc_attitude.h"
#include <math.h>
#include <string.h>

/* ---- so(3) Lie algebra ---- */
void so3_hat(const vec3_t *w, double out[9]) {
    out[0]=0.0;   out[1]=-w->z; out[2]=w->y;
    out[3]=w->z;  out[4]=0.0;   out[5]=-w->x;
    out[6]=-w->y; out[7]=w->x;  out[8]=0.0;
}
dcm_t so3_exp(const vec3_t *w) {
    double theta = vec3_norm(*w);
    if (theta < 1e-15) return dcm_identity();
    vec3_t u = vec3_scale(*w, 1.0/theta);
    double c = cos(theta), s = sin(theta);
    dcm_t R;
    R.m[0][0] = c + u.x*u.x*(1.0-c);
    R.m[0][1] = u.x*u.y*(1.0-c) - u.z*s;
    R.m[0][2] = u.x*u.z*(1.0-c) + u.y*s;
    R.m[1][0] = u.y*u.x*(1.0-c) + u.z*s;
    R.m[1][1] = c + u.y*u.y*(1.0-c);
    R.m[1][2] = u.y*u.z*(1.0-c) - u.x*s;
    R.m[2][0] = u.z*u.x*(1.0-c) - u.y*s;
    R.m[2][1] = u.z*u.y*(1.0-c) + u.x*s;
    R.m[2][2] = c + u.z*u.z*(1.0-c);
    return R;
}
vec3_t so3_log(const dcm_t *R) {
    double theta = acos((R->m[0][0]+R->m[1][1]+R->m[2][2]-1.0)/2.0);
    if (theta < 1e-15) return VEC3_ZERO;
    double s = sin(theta);
    if (fabs(s) < 1e-15) { vec3_t v={M_PI,0,0}; return v; }
    vec3_t w;
    w.x = (R->m[2][1]-R->m[1][2])/(2.0*s)*theta;
    w.y = (R->m[0][2]-R->m[2][0])/(2.0*s)*theta;
    w.z = (R->m[1][0]-R->m[0][1])/(2.0*s)*theta;
    return w;
}

/* ---- Quaternion Kinematics ---- */
quaternion_t att_kin_quat_derivative(quaternion_t q, vec3_t omega) {
    quaternion_t omega_q = {0.0, omega.x, omega.y, omega.z};
    quaternion_t dq = quat_multiply(q, omega_q);
    dq.w *= 0.5; dq.x *= 0.5; dq.y *= 0.5; dq.z *= 0.5;
    return dq;
}
void att_kin_dcm_derivative(const dcm_t *R, vec3_t omega, dcm_t *dRdt) {
    double wh[9]; so3_hat(&omega, wh);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
        dRdt->m[i][j] = -(wh[i*3+0]*R->m[0][j]+wh[i*3+1]*R->m[1][j]+wh[i*3+2]*R->m[2][j]);
    }
}
mrp_t att_kin_mrp_derivative(mrp_t sigma, vec3_t omega) {
    double s2 = sigma.s1*sigma.s1+sigma.s2*sigma.s2+sigma.s3*sigma.s3;
    mrp_t ds;
    ds.s1 = 0.25*((1.0-s2)*omega.x + 2.0*(sigma.s2*omega.z-sigma.s3*omega.y) + 2.0*(sigma.s1*sigma.s1*omega.x+sigma.s1*sigma.s2*omega.y+sigma.s1*sigma.s3*omega.z));
    ds.s2 = 0.25*((1.0-s2)*omega.y + 2.0*(sigma.s3*omega.x-sigma.s1*omega.z) + 2.0*(sigma.s2*sigma.s1*omega.x+sigma.s2*sigma.s2*omega.y+sigma.s2*sigma.s3*omega.z));
    ds.s3 = 0.25*((1.0-s2)*omega.z + 2.0*(sigma.s1*omega.y-sigma.s2*omega.x) + 2.0*(sigma.s3*sigma.s1*omega.x+sigma.s3*sigma.s2*omega.y+sigma.s3*sigma.s3*omega.z));
    return ds;
}
euler_angles_t att_kin_euler321_derivative(euler_angles_t euler, vec3_t omega) {
    double sphi=sin(euler.phi), cphi=cos(euler.phi), stheta=sin(euler.theta), ctheta=cos(euler.theta);
    euler_angles_t de;
    if (fabs(ctheta) < 1e-10) { de.phi=omega.x; de.theta=omega.y; de.psi=omega.z; return de; }
    de.phi = omega.x + sphi*tan(euler.theta)*omega.y + cphi*tan(euler.theta)*omega.z;
    de.theta = cphi*omega.y - sphi*omega.z;
    de.psi = sphi/ctheta*omega.y + cphi/ctheta*omega.z;
    return de;
}

quaternion_t att_kin_quat_integrate(quaternion_t q, vec3_t omega, double dt) {
    quaternion_t dq = att_kin_quat_derivative(q, omega);
    quaternion_t qn = {q.w+dq.w*dt, q.x+dq.x*dt, q.y+dq.y*dt, q.z+dq.z*dt};
    return quat_normalize(qn);
}
quaternion_t att_kin_quat_integrate_exact(quaternion_t q, vec3_t omega, double dt) {
    double w_norm = vec3_norm(omega);
    if (w_norm < 1e-15) return q;
    double half = 0.5*w_norm*dt;
    vec3_t axis = vec3_scale(omega, 1.0/w_norm);
    quaternion_t dq = quat_from_axis_angle(axis, w_norm*dt);
    return quat_multiply(q, dq);
}

/* ---- Attitude Dynamics ---- */
vec3_t att_dyn_angular_accel(const inertia_tensor_t *I, vec3_t omega, vec3_t tau) {
    vec3_t h; h.x=I->Ixx*omega.x+I->Ixy*omega.y+I->Ixz*omega.z;
    h.y=I->Ixy*omega.x+I->Iyy*omega.y+I->Iyz*omega.z;
    h.z=I->Ixz*omega.x+I->Iyz*omega.y+I->Izz*omega.z;
    vec3_t wh = vec3_cross(omega, h);
    vec3_t rhs = vec3_sub(tau, wh);
    /* Solve I*alpha = rhs via Cramer's rule for 3x3 */
    double det = I->Ixx*(I->Iyy*I->Izz-I->Iyz*I->Iyz)
               - I->Ixy*(I->Ixy*I->Izz-I->Iyz*I->Ixz)
               + I->Ixz*(I->Ixy*I->Iyz-I->Iyy*I->Ixz);
    if (fabs(det) < 1e-20) return VEC3_ZERO;
    double inv11=(I->Iyy*I->Izz-I->Iyz*I->Iyz)/det;
    double inv12=-(I->Ixy*I->Izz-I->Ixz*I->Iyz)/det;
    double inv13=(I->Ixy*I->Iyz-I->Ixz*I->Iyy)/det;
    double inv22=(I->Ixx*I->Izz-I->Ixz*I->Ixz)/det;
    double inv23=-(I->Ixx*I->Iyz-I->Ixy*I->Ixz)/det;
    double inv33=(I->Ixx*I->Iyy-I->Ixy*I->Ixy)/det;
    vec3_t alpha;
    alpha.x = inv11*rhs.x+inv12*rhs.y+inv13*rhs.z;
    alpha.y = inv12*rhs.x+inv22*rhs.y+inv23*rhs.z;
    alpha.z = inv13*rhs.x+inv23*rhs.y+inv33*rhs.z;
    return alpha;
}
double att_dyn_kinetic_energy(const inertia_tensor_t *I, vec3_t omega) {
    return 0.5*(I->Ixx*omega.x*omega.x + I->Iyy*omega.y*omega.y + I->Izz*omega.z*omega.z
               + 2.0*I->Ixy*omega.x*omega.y + 2.0*I->Ixz*omega.x*omega.z + 2.0*I->Iyz*omega.y*omega.z);
}
vec3_t att_dyn_angular_momentum(const inertia_tensor_t *I, vec3_t omega) {
    vec3_t h;
    h.x=I->Ixx*omega.x+I->Ixy*omega.y+I->Ixz*omega.z;
    h.y=I->Ixy*omega.x+I->Iyy*omega.y+I->Iyz*omega.z;
    h.z=I->Ixz*omega.x+I->Iyz*omega.y+I->Izz*omega.z;
    return h;
}
void att_dyn_step(rigid_body_state_t *state, vec3_t tau_net, double dt) {
    vec3_t alpha = att_dyn_angular_accel(&state->inertia, state->omega, tau_net);
    state->omega = vec3_add(state->omega, vec3_scale(alpha, dt));
    state->attitude = att_kin_quat_integrate_exact(state->attitude, state->omega, dt);
    state->attitude = quat_normalize(state->attitude);
}

/* ---- Conversions ---- */
quaternion_t rodrigues_to_quat(rodrigues_t g) {
    double g2 = g.g1*g.g1+g.g2*g.g2+g.g3*g.g3;
    double den = 1.0+g2;
    quaternion_t q = {1.0/den, g.g1/den, g.g2/den, g.g3/den};
    return quat_normalize(q);
}
rodrigues_t quat_to_rodrigues(quaternion_t q) {
    rodrigues_t g;
    if (fabs(q.w) < 1e-15) { g.g1=0;g.g2=0;g.g3=0; return g; }
    g.g1=q.x/q.w; g.g2=q.y/q.w; g.g3=q.z/q.w;
    return g;
}
mrp_t quat_to_mrp(quaternion_t q) {
    mrp_t s;
    if (q.w < -1e-10) { q.w=-q.w; q.x=-q.x; q.y=-q.y; q.z=-q.z; }
    double den = 1.0+q.w;
    if (fabs(den) < 1e-15) { s.s1=0;s.s2=0;s.s3=0; return s; }
    s.s1=q.x/den; s.s2=q.y/den; s.s3=q.z/den;
    return s;
}
quaternion_t mrp_to_quat(mrp_t sigma) {
    double s2=sigma.s1*sigma.s1+sigma.s2*sigma.s2+sigma.s3*sigma.s3;
    double den=1.0+s2;
    quaternion_t q = {(1.0-s2)/den, 2.0*sigma.s1/den, 2.0*sigma.s2/den, 2.0*sigma.s3/den};
    return quat_normalize(q);
}
mrp_t mrp_shadow(mrp_t sigma) {
    double s2=sigma.s1*sigma.s1+sigma.s2*sigma.s2+sigma.s3*sigma.s3;
    if (s2 < 1e-30) { mrp_t z={0,0,0}; return z; }
    mrp_t sh = {-sigma.s1/s2, -sigma.s2/s2, -sigma.s3/s2};
    return sh;
}
dcm_t mrp_to_dcm(mrp_t sigma) { return dcm_from_quaternion(mrp_to_quat(sigma)); }
mrp_t dcm_to_mrp(dcm_t R) { return quat_to_mrp(dcm_to_quaternion(R)); }

/* ---- Attitude Error ---- */
attitude_error_t attitude_error_compute(quaternion_t q_meas, quaternion_t q_ref) {
    attitude_error_t err;
    err.relative_quat = quat_multiply(q_meas, quat_conjugate(q_ref));
    err.relative_quat = quat_normalize(err.relative_quat);
    double dot = q_meas.w*q_ref.w+q_meas.x*q_ref.x+q_meas.y*q_ref.y+q_meas.z*q_ref.z;
    if (dot > 1.0) dot = 1.0;
    if (dot < -1.0) dot = -1.0;
    err.principal_angle_rad = 2.0*acos(fabs(dot));
    if (err.principal_angle_rad < 1e-12) err.error_axis = VEC3_X;
    else {
        err.error_axis.x = err.relative_quat.x;
        err.error_axis.y = err.relative_quat.y;
        err.error_axis.z = err.relative_quat.z;
        double nrm = sqrt(err.error_axis.x*err.error_axis.x+
                         err.error_axis.y*err.error_axis.y+
                         err.error_axis.z*err.error_axis.z);
        if (nrm > 1e-15) { err.error_axis.x/=nrm; err.error_axis.y/=nrm; err.error_axis.z/=nrm; }
    }
    return err;
}

/* ---- Disturbance Torques ---- */
vec3_t disturb_gravity_gradient(vec3_t r_eci, double mu,
                                 const dcm_t *dcm_body_eci,
                                 const inertia_tensor_t *I) {
    double r = vec3_norm(r_eci);
    if (r < 1.0) return VEC3_ZERO;
    vec3_t u_eci = vec3_scale(r_eci, 1.0/r);
    vec3_t u_body = dcm_rotate_vector(*dcm_body_eci, u_eci);
    vec3_t Iu; Iu.x=I->Ixx*u_body.x+I->Ixy*u_body.y+I->Ixz*u_body.z;
    Iu.y=I->Ixy*u_body.x+I->Iyy*u_body.y+I->Iyz*u_body.z;
    Iu.z=I->Ixz*u_body.x+I->Iyz*u_body.y+I->Izz*u_body.z;
    vec3_t tau = vec3_cross(u_body, Iu);
    return vec3_scale(tau, 3.0*mu/(r*r*r));
}
vec3_t disturb_magnetic_dipole(vec3_t b_body, vec3_t residual_dipole) {
    return vec3_cross(residual_dipole, b_body);
}
vec3_t disturb_solar_radiation(vec3_t sun_body, double area,
                                double reflectivity, vec3_t cp_offset) {
    double P_sun = 4.56e-6; /* N/m^2 at 1 AU */
    return vec3_scale(vec3_cross(cp_offset, sun_body), -P_sun*area*(1.0+reflectivity));
}
vec3_t disturb_aerodynamic(vec3_t v_body, double rho, double cd,
                            double front_area, vec3_t cp_offset) {
    double v = vec3_norm(v_body);
    if (v < 1e-6) return VEC3_ZERO;
    vec3_t v_hat = vec3_scale(v_body, 1.0/v);
    double F = 0.5*rho*v*v*cd*front_area;
    return vec3_scale(vec3_cross(cp_offset, v_hat), -F);
}

/* ---- Slew Maneuver ---- */
quaternion_t slew_eigenaxis(quaternion_t q_current, quaternion_t q_target) {
    quaternion_t q_err = quat_multiply(q_target, quat_conjugate(q_current));
    return quat_normalize(q_err);
}
double slew_angle(quaternion_t q_current, quaternion_t q_target) {
    double dot = q_current.w*q_target.w+q_current.x*q_target.x+q_current.y*q_target.y+q_current.z*q_target.z;
    if (dot > 1.0) dot = 1.0;
    if (dot < -1.0) dot = -1.0;
    return 2.0*acos(fabs(dot));
}
vec3_t slew_axis(quaternion_t q_current, quaternion_t q_target) {
    quaternion_t q_err = slew_eigenaxis(q_current, q_target);
    vec3_t axis = {q_err.x, q_err.y, q_err.z};
    double n = vec3_norm(axis);
    if (n < 1e-12) return VEC3_X;
    return vec3_scale(axis, 1.0/n);
}

/* ---- Sun-Acquisition ---- */
double sun_acq_spin_rate(double sun_sensor_fov_half_deg, double search_time_s) {
    return (360.0/sun_sensor_fov_half_deg) * (M_PI/180.0) / search_time_s;
}

/* ---- Earth-Pointing ---- */
quaternion_t earth_pointing_attitude(vec3_t r_eci, vec3_t v_eci,
                                      quaternion_t q_current) {
    vec3_t nadir = vec3_scale(vec3_normalize(r_eci), -1.0);
    /* Align body z-axis with nadir */
    return quat_from_two_vectors(VEC3_Z, nadir);
}
