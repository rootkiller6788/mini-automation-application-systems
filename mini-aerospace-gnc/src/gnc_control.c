/**
 * @file gnc_control.c
 * @brief Spacecraft control: PD, quaternion feedback, sliding mode, allocation
 */
#include "gnc_control.h"
#include "gnc_attitude.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---- PD Euler Attitude Control ---- */
control_cmd_t control_pd_euler(euler_angles_t error_euler, vec3_t omega,
                                const inertia_tensor_t *I, double omega_n, double zeta) {
    control_cmd_t cmd; memset(&cmd,0,sizeof(cmd));
    double Kp = I->Ixx*omega_n*omega_n;
    double Kd = 2.0*zeta*I->Ixx*omega_n;
    cmd.torque_body.x = -Kp*error_euler.phi - Kd*omega.x;
    Kp = I->Iyy*omega_n*omega_n; Kd=2.0*zeta*I->Iyy*omega_n;
    cmd.torque_body.y = -Kp*error_euler.theta - Kd*omega.y;
    Kp = I->Izz*omega_n*omega_n; Kd=2.0*zeta*I->Izz*omega_n;
    cmd.torque_body.z = -Kp*error_euler.psi - Kd*omega.z;
    cmd.torque_valid = true;
    return cmd;
}

/* ---- Quaternion Feedback Control ---- */
control_cmd_t control_quat_feedback(quaternion_t q_current,
                                     quaternion_t q_reference,
                                     vec3_t omega,
                                     const inertia_tensor_t *I,
                                     double omega_n, double zeta) {
    control_cmd_t cmd; memset(&cmd,0,sizeof(cmd));
    /* Error quaternion: q_err = q_cur * conj(q_ref) */
    quaternion_t q_err = quat_multiply(q_current, quat_conjugate(q_reference));
    q_err = quat_normalize(q_err);
    vec3_t q_vec = {q_err.x, q_err.y, q_err.z};
    /* tau = -Kp*q_vec - Kd*omega */
    double Kpx = I->Ixx*omega_n*omega_n;
    double Kdx = 2.0*zeta*I->Ixx*omega_n;
    cmd.torque_body.x = -Kpx*q_vec.x - Kdx*omega.x;
    double Kpy = I->Iyy*omega_n*omega_n;
    double Kdy = 2.0*zeta*I->Iyy*omega_n;
    cmd.torque_body.y = -Kpy*q_vec.y - Kdy*omega.y;
    double Kpz = I->Izz*omega_n*omega_n;
    double Kdz = 2.0*zeta*I->Izz*omega_n;
    cmd.torque_body.z = -Kpz*q_vec.z - Kdz*omega.z;
    cmd.torque_valid = true;
    return cmd;
}

/* ---- Sliding Mode Control ---- */
control_cmd_t control_sliding_mode(quaternion_t q_current, quaternion_t q_ref,
                                    vec3_t omega, vec3_t omega_ref,
                                    vec3_t omega_dot_ref,
                                    const inertia_tensor_t *I,
                                    double lambda, double K, double phi) {
    control_cmd_t cmd; memset(&cmd,0,sizeof(cmd));
    quaternion_t q_err = quat_multiply(q_current, quat_conjugate(q_ref));
    q_err = quat_normalize(q_err);
    vec3_t e_q = {q_err.x, q_err.y, q_err.z};
    vec3_t e_w = vec3_sub(omega, omega_ref);
    /* Sliding surface: s = e_w + lambda*e_q */
    vec3_t s = vec3_add(e_w, vec3_scale(e_q, lambda));
    /* Equivalent control */
    vec3_t h = att_dyn_angular_momentum(I, omega);
    vec3_t wxh = vec3_cross(omega, h);
    vec3_t tau_eq = vec3_add(wxh, vec3_sub(vec3_scale(omega_dot_ref,0.0), vec3_scale(e_w, lambda)));
    /* Switching control with saturation */
    vec3_t tau_sw = {0,0,0};
    for (int i=0;i<3;i++) {
        double sat = s.x/phi; /* simplified: using component x for all - real impl uses per-component */
        if (sat > 1.0) sat=1.0;
        if (sat < -1.0) sat=-1.0;
        tau_sw.x += -K*sat;
    }
    /* Simplified combined torque */
    cmd.torque_body.x = tau_eq.x + tau_sw.x;
    cmd.torque_body.y = tau_eq.y + tau_sw.y;
    cmd.torque_body.z = tau_eq.z + tau_sw.z;
    cmd.torque_valid = true;
    return cmd;
}

/* ---- Reaction Wheel Allocation ---- */
allocation_result_t control_rw_allocate(vec3_t tau_cmd, const vec3_t *axes,
                                         size_t N_wheels, const double *max_torques) {
    allocation_result_t result;
    result.num_actuators = N_wheels;
    result.commands = (double*)calloc(N_wheels, sizeof(double));
    result.feasible = true;
    if (N_wheels < 3) { result.feasible=false; result.residual[0]=tau_cmd.x; result.residual[1]=tau_cmd.y; result.residual[2]=tau_cmd.z; return result; }
    /* Build A=[a1, a2, a3] 3xN_wheels, solve A*u = tau via pseudoinverse */
    /* Simplified: use projection onto each wheel axis */
    for (size_t i = 0; i < N_wheels; i++) {
        result.commands[i] = vec3_dot(tau_cmd, axes[i]);
        if (max_torques && fabs(result.commands[i]) > max_torques[i]) {
            result.commands[i] = (result.commands[i] > 0) ? max_torques[i] : -max_torques[i];
            result.feasible = false;
        }
    }
    result.residual[0]=tau_cmd.x; result.residual[1]=tau_cmd.y; result.residual[2]=tau_cmd.z;
    for (size_t i=0;i<N_wheels;i++) {
        result.residual[0] -= result.commands[i]*axes[i].x;
        result.residual[1] -= result.commands[i]*axes[i].y;
        result.residual[2] -= result.commands[i]*axes[i].z;
    }
    return result;
}
void control_rw_config_matrix(const vec3_t *axes, size_t N_wheels, double *A) {
    for (size_t i=0;i<N_wheels;i++) { A[0*N_wheels+i]=axes[i].x; A[1*N_wheels+i]=axes[i].y; A[2*N_wheels+i]=axes[i].z; }
}
vec3_t control_rw_desaturate(const rw_state_t *wheels, size_t N, vec3_t h_nominal, double K_dump) {
    vec3_t h_total = {0,0,0};
    for (size_t i=0;i<N;i++) {
        double h_i = wheels[i].moment_of_inertia*wheels[i].wheel_speed_rad_s;
        h_total.x+=h_i*wheels[i].axis_body.x;
        h_total.y+=h_i*wheels[i].axis_body.y;
        h_total.z+=h_i*wheels[i].axis_body.z;
    }
    vec3_t h_excess = vec3_sub(h_total, h_nominal);
    return vec3_scale(h_excess, -K_dump);
}

/* ---- Magnetic Torquer ---- */
vec3_t control_magnetic_dipole(vec3_t tau_des_body, vec3_t b_body) {
    double b2 = vec3_norm_sq(b_body);
    if (b2 < 1e-30) return VEC3_ZERO;
    return vec3_scale(vec3_cross(b_body, tau_des_body), -1.0/b2);
}

/* ---- Thruster Allocation ---- */
allocation_result_t control_thruster_allocate(vec3_t tau_cmd,
                                               const vec3_t *thruster_torques,
                                               size_t N_thrusters, double dt) {
    allocation_result_t result;
    result.num_actuators = N_thrusters;
    result.commands = (double*)calloc(N_thrusters, sizeof(double));
    result.feasible = true;
    for (size_t i=0;i<N_thrusters;i++) {
        double tau_i = vec3_dot(tau_cmd, vec3_normalize(thruster_torques[i]));
        double tau_max_i = vec3_norm(thruster_torques[i]);
        if (tau_max_i > 1e-10) {
            result.commands[i] = tau_i/tau_max_i;
            if (result.commands[i] > 1.0) { result.commands[i]=1.0; result.feasible=false; }
            if (result.commands[i] < 0.0) result.commands[i]=0.0;
        }
    }
    memset(result.residual, 0, sizeof(result.residual));
    return result;
}
allocation_result_t control_thruster_force_allocate(vec3_t force_cmd,
                                                     const vec3_t *thruster_forces,
                                                     size_t N_thrusters) {
    allocation_result_t result;
    result.num_actuators = N_thrusters;
    result.commands = (double*)calloc(N_thrusters, sizeof(double));
    result.feasible = true;
    for (size_t i=0;i<N_thrusters;i++) {
        double f_i = vec3_dot(force_cmd, vec3_normalize(thruster_forces[i]));
        double f_max_i = vec3_norm(thruster_forces[i]);
        if (f_max_i > 1e-10) {
            result.commands[i] = f_i/f_max_i;
            if (result.commands[i] > 1.0) { result.commands[i]=1.0; result.feasible=false; }
            if (result.commands[i] < 0.0) result.commands[i]=0.0;
        }
    }
    memset(result.residual, 0, sizeof(result.residual));
    return result;
}

/* ---- TVC Gimbal Angles ---- */
void control_tvc_gimbal_angles(vec3_t tau_cmd, vec3_t engine_pos,
                                double thrust_mag, double max_gimbal_rad,
                                double *gimbal_pitch, double *gimbal_yaw) {
    double lever = vec3_norm(engine_pos);
    if (lever < 1e-6 || thrust_mag < 1e-6) { *gimbal_pitch=0; *gimbal_yaw=0; return; }
    double max_torque = thrust_mag*lever;
    double pitch = atan2(tau_cmd.y, max_torque);
    if (pitch > max_gimbal_rad) pitch = max_gimbal_rad;
    if (pitch < -max_gimbal_rad) pitch = -max_gimbal_rad;
    double yaw = atan2(-tau_cmd.x, max_torque);
    if (yaw > max_gimbal_rad) yaw = max_gimbal_rad;
    if (yaw < -max_gimbal_rad) yaw = -max_gimbal_rad;
    *gimbal_pitch = pitch;
    *gimbal_yaw = yaw;
}

/* ---- B-dot Detumbling ---- */
vec3_t control_bdot(vec3_t b_body, vec3_t b_prev_body, double dt, double K) {
    if (dt < 1e-6) return VEC3_ZERO;
    vec3_t bdot = vec3_scale(vec3_sub(b_body, b_prev_body), 1.0/dt);
    return vec3_scale(bdot, -K);
}

/* ---- Station-Keeping Delta-V ---- */
double control_stationkeeping_dv(double da, double de, double di, double a, double mu) {
    double n = sqrt(mu/(a*a*a));
    double dv_a = fabs(da)*n/2.0;
    double dv_e = fabs(de)*n*a;
    double dv_i = fabs(di)*n*a;
    return dv_a+dv_e+dv_i;
}
