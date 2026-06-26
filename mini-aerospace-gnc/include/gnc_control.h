/**
 * @file gnc_control.h
 * @brief Spacecraft Attitude and Orbit Control: Actuation, Allocation,
 *        and Control Laws
 *
 * Implements attitude control laws (PD, quaternion feedback, sliding
 * mode), momentum management, control allocation (reaction wheels,
 * thrusters, CMGs, magnetic torquers), thruster-based orbit control,
 * and thrust vector control for launch vehicles.
 *
 * Knowledge Coverage:
 *   L1 - control_cmd_t, allocation_result_t, rw_state_t type definitions
 *   L2 - Feedback control principle: error = reference - current,
 *        control = K*error; control allocation: map virtual control
 *        to actuator commands
 *   L3 - Lyapunov stability theory for attitude control (positive
 *        definite Lyapunov function V = 0.5*w^T*I*w + k*delta_q^T*delta_q)
 *   L4 - Lyapunov's direct method: if dV/dt < 0 along trajectories,
 *        system is asymptotically stable
 *   L5 - PD control, quaternion feedback (Wie & Barba 1985),
 *        sliding mode control, reaction wheel allocation (pseudoinverse),
 *        CMG steering (Moore-Penrose + null-space), magnetic torque
 *        projection, PWM thruster modulation, TVC gimbal control
 *   L7 - Detumbling mode, sun-acquisition, Earth-pointing,
 *        orbit maintenance (station-keeping), desaturation maneuvers
 *   L8 - Sliding mode control for robust attitude tracking
 *
 * Ref: Wie (2008); Sidi (1997); Markley & Crassidis (2014)
 * School: MIT 16.31, Stanford AA271, Caltech CDS 110, ETH 151-0563
 */

#ifndef GNC_CONTROL_H
#define GNC_CONTROL_H

#include "gnc_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1 — Control Command and Allocation Types
 * ========================================================================= */

/** Virtual control demand (torque/force in body frame). */
typedef struct {
    vec3_t torque_body;     /* desired control torque (Nm) */
    vec3_t force_body;      /* desired control force (N), optional */
    bool   torque_valid;
    bool   force_valid;
} control_cmd_t;

/** Allocated actuator commands. */
typedef struct {
    double *commands;        /* actuator commands (Nm, N, or PWM) */
    size_t  num_actuators;
    bool    feasible;        /* command within saturation limits */
    double  residual[3];    /* unallocated torque residual (Nm) */
} allocation_result_t;

/** Reaction wheel state. */
typedef struct {
    double wheel_speed_rad_s;  /* current wheel speed (rad/s)   */
    double max_speed_rad_s;    /* max wheel speed (rad/s)       */
    double max_torque;         /* max motor torque (Nm)         */
    double moment_of_inertia;  /* wheel inertia (kg*m^2)        */
    double friction_coeff;     /* viscous friction coefficient  */
    vec3_t axis_body;          /* spin axis in body frame       */
} rw_state_t;

/* =========================================================================
 * L5 — PD Attitude Control (SISO decoupled, for small angles)
 *
 * tau_i = -Kp_i * theta_error_i - Kd_i * omega_i
 * where i = roll, pitch, yaw axis.
 * Valid for small Euler angle errors (< 10 deg).
 *
 * Gains (Wie 2008):
 *   Kp_i = I_i * omega_n^2
 *   Kd_i = 2 * zeta * I_i * omega_n
 * where omega_n = natural frequency (rad/s), zeta = damping ratio.
 * ========================================================================= */

control_cmd_t control_pd_euler(euler_angles_t error_euler, vec3_t omega,
                                const inertia_tensor_t *I,
                                double omega_n, double zeta);

/* =========================================================================
 * L5 — Quaternion Feedback Control (Wie & Barba, 1985)
 *
 * Globally stable attitude control using quaternion error.
 * tau = -Kp * q_error_vec - Kd * omega
 * where q_error = current * conj(reference),
 * q_error_vec = [qx, qy, qz] (vector part of error quaternion).
 *
 * Lyapunov function:
 *   V = 0.5 * omega^T * I * omega + Kp * (delta_q_vec^T * delta_q_vec
 *       + (1 - delta_q_w)^2)
 *   dV/dt = -Kd * omega^T * omega <= 0  (globally asymptotically stable)
 *
 * Gains: Kp = I * omega_n^2, Kd = 2*zeta*I*omega_n  (for small errors)
 *
 * Ref: Wie, Weiss & Arapostathis, JGCD 12(3):375-380 (1989)
 * ========================================================================= */

control_cmd_t control_quat_feedback(quaternion_t q_current,
                                     quaternion_t q_reference,
                                     vec3_t omega,
                                     const inertia_tensor_t *I,
                                     double omega_n, double zeta);

/* =========================================================================
 * L5 — Sliding Mode Attitude Control
 *
 * Robust control for attitude tracking with bounded disturbances.
 * Sliding surface: s = omega_error + lambda * q_error_vec
 *
 * Control law: tau = -K * sat(s / phi) + omega x (I*omega)
 *                - I * (lambda * qdot_error - omega_dot_ref + omega x omega_ref)
 *
 * where sat() is the saturation function (reduces chattering).
 * The equivalent control cancels the nominal dynamics;
 * the switching term drives the system to the sliding surface.
 *
 * Ref: Slotine & Li, "Applied Nonlinear Control" (1991) Ch.7
 *      Lo & Chen, IEEE TAC 40(6):1129-1133 (1995)
 * ========================================================================= */

control_cmd_t control_sliding_mode(quaternion_t q_current,
                                    quaternion_t q_ref,
                                    vec3_t omega, vec3_t omega_ref,
                                    vec3_t omega_dot_ref,
                                    const inertia_tensor_t *I,
                                    double lambda, double K, double phi);

/* =========================================================================
 * L5 — Reaction Wheel Control Allocation
 *
 * Given desired torque tau_cmd (3x1) and wheel configuration matrix A
 * (3 x N_wheels, each column = wheel spin axis), find wheel torque
 * commands u that satisfy A*u = tau_cmd.
 *
 * Minimum-norm solution (Moore-Penrose pseudoinverse):
 *   u = A^T * (A * A^T)^{-1} * tau_cmd
 *
 * For N < 3 (underactuated), best-effort projection.
 * For N > 3 (redundant), null-space can be used for momentum management.
 *
 * Ref: Sidi (1997) Ch.7; Markley & Crassidis (2014) Ch.8
 * ========================================================================= */

/** Allocate wheel torques. axes: 3xN matrix (each column = axis), N_wheels. */
allocation_result_t control_rw_allocate(vec3_t tau_cmd,
                                         const vec3_t *axes,
                                         size_t N_wheels,
                                         const double *max_torques);

/** Compute configuration matrix A from wheel axes. */
void control_rw_config_matrix(const vec3_t *axes, size_t N_wheels,
                               double *A);  /* A is 3xN row-major */

/** Momentum dumping: compute torque to desaturate wheels using magnetic torquers.
 *  tau_dump = -K_dump * (h_wheels - h_nominal) */
vec3_t control_rw_desaturate(const rw_state_t *wheels, size_t N,
                              vec3_t h_nominal, double K_dump);

/* =========================================================================
 * L5 — Magnetic Torquer Control
 *
 * Magnetic torque: tau = m x B
 * where m = magnetic dipole moment (A*m^2), B = Earth field (T).
 *
 * Given desired torque tau_des, compute dipole:
 *   m = (B x tau_des) / |B|^2  (component perpendicular to B only)
 *
 * Cannot generate torque parallel to B-field (underactuation).
 *
 * Ref: Wertz (1978) Ch.6; Sidi (1997) Ch.7
 * ========================================================================= */

vec3_t control_magnetic_dipole(vec3_t tau_des_body, vec3_t b_body);

/* =========================================================================
 * L5 — Thruster Control Allocation (PWM)
 *
 * On-off thrusters: given desired torque/force, compute firing times.
 * Pulse-Width Modulation (PWM) with minimum impulse bit constraint.
 *
 * For each thruster:
 *   if tau_i > 0: on_time_i = min(dt, tau_i/tau_max_i * dt)
 *   else: off_time_i = dt
 *
 * Modulated to produce average torque matching commanded torque.
 *
 * Ref: Sidi (1997) Ch.7; Wertz (1978) Ch.7
 * ========================================================================= */

/** Allocate thruster on-times for desired torque.
 *  thruster_torque_vectors: Nx3 matrix, each row = torque produced by unit
 *  firing of that thruster in body frame. dt = control period.
 *  Returns on-time fractions (0 to 1) for each thruster. */
allocation_result_t control_thruster_allocate(vec3_t tau_cmd,
                                               const vec3_t *thruster_torques,
                                               size_t N_thrusters,
                                               double dt);

/** Compute minimum-norm thruster combination for given force (e.g. orbit control).
 *  thruster_force_vectors: Nx3, each row = force vector (N) of that thruster. */
allocation_result_t control_thruster_force_allocate(vec3_t force_cmd,
                                                     const vec3_t *thruster_forces,
                                                     size_t N_thrusters);

/* =========================================================================
 * L5 — Thrust Vector Control (TVC) for Launch Vehicles
 *
 * Engine gimbal produces torque by tilting thrust vector.
 * torque = r_engine x (T * gimbal_direction)
 *
 * For two orthogonal gimbal axes (pitch and yaw):
 *   gimbal_pitch = atan2(tau_yaw, thrust * lever_arm)
 *   gimbal_yaw   = atan2(tau_pitch, thrust * lever_arm)
 * where lever_arm = distance from CM to engine gimbal point.
 *
 * Ref: Greensite, "Analysis and Design of Space Vehicle Flight
 *      Control Systems" (1970); Wie (2008) Ch.10
 * ========================================================================= */

/** Compute gimbal angles from desired torque.
 *  engine_pos: engine mount position relative to CM (body frame).
 *  thrust_mag: current engine thrust magnitude (N).
 *  gimbal_pitch/yaw: output angles (rad), limited to max_gimbal. */
void control_tvc_gimbal_angles(vec3_t tau_cmd, vec3_t engine_pos,
                                double thrust_mag, double max_gimbal_rad,
                                double *gimbal_pitch, double *gimbal_yaw);

/* =========================================================================
 * L7 — Detumbling Mode (B-dot Control)
 *
 * For initial acquisition after separation: reduce angular rates
 * using magnetic torquers. B-dot law:
 *   m = -K * dB/dt  (in body frame)
 *
 * This dissipates kinetic energy by generating torque opposing
 * the rate of change of the magnetic field direction.
 *
 * Ref: Stickler & Alfriend, JSR 13(1):56-61 (1976)
 * ========================================================================= */

vec3_t control_bdot(vec3_t b_body, vec3_t b_prev_body, double dt, double K);

/* =========================================================================
 * L7 — Station-Keeping (Orbit Control)
 *
 * Maintain spacecraft within a deadband around a reference orbit.
 * For GEO: East-West (longitude) and North-South (inclination) control.
 * For LEO: altitude maintenance against drag.
 *
 * Ref: Vallado (2013) Ch.10; Wertz & Larson (1999) Ch.13
 * ========================================================================= */

/** Compute delta-V needed to correct orbital element errors.
 *  da = a_current - a_target. Using Gauss variational equations. */
double control_stationkeeping_dv(double da, double de, double di,
                                  double a, double mu);

#ifdef __cplusplus
}
#endif

#endif /* GNC_CONTROL_H */
