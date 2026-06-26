#ifndef ROBOT_CONTROL_H
#define ROBOT_CONTROL_H
#include "robot_types.h"
/*
 * Robot Control: Joint-space, Task-space, Force, Adaptive
 * L1: PID, computed torque, impedance, hybrid force/position
 * L2: feedback linearization, passivity-based control, compliance
 * L4: Lyapunov stability of PD+gravity (Takegaki-Arimoto 1981)
 * L5: gain tuning, feedforward, gravity cancellation
 * L8: impedance (Hogan 1985), hybrid (Raibert-Craig 1981), adaptive (Slotine-Li 1987)
 * Ref: Spong Ch.6-7, Siciliano Ch.8-9
 * Courses: MIT 6.302, Stanford ENGR207B, ETH 151-0563
 */

/* PID with anti-windup clamping */
void pid_init(PIDState *pid, double kp, double ki, double kd,
              double out_min, double out_max);
double pid_update(PIDState *pid, double setpoint, double actual, double dt);
void pid_reset(PIDState *pid);

/*
 * PD + Gravity Compensation
 * Theorem (Takegaki & Arimoto 1981): global asymptotic stability for
 * V = 0.5*q_dot^T*M(q)*q_dot + 0.5*e^T*Kp*e, V_dot = -q_dot^T*Kd*q_dot <= 0
 */
int control_pd_gravity(const RobotArm *robot,
                       const double q[12], const double q_dot[12],
                       const double q_des[12], const double q_dot_des[12],
                       const double kp[12], const double kd[12],
                       double tau[12]);

/*
 * Computed Torque (Feedback Linearization)
 * tau = M(q)*(q_ddot_des + Kp*e + Kd*e_dot) + c(q,q_dot) + g(q)
 * Closed-loop: e_ddot + Kd*e_dot + Kp*e = 0 -> exponentially stable
 */
int control_computed_torque(const RobotArm *robot,
                            const double q[12], const double q_dot[12],
                            const double q_des[12], const double q_dot_des[12],
                            const double q_ddot_des[12],
                            const ComputedTorqueParams *params,
                            double tau[12]);

/*
 * Impedance Control (Hogan 1985)
 * M_d*e_ddot + D_d*e_dot + K_d*e = F_ext at end-effector
 * tau = J^T*(Lambda*control_term + ...) + N
 */
int control_impedance(const RobotArm *robot,
                      const double q[12], const double q_dot[12],
                      const ImpedanceParams *imp,
                      const double f_ext[6],
                      double tau[12]);

/*
 * Hybrid Force/Position (Raibert & Craig 1981)
 * S = diag(s_i): s_i=1 force, s_i=0 position
 * tau = J^T*[S*f_des + (I-S)*u_pos] + g(q)
 */
int control_hybrid_force_position(const RobotArm *robot,
                                  const double q[12], const double q_dot[12],
                                  const HybridControlParams *hcp,
                                  const RobotPose *actual,
                                  double tau[12]);

/*
 * Adaptive Control (Slotine & Li 1987)
 * s = e_dot + Lambda*e, tau = Y*theta_hat - Kd*s
 * d(theta_hat)/dt = -Gamma*Y^T*s
 */
int control_adaptive_slotine_li(const RobotArm *robot,
                                const double q[12], const double q_dot[12],
                                const double q_des[12], const double q_dot_des[12],
                                const double q_ddot_des[12],
                                double theta_hat[30], double tau[12]);

/*
 * Operational Space Control (Khatib 1987)
 * F = Lambda(x)*(x_ddot_des + Kv*e_dot + Kp*e) + mu + p
 * tau = J^T*F + (I-J^T*J_bar^T)*Gamma_0
 */
int control_operational_space(const RobotArm *robot,
                              const double q[12], const double q_dot[12],
                              const RobotPose *x_des,
                              double tau[12]);

/* Convenience: joint-space PID for all joints */
int control_joint_pid(const RobotArm *robot,
                      const double q_des[12], const double q_dot_des[12],
                      PIDState pid[12], double dt, double tau[12]);

/* Initialize PID array */
void control_init_pid_array(PIDState pid[12], int n,
                            double kp, double ki, double kd,
                            double out_min, double out_max);

/* Torque saturation */
void control_saturate_torque(double tau[12], int n, double tau_max);

/* Gravity compensation only (zero-G mode) */
int control_gravity_compensation(const RobotArm *robot,
                                  const double q[12], double tau[12]);

#endif
