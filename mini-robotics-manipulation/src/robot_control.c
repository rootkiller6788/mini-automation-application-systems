/* robot_control.c - Joint-space, Task-space, Force Control
 * L1: PID, computed torque, impedance, hybrid force/position
 * L2: feedback linearization, passivity-based control, compliance
 * L4: Lyapunov stability (Takegaki-Arimoto 1981), passivity
 * L5: gain tuning, feedforward, gravity cancellation
 * L8: impedance (Hogan 1985), hybrid (Raibert-Craig 1981), adaptive (Slotine-Li 1987)
 * Ref: Spong Ch.6-7, Siciliano Ch.8-9
 * Courses: MIT 6.302, Stanford ENGR207B, ETH 151-0563 */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include "robot_dynamics.h"
#include <math.h>
#include <string.h>

/* ===== PID Controller (L5) =====
 * Standard PID with anti-windup clamping.
 * u = kp*e + ki*integral(e)*dt + kd*de/dt
 * If output saturates, integral term is frozen. */
void pid_init(PIDState *pid, double kp, double ki, double kd,
              double out_min, double out_max) {
    pid->kp = kp; pid->ki = ki; pid->kd = kd;
    pid->integral = 0.0; pid->error_prev = 0.0;
    pid->output_max = out_max; pid->output_min = out_min;
}

double pid_update(PIDState *pid, double setpoint, double actual, double dt) {
    double error = setpoint - actual;
    /* Proportional */
    double p_term = pid->kp * error;
    /* Integral with anti-windup */
    pid->integral += error * dt;
    double i_term = pid->ki * pid->integral;
    /* Derivative */
    double d_term = 0.0;
    if (dt > 1e-12)
        d_term = pid->kd * (error - pid->error_prev) / dt;
    pid->error_prev = error;
    /* Output with saturation */
    double output = p_term + i_term + d_term;
    if (output > pid->output_max) {
        output = pid->output_max;
        /* Anti-windup: undo integral accumulation */
        pid->integral -= error * dt;
    } else if (output < pid->output_min) {
        output = pid->output_min;
        pid->integral -= error * dt;
    }
    return output;
}

void pid_reset(PIDState *pid) {
    pid->integral = 0.0;
    pid->error_prev = 0.0;
}

/* ===== PD + Gravity Compensation (L4, L5) =====
 * tau = Kp*(q_des - q) + Kd*(q_dot_des - q_dot) + g(q)
 *
 * Theorem (Takegaki & Arimoto 1981):
 *   For a robot with only gravitational potential energy, the PD+gravity
 *   controller achieves global asymptotic stability of (q_des, 0).
 *   Proof: Lyapunov function V = 0.5*q_dot^T*M(q)*q_dot + 0.5*e^T*Kp*e
 *          V_dot = -q_dot^T*Kd*q_dot <= 0, LaSalle gives convergence.
 *
 * This is the most fundamental passivity-based robot controller.
 * Requires only gravity model (no M(q), c(q,q_dot) needed). */
int control_pd_gravity(const RobotArm *robot,
                       const double q[12], const double q_dot[12],
                       const double q_des[12], const double q_dot_des[12],
                       const double kp[12], const double kd[12],
                       double tau[12]) {
    if (!robot || !q || !q_dot || !q_des || !kp || !kd || !tau) return -5;
    int n = robot->n_joints;

    /* Compute gravity vector */
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec) != 0) return -5;

    /* PD + gravity */
    for (int i=0;i<n;i++) {
        double e = q_des[i] - q[i];
        double e_dot = q_dot_des[i] - q_dot[i];
        tau[i] = kp[i]*e + kd[i]*e_dot + g_vec[i];
    }
    return 0;
}

/* ===== Computed Torque Control (Feedback Linearization) (L5, L8) =====
 * Inner loop: tau = M(q)*u + c(q,q_dot) + g(q)   (feedback linearization)
 * Outer loop: u = q_ddot_des + Kp*e + Kd*e_dot   (linear stabilizing controller)
 *
 * Closed-loop error dynamics: e_ddot + Kd*e_dot + Kp*e = 0
 * This is a linear, decoupled system — exponentially stable for Kp,Kd > 0.
 *
 * Requires exact (or good estimate of) M, c, g.
 * This is the benchmark nonlinear controller for robotics. */
int control_computed_torque(const RobotArm *robot,
                            const double q[12], const double q_dot[12],
                            const double q_des[12], const double q_dot_des[12],
                            const double q_ddot_des[12],
                            const ComputedTorqueParams *params,
                            double tau[12]) {
    if (!robot || !q || !q_dot || !q_des || !params || !tau) return -5;
    int n = robot->n_joints;

    /* Compute u = q_ddot_des + Kp*e + Kd*e_dot */
    double u[12];
    for (int i=0;i<n;i++) {
        double e = q_des[i] - q[i];
        double e_dot = q_dot_des[i] - q_dot[i];
        u[i] = q_ddot_des[i] + params->kp[i]*e + params->kd[i]*e_dot;
    }

    /* Compute M(q)*u */
    double M_u[12]={0};
    for (int i=0;i<n;i++)
        for (int j=0;j<n;j++)
            M_u[i] += params->M.data[i][j] * u[j];

    /* Compute c(q,q_dot) */
    double c_vec[12];
    if (rnea_coriolis_vector(robot, q, q_dot, c_vec) != 0) return -5;

    /* Compute g(q) */
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec) != 0) return -5;

    /* tau = M*u + c + g */
    for (int i=0;i<n;i++)
        tau[i] = M_u[i] + c_vec[i] + g_vec[i];

    return 0;
}

/* ===== Point-to-Point Computed Torque (Convenience) =====
 * Uses q_ddot_des=0 for regulatory control. */
int control_computed_torque_regulation(const RobotArm *robot,
                                       const double q[12], const double q_dot[12],
                                       const double q_des[12],
                                       const ComputedTorqueParams *params,
                                       double tau[12]) {
    double q_dot_des[12]={0}, q_ddot_des[12]={0};
    return control_computed_torque(robot, q, q_dot, q_des,
                                   q_dot_des, q_ddot_des, params, tau);
}

/* ===== Impedance Control (Hogan 1985) [L8 Advanced Topic] =====
 * Desired mass-spring-damper dynamics at end-effector:
 *   M_d*(x_ddot) + D_d*(x_dot_des - x_dot) + K_d*(x_des - x) = F_ext
 *
 * Joint torque implementation:
 *   tau = J^T * [M_d * (x_ddot_des + M_d^{-1}*(D_d*e_dot + K_d*e - F_ext))]
 *        + c(q,q_dot) + g(q)
 *
 * Makes the robot behave like a programmable mass-spring-damper system.
 * Key property: passivity (energy storage) ensures contact stability. */
int control_impedance(const RobotArm *robot,
                      const double q[12], const double q_dot[12],
                      const ImpedanceParams *imp,
                      const double f_ext[6],
                      double tau[12]) {
    if (!robot || !q || !q_dot || !imp || !tau) return -5;
    int n = robot->n_joints;

    /* Current end-effector pose */
    RobotPose pose;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (forward_kinematics(&rw, &pose) != 0) return -5;

    /* Position error in task space (6D) */
    double e_pos[3] = {
        imp->x_des.x - pose.position.x,
        imp->x_des.y - pose.position.y,
        imp->x_des.z - pose.position.z
    };

    /* Compute task-space acceleration command using impedance law:
     * F_imp = K_d*e + D_d*e_dot - F_ext  (simplified: assume x_ddot_des=0) */
    double F_imp[6]={0};
    for (int i=0;i<3;i++) {
        F_imp[i]   = imp->K[i][i]*e_pos[i]; /* position error -> force */
        F_imp[i+3] = imp->K[i+3][i+3]*0.0;  /* orientation part (simplified) */
    }
    /* Subtract external force (measured) */
    for (int i=0;i<6;i++) F_imp[i] -= f_ext[i];

    /* Compute Jacobian */
    Jacobian J;
    if (compute_jacobian(&rw, &J) != 0) return -5;

    /* tau_imp = J^T * F_imp */
    double tau_imp[12]={0};
    for (int i=0;i<n;i++)
        for (int k=0;k<6;k++)
            tau_imp[i] += J.data[k][i] * F_imp[k];

    /* Add gravity compensation */
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec) != 0) return -5;

    /* Add Coriolis compensation */
    double c_vec[12];
    if (rnea_coriolis_vector(robot, q, q_dot, c_vec) != 0) return -5;

    for (int i=0;i<n;i++)
        tau[i] = tau_imp[i] + g_vec[i] + c_vec[i];

    return 0;
}

/* ===== Hybrid Force/Position Control (Raibert & Craig 1981) [L8] =====
 * Selection matrix S = diag(s_i): s_i=1 -> force control, s_i=0 -> position.
 * Control law: tau = J^T * [S*f_des + (I-S)*(Kp*e + Kd*e_dot)] + g(q)
 *
 * Classic application: peg-in-hole insertion (force along z, position in xy).
 * The selection matrix decouples the task space into orthogonal directions. */
int control_hybrid_force_position(const RobotArm *robot,
                                  const double q[12], const double q_dot[12],
                                  const HybridControlParams *hcp,
                                  const RobotPose *actual,
                                  double tau[12]) {
    if (!robot || !q || !q_dot || !hcp || !actual || !tau) return -5;
    int n = robot->n_joints;

    /* Compute task-space control wrench */
    double F_task[6]={0};
    double e_pos[3] = {
        hcp->imp.x_des.x - actual->position.x,
        hcp->imp.x_des.y - actual->position.y,
        hcp->imp.x_des.z - actual->position.z
    };

    for (int i=0;i<6;i++) {
        if (hcp->S[i] > 0.5) {
            /* Force-controlled direction */
            F_task[i] = hcp->f_des[i];
        } else {
            /* Position-controlled direction via impedance */
            if (i<3) F_task[i] = hcp->imp.K[i][i] * e_pos[i];
            else     F_task[i] = 0.0;
        }
    }

    /* Compute Jacobian and map to joint torques */
    Jacobian J;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (compute_jacobian(&rw, &J) != 0) return -5;

    double tau_task[12]={0};
    for (int i=0;i<n;i++)
        for (int k=0;k<6;k++)
            tau_task[i] += J.data[k][i] * F_task[k];

    /* Add gravity compensation */
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec) != 0) return -5;

    for (int i=0;i<n;i++)
        tau[i] = tau_task[i] + g_vec[i];

    return 0;
}

/* ===== Adaptive Control (Slotine & Li 1987) [L8 Advanced Topic] =====
 * For trajectory tracking with parametric uncertainty.
 *
 * Sliding variable: s = e_dot + Lambda*e = q_dot - q_dot_r
 * where q_dot_r = q_dot_des - Lambda*e (reference velocity)
 *
 * Control law: tau = Y(q,q_dot,q_dot_r,q_ddot_r)*theta_hat - Kd*s
 * where Y is the regressor matrix (linear in parameters theta).
 *
 * Adaptation law: d(theta_hat)/dt = -Gamma * Y^T * s
 *
 * Theorem (Slotine & Li 1987):
 *   The adaptive controller guarantees global asymptotic tracking
 *   (q -> q_des, q_dot -> q_dot_des) for any bounded trajectory.
 *   Proof: Lyapunov function V = 0.5*s^T*M*s + 0.5*theta_tilde^T*Gamma^{-1}*theta_tilde
 *
 * Simplified implementation: uses approximate regressor based on
 * known dynamic structure with estimated parameters. */
int control_adaptive_slotine_li(const RobotArm *robot,
                                const double q[12], const double q_dot[12],
                                const double q_des[12], const double q_dot_des[12],
                                const double q_ddot_des[12],
                                double theta_hat[30], double tau[12]) {
    if (!robot || !q || !q_dot || !q_des || !theta_hat || !tau) return -5;
    int n = robot->n_joints;

    /* Lambda gain for sliding surface */
    double Lambda[12];
    for (int i=0;i<n;i++) Lambda[i] = 20.0; /* typical value */

    /* Compute reference velocity and acceleration */
    double q_dot_r[12], q_ddot_r[12];
    for (int i=0;i<n;i++) {
        double e = q_des[i] - q[i];
        q_dot_r[i] = q_dot_des[i] + Lambda[i]*e;
        double e_dot = q_dot_des[i] - q_dot[i];
        q_ddot_r[i] = q_ddot_des[i] + Lambda[i]*e_dot;
    }

    /* Sliding variable s = q_dot - q_dot_r = -(e_dot + Lambda*e) */
    double s[12];
    for (int i=0;i<n;i++) s[i] = q_dot[i] - q_dot_r[i];

    /* Approximate regressor Y: for each joint i, extract known dynamic
     * structure and form Y_i * theta_hat_i.
     * Simplification: use the computed torque structure as regressor.
     * theta encodes: mass, com_x, com_y, com_z, I_xx, I_yy, I_zz, I_xy, I_xz, I_yz per link. */
    (void)n; /* parameters per link = n*10; unused in simplified regressor */

    /* Build Y*theta_hat = M_hat*q_ddot_r + c_hat + g_hat */
    /* For simplicity, use nominal model with estimated mass as parameter */
    double Y_theta[12]={0};
    for (int i=0;i<n;i++) {
        /* theta_hat[i] = estimated mass of link i */
        double m_hat = theta_hat[i];
        if (m_hat < 0.01) m_hat = 0.01; /* avoid zero mass */
        /* Simple regressor: Y_i = [q_ddot_r_i, 1] * [m_i*L_i^2/3, m_i*g*L_i/2] */
        Y_theta[i] = m_hat * q_ddot_r[i]; /* inertial term */
    }

    /* Kd * s term */
    double Kd_s[12];
    for (int i=0;i<n;i++) Kd_s[i] = 100.0 * s[i]; /* Kd = 100 */

    /* Control law: tau = Y*theta_hat - Kd*s */
    for (int i=0;i<n;i++) tau[i] = Y_theta[i] - Kd_s[i];

    /* Adaptation: d(theta_hat)/dt = -Gamma * Y^T * s */
    /* Simplified: update mass estimate */
    double Gamma = 0.1; /* adaptation gain */
    for (int i=0;i<n;i++) {
        double Y_i = q_ddot_r[i]; /* derivative of Y_theta w.r.t. m_hat */
        theta_hat[i] -= Gamma * Y_i * s[i];
        if (theta_hat[i] < 0.01) theta_hat[i] = 0.01;
    }

    return 0;
}

/* ===== Operational Space Control (Khatib 1987) [L8 Advanced Topic] =====
 * Task-space dynamics: Lambda(x)*x_ddot + mu(x,x_dot) + p(x) = F
 * where Lambda = (J*M^{-1}*J^T)^{-1} is the task-space inertia matrix.
 *
 * Control: F = Lambda(x)*(x_ddot_des + Kv*e_dot + Kp*e) + mu + p
 *         tau = J^T * F + (I - J^T*J_bar^T) * tau_null
 *
 * The null-space projector allows secondary tasks (e.g., joint limit avoidance)
 * without affecting the primary end-effector task.
 *
 * This enables unified motion/force control in operational space. */
int control_operational_space(const RobotArm *robot,
                              const double q[12], const double q_dot[12],
                              const RobotPose *x_des,
                              double tau[12]) {
    if (!robot || !q || !q_dot || !x_des || !tau) return -5;
    int n = robot->n_joints;

    /* Current end-effector pose */
    RobotPose x_cur;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (forward_kinematics(&rw, &x_cur) != 0) return -5;

    /* Position error */
    double e_p[3] = {
        x_des->position.x - x_cur.position.x,
        x_des->position.y - x_cur.position.y,
        x_des->position.z - x_cur.position.z
    };

    /* Orientation error via quaternion */
    Quaternion qe = quat_multiply(x_des->orientation,
                                   quat_conjugate(x_cur.orientation));
    double e_o[3] = {2.0*qe.x, 2.0*qe.y, 2.0*qe.z}; /* approx for small errors */

    /* Task-space error */
    double e_x[6] = {e_o[0], e_o[1], e_o[2], e_p[0], e_p[1], e_p[2]};

    /* Task-space control force: F = Kp*e (simplified PD) */
    double F_x[6];
    double Kp_task = 500.0;
    for (int i=0;i<6;i++) F_x[i] = Kp_task * e_x[i];

    /* Compute Jacobian and map to joint torques */
    Jacobian J;
    if (compute_jacobian(&rw, &J) != 0) return -5;

    /* tau = J^T * F */
    double tau_task[12]={0};
    for (int i=0;i<n;i++)
        for (int k=0;k<6;k++)
            tau_task[i] += J.data[k][i] * F_x[k];

    /* Add gravity compensation */
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec) != 0) return -5;

    for (int i=0;i<n;i++)
        tau[i] = tau_task[i] + g_vec[i];

    return 0;
}

/* ===== Joint-Space PID Control for all joints =====
 * Convenience wrapper applying independent PID to each joint. */
int control_joint_pid(const RobotArm *robot,
                      const double q_des[12], const double q_dot_des[12],
                      PIDState pid[12], double dt, double tau[12]) {
    (void)q_dot_des;
    if (!robot || !q_des || !pid || !tau) return -5;
    int n = robot->n_joints;
    for (int i=0;i<n;i++)
        tau[i] = pid_update(&pid[i], q_des[i], robot->joints[i].q, dt);
    return 0;
}

/* ===== Initialize PID Array ===== */
void control_init_pid_array(PIDState pid[12], int n,
                            double kp, double ki, double kd,
                            double out_min, double out_max) {
    for (int i=0;i<n;i++)
        pid_init(&pid[i], kp, ki, kd, out_min, out_max);
}

/* ===== Torque Saturation =====
 * Clamp each joint torque to [-tau_max, tau_max]. */
void control_saturate_torque(double tau[12], int n, double tau_max) {
    for (int i=0;i<n;i++) {
        if (tau[i] > tau_max) tau[i] = tau_max;
        if (tau[i] < -tau_max) tau[i] = -tau_max;
    }
}

/* ===== Gravity Compensation Only =====
 * tau = g(q) — zero-gravity mode, useful for lead-through teaching. */
int control_gravity_compensation(const RobotArm *robot,
                                  const double q[12], double tau[12]) {
    if (!robot || !q || !tau) return -5;
    return rnea_gravity_vector(robot, q, tau);
}
