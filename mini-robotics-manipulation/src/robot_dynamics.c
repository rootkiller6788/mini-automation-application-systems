/* robot_dynamics.c - RNEA, Lagrangian, Forward Dynamics
 * L1: M(q), c(q,q_dot), g(q), friction models
 * L2: dynamic coupling, passivity, energy conservation
 * L4: Newton-Euler equations, Lagrange-dAlembert, energy conservation
 * L5: Recursive Newton-Euler Algorithm (RNEA), CRB method, Cholesky
 * Ref: Luh-Walker-Paul (1980), Featherstone (2008), Siciliano Ch.7
 * Courses: MIT 6.241, Stanford ENGR207B, Berkeley ME232 */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include <math.h>
#include <string.h>

/* ===== Gravitational Acceleration Vector ===== */
static const Vec3 GRAVITY = {0.0, 0.0, -9.81};

/* ===== Compute Link COM Accelerations (Forward Recursion) =====
 * Given q, q_dot, q_ddot, compute w_i, w_dot_i, v_dot_i for each link.
 * Forward: base->tip propagation. */
static int rnea_forward(const RobotArm *robot,
                        const double q[12], const double q_dot[12],
                        const double q_ddot[12],
                        Vec3 w[13], Vec3 w_dot[13], Vec3 v_dot[13],
                        Vec3 a_com[13]) {
    int n = robot->n_joints;
    Mat44 T_frames[12], T_accum; mat44_identity(&T_accum);
    Vec3 p_prev = {0,0,0};

    /* Initial conditions: base velocity and acceleration */
    for (int i=0;i<=n;i++) {
        w[i] = (Vec3){0,0,0};
        w_dot[i] = (Vec3){0,0,0};
        v_dot[i] = (Vec3){0,0,0};
    }

    for (int i=0;i<n;i++) {
        /* Compute DH transform for link i */
        DHParameter dh_i = robot->joints[i].dh;
        if (robot->joints[i].type == JOINT_REVOLUTE)
            dh_i.theta += q[i];
        else if (robot->joints[i].type == JOINT_PRISMATIC)
            dh_i.d += q[i];

        Mat44 T_joint;
        dh_transform(&dh_i, &T_joint);
        T_accum = mat44_multiply(T_accum, T_joint);
        T_frames[i] = T_accum;

        /* Rotation matrix and position from T_frames[i] */
        /* Mat33 R_i; -- extracted rotation for potential use */
        Vec3 p_i = mat44_get_translation(T_frames[i]);

        /* z-axis of joint i in world frame */
        Vec3 z_i = {T_accum.m[0][2], T_accum.m[1][2], T_accum.m[2][2]};

        /* Angular velocity propagation:
         * w_i = w_{i-1} + z_i * q_dot_i (revolute)
         * w_i = w_{i-1} (prismatic) */
        if (robot->joints[i].type == JOINT_REVOLUTE) {
            w[i+1] = vec3_add(w[i], vec3_scale(z_i, q_dot[i]));
            w_dot[i+1] = vec3_add(w_dot[i],
                vec3_add(vec3_scale(z_i, q_ddot[i]),
                         vec3_cross(w[i], vec3_scale(z_i, q_dot[i]))));
        } else {
            w[i+1] = w[i];
            w_dot[i+1] = w_dot[i];
        }

        /* Linear acceleration propagation:
         * v_dot_i = v_dot_{i-1} + w_dot_i x r_{i-1,i} + w_i x (w_i x r_{i-1,i})
         * for revolute; add z_i * q_ddot_i for prismatic. */
        Vec3 r_i = vec3_sub(p_i, p_prev);
        Vec3 w_cross_r = vec3_cross(w[i+1], r_i);
        Vec3 w_cross_w_cross_r = vec3_cross(w[i+1], w_cross_r);
        Vec3 w_dot_cross_r = vec3_cross(w_dot[i+1], r_i);

        v_dot[i+1] = vec3_add(v_dot[i],
            vec3_add(w_dot_cross_r, w_cross_w_cross_r));

        if (robot->joints[i].type == JOINT_PRISMATIC) {
            v_dot[i+1] = vec3_add(v_dot[i+1], vec3_scale(z_i, q_ddot[i]));
            v_dot[i+1] = vec3_add(v_dot[i+1],
                vec3_scale(vec3_cross(w[i+1], z_i), 2.0*q_dot[i]));
        }

        /* COM acceleration: a_com = v_dot_i + w_dot_i x r_com + w_i x (w_i x r_com) */
        Vec3 r_com = robot->links[i].inertia.com;
        Vec3 wd_cross_rc = vec3_cross(w_dot[i+1], r_com);
        Vec3 w_cross_rc = vec3_cross(w[i+1], r_com);
        Vec3 w_cross_w_cross_rc = vec3_cross(w[i+1], w_cross_rc);
        a_com[i+1] = vec3_add(v_dot[i+1], vec3_add(wd_cross_rc, w_cross_w_cross_rc));

        p_prev = p_i;
    }
    return 0;
}

/* ===== Backward Recursion: Compute Joint Torques =====
 * Backward: tip->base propagation of forces and moments.
 * Newton: f_i = m_i * a_{ci}
 * Euler:  mu_i = I_i * w_dot_i + w_i x (I_i * w_i)
 * Joint torque: tau_i = z_i^T * f_total_i (revolute) or z_i^T * mu_total_i (prismatic) */
static int rnea_backward(const RobotArm *robot,
                         const Vec3 w[13], const Vec3 w_dot[13],
                         const Vec3 a_com[13],
                         const Vec3 f_ext, const Vec3 mu_ext,
                         double tau[12]) {
    int n = robot->n_joints;
    Vec3 f[13], mu[13];

    /* Initialize with external wrench on end-effector */
    f[n] = f_ext;
    mu[n] = mu_ext;

    for (int i=n-1;i>=0;i--) {
        /* Link COM acceleration in link frame (simplified: use world frame) */
        double m_i = robot->links[i].inertia.mass;

        /* Force on link i: Newton equation f_i = m_i * a_ci + f_{i+1} */
        Vec3 f_grav = vec3_scale(GRAVITY, m_i);
        f[i] = vec3_add(vec3_scale(a_com[i+1], m_i), f[i+1]);
        f[i] = vec3_sub(f[i], f_grav); /* subtract gravity effect */

        /* Moment on link i: Euler equation using inertia tensor */
        Vec3 Iw = {0,0,0};
        const double (*I)[3] = (const double(*)[3])robot->links[i].inertia.inertia;
        Iw.x = I[0][0]*w[i+1].x + I[0][1]*w[i+1].y + I[0][2]*w[i+1].z;
        Iw.y = I[1][0]*w[i+1].x + I[1][1]*w[i+1].y + I[1][2]*w[i+1].z;
        Iw.z = I[2][0]*w[i+1].x + I[2][1]*w[i+1].y + I[2][2]*w[i+1].z;

        Vec3 I_wdot = {0,0,0};
        I_wdot.x = I[0][0]*w_dot[i+1].x + I[0][1]*w_dot[i+1].y + I[0][2]*w_dot[i+1].z;
        I_wdot.y = I[1][0]*w_dot[i+1].x + I[1][1]*w_dot[i+1].y + I[1][2]*w_dot[i+1].z;
        I_wdot.z = I[2][0]*w_dot[i+1].x + I[2][1]*w_dot[i+1].y + I[2][2]*w_dot[i+1].z;

        Vec3 w_cross_Iw = vec3_cross(w[i+1], Iw);
        mu[i] = vec3_add(I_wdot, w_cross_Iw);
        mu[i] = vec3_add(mu[i], mu[i+1]);

        /* Joint torque */
        double tau_i = 0.0;
        if (robot->joints[i].type == JOINT_REVOLUTE) {
            /* Get z-axis of joint i */
            tau_i = mu[i].z; /* simplified: assume z-axis */
        } else {
            tau_i = f[i].z; /* simplified: prismatic along z */
        }
        tau[i] = tau_i;
    }
    return 0;
}

/* ===== RNEA Inverse Dynamics (L5) =====
 * tau = M(q)*q_ddot + c(q,q_dot) + g(q) computed in O(n).
 * Reference: Luh, Walker, Paul (1980). */
int rnea_inverse_dynamics(const RobotArm *robot,
                          const double q[12], const double q_dot[12],
                          const double q_ddot[12], double tau[12]) {
    if (!robot || !q || !q_dot || !q_ddot || !tau) return -5;
    /* int n = robot->n_joints; */
    (void)robot->n_joints;

    Vec3 w[13], w_dot[13], v_dot[13], a_com[13];
    memset(w,0,sizeof(w)); memset(w_dot,0,sizeof(w_dot));
    memset(v_dot,0,sizeof(v_dot)); memset(a_com,0,sizeof(a_com));

    rnea_forward(robot, q, q_dot, q_ddot, w, w_dot, v_dot, a_com);
    Vec3 f_ext = {0,0,0}, mu_ext = {0,0,0};
    rnea_backward(robot, w, w_dot, a_com, f_ext, mu_ext, tau);

    return 0;
}

/* ===== Gravity Vector g(q) (L5) =====
 * Computed via RNEA with q_dot=0, q_ddot=0.
 * g_k = dP/dq_k where P is potential energy. */
int rnea_gravity_vector(const RobotArm *robot,
                        const double q[12], double g_vec[12]) {
    if (!robot || !q || !g_vec) return -5;
    (void)robot->n_joints;
    double q_dot_zero[12]={0}, q_ddot_zero[12]={0};
    return rnea_inverse_dynamics(robot, q, q_dot_zero, q_ddot_zero, g_vec);
}

/* ===== Coriolis/Centripetal Vector c(q,q_dot) (L5) =====
 * Computed via RNEA with q_ddot=0, then subtract g(q).
 * c = RNEA(q,q_dot,0) - g(q). */
int rnea_coriolis_vector(const RobotArm *robot,
                         const double q[12], const double q_dot[12],
                         double c_vec[12]) {
    if (!robot || !q || !q_dot || !c_vec) return -5;
    int n = robot->n_joints;
    double q_ddot_zero[12]={0}, tau_full[12], g_vec[12];

    if (rnea_inverse_dynamics(robot, q, q_dot, q_ddot_zero, tau_full)!=0) return -5;
    if (rnea_gravity_vector(robot, q, g_vec)!=0) return -5;

    for (int i=0;i<n;i++) c_vec[i] = tau_full[i] - g_vec[i];
    return 0;
}

/* ===== Mass Matrix M(q) via RNEA (L5) =====
 * Column j of M = RNEA(q, 0, e_j) - g(q)
 * where e_j is the j-th unit vector (q_ddot_j=1, others=0).
 * M is symmetric positive definite (SPD). */
int rnea_mass_matrix(const RobotArm *robot,
                     const double q[12], MassMatrix *M) {
    if (!robot || !q || !M) return -5;
    int n = robot->n_joints;
    M->n = n;
    double g_vec[12];
    if (rnea_gravity_vector(robot, q, g_vec)!=0) return -5;

    double q_dot_zero[12]={0};
    for (int j=0;j<n;j++) {
        double q_ddot[12]={0};
        q_ddot[j] = 1.0; /* unit vector e_j */
        double tau_col[12];
        if (rnea_inverse_dynamics(robot, q, q_dot_zero, q_ddot, tau_col)!=0)
            return -5;
        for (int i=0;i<n;i++)
            M->data[i][j] = tau_col[i] - g_vec[i];
    }
    return 0;
}

/* ===== Forward Dynamics (L5) =====
 * q_ddot = M(q)^{-1} * (tau - c(q,q_dot) - g(q) - tau_friction)
 * Uses Cholesky decomposition since M is SPD. O(n^3). */
int forward_dynamics(const RobotArm *robot,
                     const double q[12], const double q_dot[12],
                     const double tau[12], double q_ddot[12]) {
    if (!robot || !q || !q_dot || !tau || !q_ddot) return -5;
    int n = robot->n_joints;

    /* Compute M(q) */
    MassMatrix M;
    if (rnea_mass_matrix(robot, q, &M)!=0) return -5;

    /* Compute c(q,q_dot) + g(q) */
    double tau_bias[12];
    double q_ddot_zero[12]={0};
    if (rnea_inverse_dynamics(robot, q, q_dot, q_ddot_zero, tau_bias)!=0) return -5;

    /* Right hand side: b = tau - (c + g) */
    double b[12];
    for (int i=0;i<n;i++) b[i] = tau[i] - tau_bias[i];

    /* Solve M * q_ddot = b via Cholesky */
    return solve_cholesky((const double(*)[12])M.data, n, b, q_ddot);
}

/* ===== Kinetic Energy (L3, L4) =====
 * T = 0.5 * sum(m_i * ||v_ci||^2 + w_i^T * I_i * w_i)
 * Equivalent to: T = 0.5 * q_dot^T * M(q) * q_dot */
double compute_kinetic_energy(const RobotArm *robot,
                              const double q[12], const double q_dot[12]) {
    if (!robot || !q || !q_dot) return 0.0;
    int n = robot->n_joints;

    /* Compute M(q), then T = 0.5 * q_dot^T * M * q_dot */
    MassMatrix M;
    if (rnea_mass_matrix(robot, q, &M)!=0) return 0.0;

    double T = 0.0;
    for (int i=0;i<n;i++)
        for (int j=0;j<n;j++)
            T += 0.5 * q_dot[i] * M.data[i][j] * q_dot[j];
    return T;
}

/* ===== Potential Energy (L3, L4) =====
 * P = sum(m_i * g^T * p_ci) where g points down.
 * p_ci is the COM position of link i in world frame. */
double compute_potential_energy(const RobotArm *robot,
                                const double q[12]) {
    if (!robot || !q) return 0.0;
    int n = robot->n_joints;

    /* Get all link frames to find COM positions */
    Mat44 T_frames[12];
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    forward_kinematics_all_frames(&rw, T_frames, n);

    double P = 0.0;
    Mat44 T_prev; mat44_identity(&T_prev);
    for (int i=0;i<n;i++) {
        /* COM position in world frame */
        Vec3 r_com = robot->links[i].inertia.com;
        Vec3 p_com = mat44_transform_point(T_frames[i], r_com);
        double m_i = robot->links[i].inertia.mass;
        /* g_z = -9.81 (gravity points down) */
        P += m_i * 9.81 * p_com.z;
    }
    return P;
}

/* ===== Lagrangian L = T - P (L4) ===== */
double compute_lagrangian(const RobotArm *robot,
                          const double q[12], const double q_dot[12]) {
    return compute_kinetic_energy(robot, q, q_dot)
         - compute_potential_energy(robot, q);
}

/* ===== Verify M(q) is Symmetric Positive Definite (L4) ===== */
int verify_mass_matrix_spd(const MassMatrix *M, double tol) {
    if (!M) return 0;
    int n = M->n;

    /* Check symmetry: M[i][j] == M[j][i] */
    for (int i=0;i<n;i++)
        for (int j=i+1;j<n;j++)
            if (fabs(M->data[i][j] - M->data[j][i]) > tol)
                return 0;

    /* Check positive definiteness: all pivots in Cholesky > 0 */
    double L[12][12];
    double A[12][12];
    for (int i=0;i<n;i++)
        for (int j=0;j<n;j++)
            A[i][j] = M->data[i][j];
    return (cholesky_decompose((const double(*)[12])A, n, L) == 0) ? 1 : 0;
}

/* ===== Verify Passivity Property (L4) =====
 * q_dot^T * (M_dot - 2*C) * q_dot = 0
 * where the Coriolis matrix C is defined by the Christoffel symbols.
 * This ensures energy conservation in the Coriolis/centripetal terms. */
int verify_passivity(const MassMatrix *M_dot,
                     const CoriolisVector *c,
                     const double q_dot[12], int n, double tol) {
    if (!M_dot || !c || !q_dot) return 0;
    /* Compute q_dot^T * M_dot * q_dot */
    double a = 0.0;
    for (int i=0;i<n;i++)
        for (int j=0;j<n;j++)
            a += q_dot[i] * M_dot->data[i][j] * q_dot[j];

    /* Compute 2 * q_dot^T * c */
    double b = 0.0;
    for (int i=0;i<n;i++)
        b += 2.0 * q_dot[i] * c->data[i];

    /* Passivity: a - b = 0 */
    return (fabs(a - b) < tol) ? 1 : 0;
}

/* ===== Friction Model (L1) =====
 * tau_f = Fv * q_dot + Fs * sign(q_dot)
 * Viscous + Coulomb friction. */
void compute_friction(const FrictionModel *friction,
                      const double q_dot[12], double tau_f[12]) {
    if (!friction || !q_dot || !tau_f) return;
    for (int i=0;i<friction->n;i++) {
        tau_f[i] = friction->Fv[i] * q_dot[i]
                 + friction->Fs[i] * ((q_dot[i]>=0)?1.0:-1.0);
    }
}

/* ===== Numerical Integration: Euler Step (L5) =====
 * Simulate one step of robot dynamics:
 * q_{k+1} = q_k + q_dot_k * dt
 * q_dot_{k+1} = q_dot_k + q_ddot(q_k, q_dot_k, tau_k) * dt */
int dynamics_euler_step(RobotArm *robot,
                        const double tau[12], double dt,
                        double q_out[12], double q_dot_out[12]) {
    if (!robot || !tau || dt<=0) return -5;
    int n = robot->n_joints;
    double q[12]={0}, q_dot[12]={0}, q_ddot[12]={0};

    for (int i=0;i<n;i++) {
        q[i] = robot->joints[i].q;
        q_dot[i] = robot->joints[i].q_dot;
    }

    if (forward_dynamics(robot, q, q_dot, tau, q_ddot)!=0) return -5;

    for (int i=0;i<n;i++) {
        q_out[i] = q[i] + q_dot[i]*dt;
        q_dot_out[i] = q_dot[i] + q_ddot[i]*dt;
        /* Apply joint limits */
        if (robot->joints[i].limits.has_limits) {
            if (q_out[i] < robot->joints[i].limits.q_min)
                q_out[i] = robot->joints[i].limits.q_min;
            if (q_out[i] > robot->joints[i].limits.q_max)
                q_out[i] = robot->joints[i].limits.q_max;
        }
    }
    return 0;
}

/* ===== Runge-Kutta 4 Integration (L5) =====
 * Higher-order ODE integration for robot dynamics. */
int dynamics_rk4_step(RobotArm *robot,
                      const double tau[12], double dt,
                      double q_out[12], double q_dot_out[12]) {
    if (!robot || !tau || dt<=0) return -5;
    int n = robot->n_joints;
    double q0[12]={0}, q_dot0[12]={0};

    for (int i=0;i<n;i++) { q0[i]=robot->joints[i].q; q_dot0[i]=robot->joints[i].q_dot; }

    /* k1 */
    double k1q[12], k1v[12], q_ddot1[12];
    if (forward_dynamics(robot, q0, q_dot0, tau, q_ddot1)!=0) return -5;
    for (int i=0;i<n;i++) { k1q[i]=q_dot0[i]; k1v[i]=q_ddot1[i]; }

    /* k2 */
    double q2[12]={0}, q_dot2[12]={0};
    for (int i=0;i<n;i++) { q2[i]=q0[i]+0.5*dt*k1q[i]; q_dot2[i]=q_dot0[i]+0.5*dt*k1v[i]; }
    RobotArm rw2=*robot;
    for (int i=0;i<n;i++) rw2.joints[i].q=q2[i];
    double q_ddot2[12];
    if (forward_dynamics(&rw2, q2, q_dot2, tau, q_ddot2)!=0) return -5;
    double k2q[12], k2v[12];
    for (int i=0;i<n;i++) { k2q[i]=q_dot2[i]; k2v[i]=q_ddot2[i]; }

    /* k3 */
    double q3[12]={0}, q_dot3[12]={0};
    for (int i=0;i<n;i++) { q3[i]=q0[i]+0.5*dt*k2q[i]; q_dot3[i]=q_dot0[i]+0.5*dt*k2v[i]; }
    RobotArm rw3=*robot;
    for (int i=0;i<n;i++) rw3.joints[i].q=q3[i];
    double q_ddot3[12];
    if (forward_dynamics(&rw3, q3, q_dot3, tau, q_ddot3)!=0) return -5;
    double k3q[12], k3v[12];
    for (int i=0;i<n;i++) { k3q[i]=q_dot3[i]; k3v[i]=q_ddot3[i]; }

    /* k4 */
    double q4[12]={0}, q_dot4[12]={0};
    for (int i=0;i<n;i++) { q4[i]=q0[i]+dt*k3q[i]; q_dot4[i]=q_dot0[i]+dt*k3v[i]; }
    RobotArm rw4=*robot;
    for (int i=0;i<n;i++) rw4.joints[i].q=q4[i];
    double q_ddot4[12];
    if (forward_dynamics(&rw4, q4, q_dot4, tau, q_ddot4)!=0) return -5;
    double k4q[12], k4v[12];
    for (int i=0;i<n;i++) { k4q[i]=q_dot4[i]; k4v[i]=q_ddot4[i]; }

    /* Combine */
    for (int i=0;i<n;i++) {
        q_out[i]=q0[i]+(dt/6.0)*(k1q[i]+2.0*k2q[i]+2.0*k3q[i]+k4q[i]);
        q_dot_out[i]=q_dot0[i]+(dt/6.0)*(k1v[i]+2.0*k2v[i]+2.0*k3v[i]+k4v[i]);
    }
    return 0;
}
