#ifndef ROBOT_KINEMATICS_H
#define ROBOT_KINEMATICS_H
#include "robot_types.h"
/*
 * Robot Kinematics: Forward, Inverse, Differential
 * L1: DH transform, FK, IK, Jacobian definitions
 * L2: chain rule, kinematic redundancy, singularities
 * L3: SE(3) Lie group, so(3) Lie algebra, twist coords
 * L4: kinematic chain closure, Jacobian rank deficiency
 * L5: DH recursion, Newton-Raphson IK, SVD pseudo-inverse
 * Ref: Denavit-Hartenberg (1955), Siciliano et al. (2010) Ch.2-3
 * Courses: Stanford ENGR105, MIT 6.302, ETH 151-0591
 */

/* DH transform: T = Rot_X(alpha)*Trans_X(a)*Rot_Z(theta)*Trans_Z(d) */
void dh_transform(const DHParameter *dh, Mat44 *T_out);

/* Forward kinematics: T_0n = T_01 * ... * T_{(n-1)n}. O(n) */
int forward_kinematics(const RobotArm *robot, RobotPose *pose);

/* Compute all link frames T_0i for i=1..n. O(n) */
int forward_kinematics_all_frames(const RobotArm *robot, Mat44 *T_frames, int n);

/* Numerical IK: Newton-Raphson with damped least squares (DLS).
 * q_{k+1} = q_k + alpha * J^T*(J*J^T + lambda^2*I)^{-1}*e
 * Theorem: DLS ensures convergence near singularities (Wampler 1986). */
int inverse_kinematics_nr(const RobotArm *robot, const RobotPose *target,
                          const double q_guess[12], double q_solution[12],
                          int max_iter, double tol, double lambda);

/* Analytical 2-DOF planar IK (closed-form). At most 2 solutions. O(1) */
int inverse_kinematics_2dof_planar(double L1, double L2, double x, double y,
                                   int elbow_up, double *q1, double *q2);

/* Analytical 3-DOF anthropomorphic IK. Up to 4 solutions. */
int inverse_kinematics_3dof_anthropomorphic(double L1, double L2, double L3,
                                            const Mat44 *T_des,
                                            double q_sol[4][3], int *n_sols);

/* Geometric Jacobian: [w;v] = J(q)*q_dot. Column method. O(n) */
int compute_jacobian(const RobotArm *robot, Jacobian *J);

/* Manipulability: mu = sqrt(det(J*J^T)). Yoshikawa (1985). */
double manipulability_measure(const Jacobian *J);

/* Condition number: kappa = sigma_max / sigma_min */
double jacobian_condition_number(const Jacobian *J);

/* Pseudo-inverse J^+ minimizing ||q_dot||_2 subject to v = J*q_dot */
int jacobian_pseudo_inverse(const Jacobian *J, Jacobian *J_pinv);

/* Singularity detection via condition number threshold */
int is_near_singularity(const Jacobian *J, double threshold);

/* Verify IK solution is within tolerance of target */
int verify_ik_solution(const RobotArm *robot, const double q[12],
                       const RobotPose *target, double tol);

/* Check joint limit compliance */
int check_joint_limits(const double q[12], int n, const JointLimits *limits);

/* Setup standard robot models */
void setup_2dof_planar_robot(RobotArm *robot, double L1, double L2);
void setup_3dof_anthropomorphic_robot(RobotArm *robot, double L1, double L2, double L3);
void setup_6dof_industrial_robot(RobotArm *robot);

#endif
