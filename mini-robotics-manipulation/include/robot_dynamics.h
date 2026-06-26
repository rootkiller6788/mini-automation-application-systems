#ifndef ROBOT_DYNAMICS_H
#define ROBOT_DYNAMICS_H
#include "robot_types.h"
/*
 * Robot Dynamics: Newton-Euler, Lagrangian, forward/inverse dynamics
 * L1: mass matrix M(q), Coriolis c(q,q_dot), gravity g(q), friction
 * L2: dynamic coupling, passivity, energy conservation
 * L3: configuration manifold, Christoffel symbols
 * L4: Newton-Euler equations, Lagrange-dAlembert principle
 * L5: Recursive Newton-Euler Algorithm (RNEA), CRB method
 * Ref: Luh-Walker-Paul (1980), Featherstone (2008), Siciliano Ch.7
 * Courses: MIT 6.241, Stanford ENGR207B, Berkeley ME232
 */

/* RNEA inverse dynamics: tau = M(q)*q_ddot + c(q,q_dot) + g(q). O(n) */
int rnea_inverse_dynamics(const RobotArm *robot,
                          const double q[12], const double q_dot[12],
                          const double q_ddot[12], double tau[12]);

/* Gravity vector g(q) via RNEA (q_dot=0, q_ddot=0) */
int rnea_gravity_vector(const RobotArm *robot,
                        const double q[12], double g_vec[12]);

/* Coriolis/centripetal c(q,q_dot) via RNEA (q_ddot=0) */
int rnea_coriolis_vector(const RobotArm *robot,
                         const double q[12], const double q_dot[12],
                         double c_vec[12]);

/* Mass matrix M(q) column-by-column via RNEA */
int rnea_mass_matrix(const RobotArm *robot,
                     const double q[12], MassMatrix *M);

/* Forward dynamics: q_ddot = M^{-1}*(tau - c - g). O(n^3) */
int forward_dynamics(const RobotArm *robot,
                     const double q[12], const double q_dot[12],
                     const double tau[12], double q_ddot[12]);

/* Lagrangian: L = T - P, total kinetic energy T */
double compute_kinetic_energy(const RobotArm *robot,
                              const double q[12], const double q_dot[12]);

/* Total potential energy P (gravitational) */
double compute_potential_energy(const RobotArm *robot,
                                const double q[12]);

/* Verify M(q) is symmetric positive definite. 1=SPD, 0=not */
int verify_mass_matrix_spd(const MassMatrix *M, double tol);

/* Verify passivity: q_dot^T*(M_dot - 2*C)*q_dot = 0 */
int verify_passivity(const MassMatrix *M_dot,
                     const CoriolisVector *c,
                     const double q_dot[12], int n, double tol);

/* Friction: tau_f = Fv*q_dot + Fs*sign(q_dot) */
void compute_friction(const FrictionModel *friction,
                      const double q_dot[12], double tau_f[12]);

#endif
