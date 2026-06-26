# Knowledge Graph — mini-robotics-manipulation

## L1 · Definitions (Complete)
| # | Concept | C Implementation | Header |
|---|---------|-----------------|--------|
| 1 | DH Parameters |  struct | robot_types.h |
| 2 | Joint Types |  enum (revolute/prismatic/fixed) | robot_types.h |
| 3 | Robot Joint |  struct | robot_types.h |
| 4 | Robot Link |  struct with inertial params | robot_types.h |
| 5 | Serial Robot Arm |  struct | robot_types.h |
| 6 | End-Effector Pose |  struct (position+quaternion) | robot_types.h |
| 7 | Jacobian Matrix |  struct (6xn geometric) | robot_types.h |
| 8 | Mass Matrix |  struct (SPD, nxn) | robot_types.h |
| 9 | Coriolis Vector |  struct | robot_types.h |
| 10 | Gravity Vector |  struct | robot_types.h |
| 11 | Friction Model |  (viscous+Coulomb) | robot_types.h |
| 12 | PID Controller |  with anti-windup | robot_types.h |
| 13 | Impedance Params |  (K,D,M) | robot_types.h |
| 14 | Trajectory Waypoint |  struct | robot_types.h |

## L2 · Core Concepts (Complete)
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Forward Kinematics (FK) |  — unique solution | robot_kinematics.c |
| 2 | Inverse Kinematics (IK) |  with DLS | robot_kinematics.c |
| 3 | Kinematic Redundancy | Pseudo-inverse via  | robot_kinematics.c |
| 4 | Feedback Control | PID, PD+gravity, computed torque | robot_control.c |
| 5 | Compliance | Impedance & admittance control | robot_control.c, robot_force_control.c |
| 6 | Dynamic Modeling | RNEA inverse dynamics | robot_dynamics.c |
| 7 | Trajectory Planning | Polynomial, LSPB, cycloidal | robot_trajectory.c |
| 8 | Singularity | Condition number, manipulability | robot_kinematics.c |
| 9 | Passivity | Energy-based control (PD+gravity) | robot_control.c, robot_dynamics.c |

## L3 · Mathematical Structures (Complete)
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | SO(3) — Rotation Group |  + conversion functions | robot_math.c |
| 2 | SE(3) — Rigid Motions |  homogeneous transforms | robot_math.c |
| 3 | so(3) — Lie Algebra |  — skew-symmetric matrices | robot_math.c |
| 4 | Quaternions (S^3) | Full quaternion algebra + SLERP | robot_math.c |
| 5 | Euler Angles (ZYX) |  + conversions | robot_math.c |
| 6 | Axis-Angle | Rodrigues formula | robot_math.c |
| 7 | Christoffel Symbols | Implicit in c(q,q_dot) computation | robot_dynamics.c |

## L4 · Fundamental Laws (Complete)
| # | Theorem/Law | Verification |
|---|------------|-------------|
| 1 | Newton-Euler Equations | RNEA forward/backward recursion | robot_dynamics.c |
| 2 | Lagrange-d'Alembert |  = T - P | robot_dynamics.c |
| 3 | Energy Conservation | Kinetic + potential energy computation | robot_dynamics.c |
| 4 | Lyapunov Stability (Takegaki-Arimoto 1981) | PD+gravity global asymptotic stability | robot_control.c |
| 5 | Passivity of Robot Dynamics |  (M_dot - 2C skew-symmetric) | robot_dynamics.c |
| 6 | SPD of Mass Matrix |  via Cholesky | robot_dynamics.c |

## L5 · Computational Methods (Complete)
| # | Method | Implementation |
|---|--------|---------------|
| 1 | DH Forward Recursion |  O(n) | robot_kinematics.c |
| 2 | Newton-Raphson IK |  with DLS regularization | robot_kinematics.c |
| 3 | Damped Least Squares (DLS) | lambda regularization for singularities | robot_kinematics.c |
| 4 | Pseudo-Inverse Jacobian |  via Gaussian elimination | robot_kinematics.c |
| 5 | Recursive Newton-Euler (RNEA) | Forward/backward recursion O(n) | robot_dynamics.c |
| 6 | Cholesky Decomposition |  for SPD systems | robot_math.c |
| 7 | Gaussian Elimination |  with partial pivoting | robot_math.c |
| 8 | Cubic/Quintic Splines | ,  | robot_trajectory.c |
| 9 | LSPB Trapezoidal |  with accel-cruise-decel | robot_trajectory.c |
| 10 | Forward Dynamics |  via Cholesky M^{-1} | robot_dynamics.c |
| 11 | RK4 Integration |  for ODE simulation | robot_dynamics.c |

## L6 · Canonical Systems (Complete)
| # | System | Implementation |
|---|--------|---------------|
| 1 | 2-DOF Planar Arm |  + analytical IK | robot_kinematics.c |
| 2 | 3-DOF Anthropomorphic |  + 4-solution IK | robot_kinematics.c |
| 3 | 6-DOF Industrial (PUMA-like) |  | robot_kinematics.c |
| 4 | Point-to-Point Motion | Multiple trajectory types | robot_trajectory.c |
| 5 | Via-Point Trajectory |  C2 quintic spline | robot_trajectory.c |

## L7 · Applications (Partial+ — 4 applications)
| # | Application | Implementation |
|---|------------|---------------|
| 1 | Peg-in-Hole Insertion |  state machine | robot_force_control.c |
| 2 | Surface Following |  with force estimation | robot_force_control.c |
| 3 | Assembly Compliance |  for task-space stiffness | robot_force_control.c |
| 4 | Environmental Stiffness Estimation |  via regression | robot_force_control.c |
| 5 | Collision Detection | ,  | robot_motion_planning.c |
| 6 | Reachability Analysis |  with multi-start IK | robot_motion_planning.c |

## L8 · Advanced Topics (Partial+ — 6 topics)
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Impedance Control (Hogan 1985) |  | robot_control.c |
| 2 | Admittance Control |  | robot_force_control.c |
| 3 | Hybrid Force/Position (Raibert-Craig 1981) |  | robot_control.c |
| 4 | Adaptive Control (Slotine-Li 1987) |  with regressor | robot_control.c |
| 5 | Operational Space (Khatib 1987) |  | robot_control.c |
| 6 | Artificial Potential Fields (Khatib 1986) |  | robot_motion_planning.c |
| 7 | Minimum-Jerk (Flash-Hogan 1985) |  | robot_trajectory.c |
| 8 | RRT Path Planning |  simplified single-query planner | robot_motion_planning.c |

## L9 · Research Frontiers (Partial — documented)
| # | Topic | Status |
|---|-------|--------|
| 1 | Soft Robotics | Documented in course-alignment.md |
| 2 | Learning-Based Manipulation | Documented in course-alignment.md |
| 3 | Human-Robot Collaboration | Documented in course-alignment.md |
