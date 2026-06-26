# Course Dependency Tree - mini-robotics-manipulation

## Prerequisites
- Linear Algebra (SVD, Cholesky)
- Calculus (ODEs, optimization)
- Classical Control (PID, root locus)
- Rigid Body Mechanics (Newton-Euler, Lagrangian)

## Internal Dependencies
- robot_math.c (Level 0): No dependencies
- robot_kinematics.c (Level 1): -> robot_math.c
- robot_trajectory.c (Level 1): -> robot_types.h only
- robot_dynamics.c (Level 2): -> kinematics + math
- robot_control.c (Level 3): -> kinematics + dynamics + math
- robot_force_control.c (Level 3): -> kinematics + math
- robot_motion_planning.c (Level 4): -> kinematics + trajectory + math

## External
- Standard C library only
- No external dependencies
