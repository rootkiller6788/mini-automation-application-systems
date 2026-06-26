# Course Tree — mini-autonomous-vehicle

## Prerequisites
mini-control-mathematics → mini-system-modeling → mini-time-domain-analysis → mini-state-space-theory → mini-pole-placement-observer → mini-kalman-estimation → mini-autonomous-vehicle

## Internal Dependency Graph
vehicle_model.h is the foundation (all modules depend on it).
path_planning.h adds graph/sampling for spatial reasoning.
path_tracking.h builds on path_planning for control.
state_estimation.h uses vehicle_model for filtering.
trajectory_optimization.h combines path_planning + vehicle_model.
collision_avoidance.h uses trajectory + path_planning for safety.

## Knowledge Dependencies
- Vehicle dynamics → Newton-Euler mechanics
- Kalman/estimation → Probability theory, linear systems
- A*/RRT → Graph theory, computational geometry
- MPC → Optimal control, convex optimization
- GJK/SAT → Computational geometry
- RSS → Formal methods, safety verification
