# mini-autonomous-vehicle

**Autonomous Vehicle Control Systems** — Application Layer (L7)

## Module Status: COMPLETE ✅

- L1-L6: Complete
- L7: Complete (vehicle dynamics, path planning, path tracking, state estimation, trajectory optimization, collision avoidance)
- L8: Partial (MPC tracking, RSS safety, backstepping control)
- L9: Partial (documented in course-tree)

---

## Line Count

| Category | Files | Lines |
|----------|-------|-------|
| include/ | 6 headers | 2,014 |
| src/ | 6 implementations | 1,895 |
| **Total** | **12 files** | **3,909** |

---

## Nine-Layer Knowledge Coverage

### L1 — Definitions ✅ Complete
- VehicleState, VehiclePose2D, VehicleVelocity, VehicleParams
- PacejkaParams, VehicleControl (tire & control models)
- Waypoint2D, Path2D, SearchGraph, RRTree, OccupancyGrid
- TrackingError, TrackingControllerParams, MPCParams
- EstimateState, MeasurementVector, LinearSystemModel
- NavState15, IMUMeasurement, GPSMeasurement
- Trajectory, SpeedProfile, FrenetTrajectory
- Point2D, Polygon2D, AABB, OBB, Circle, CollisionResult

### L2 — Core Concepts ✅ Complete
- Understeer gradient, sideslip angle, yaw rate gain
- Tire slip angle, Pacejka Magic Formula, friction circle
- Cross-track error, heading error, look-ahead distance
- Time-To-Collision (TTC), Time Headway (THW)
- Safety distance, RSS formal model
- Comfort metrics (jerk integral, peak lateral acceleration)
- Occupancy/Free space, configuration space

### L3 — Mathematical Structures ✅ Complete
- SE(2) Lie group: pose_compose, pose_inverse, se2_adjoint
- Graph theory: nodes, edges, adjacency for A*/Dijkstra
- Gaussian probability: covariance propagation, Mahalanobis distance
- Minkowski sum/difference for configuration space obstacles
- Frenet-Serret frame for trajectory optimization
- Sigma-point transform (Unscented Kalman Filter)

### L4 — Fundamental Laws ✅ Complete
- Kalman filter optimality (minimum variance estimator)
- A* optimality: admissible + consistent heuristic → optimal path
- Bellman principle of optimality (dynamic programming)
- RRT probabilistic completeness (LaValle 1998)
- RRT* asymptotic optimality (Karaman & Frazzoli 2011)
- Separating Hyperplane Theorem (SAT collision detection)
- GJK distance/collision (Gilbert-Johnson-Keerthi 1988)
- Pontryagin Minimum Principle (time-optimal speed profile)
- RSS formal safety model (Shalev-Shwartz et al. 2017)
- Lyapunov stability for path tracking backstepping

### L5 — Computational Methods ✅ Complete
- A* search with admissible heuristic
- Dijkstra shortest path
- RRT, RRT*, goal-biased RRT, RRT-Connect
- Cubic spline interpolation
- Clothoid (Cornu spiral) path smoothing
- Dubins & Reeds-Shepp curves
- Pure Pursuit controller
- Stanley controller (Stanford DARPA Grand Challenge)
- LQR path tracking with DARE solution
- MPC receding horizon control
- Kalman filter (predict + update)
- Extended Kalman Filter (EKF)
- Unscented Kalman Filter (UKF)
- Particle filter with systematic resampling
- GJK distance/intersection
- SAT for convex polygons and OBBs
- Quintic polynomial trajectory generation
- Trapezoidal & double-S speed profiles
- Forward-backward speed optimization

### L6 — Canonical Systems ✅ Complete
- Compact car (Toyota Camry-like)
- Sports sedan (BMW 3-series-like)
- Race car (Formula-style)
- Heavy truck (18-wheeler)
- Urban shuttle (autonomous pod)
- Parallel parking path planning
- Lane change S-curve trajectory
- Roundabout navigation
- Emergency stop trajectory
- Car following (adaptive cruise control)
- Intersection crossing trajectory

### L7 — Applications ✅ Complete
- Lane Keeping Assist (LKA)
- Adaptive Cruise Control (ACC) MPC
- GNSS/INS loose coupling
- Dead reckoning from IMU
- GPS+IMU sensor fusion (EKF)
- Vehicle sideslip estimation
- Road bank angle estimation
- Velocity obstacle checking
- Future collision checking along trajectory
- Lane departure time warning
- Safe state verification (multi-vehicle RSS)

### L8 — Advanced Topics ✅ Partial
- Backstepping path tracking for nonholonomic systems
- Nonlinear MPC (SQP-based)
- RSS longitudinal + lateral safety verification
- Covariance intersection for decentralized fusion
- Iterated EKF (IEKF)
- Information filter (inverse covariance form)

### L9 — Research Frontiers ⬜ Partial
- Safety guarantees for autonomous driving
- Formal verification of RSS model
- Learning-based control integration points

---

## Core Definitions
- **Vehicle State**: SE(2) pose + body velocity + steer + acceleration
- **Understeer Gradient**: K_us = (m/L)*(lr/Cf - lf/Cr)
- **Pure Pursuit**: δ = arctan(2L·sin(α)/L_d)
- **Stanley Controller**: δ = θ_e + arctan(k·cte/v)
- **RSS Distance**: d_min = v_rρ + ½a_maxρ² + (v_r+ρa_max)²/(2a_min) - v_f²/(2a_max)

## Core Algorithms
1. **A*** — graph-based optimal path planning
2. **RRT/RRT*** — sampling-based path planning
3. **Pure Pursuit** — geometric path tracking
4. **Stanley** — heading + cross-track controller
5. **LQR** — optimal state feedback tracking
6. **Kalman Filter** — linear optimal state estimation
7. **EKF/UKF** — nonlinear state estimation
8. **GJK** — convex collision detection
9. **Quintic Trajectory** — minimum-jerk motion generation

## Course Alignment

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 6.302 Feedback Systems | Vehicle lateral dynamics, feedback design |
| Stanford | ENGR105 Feedback Control | Stanley controller, kinematic model |
| Berkeley | ME232 Advanced Control | Dynamic bicycle, Pacejka tire, sensor fusion |
| Caltech | CDS 240 Optimal Control | LQR, MPC, trajectory optimization |
| ETH | 151-0567 MPC | MPC path tracking, safety constraints |
| Cambridge | 3F2/4F2/4F3 | Classical+modern tracking, robust control |
| Georgia Tech | AE 6530 Optimal Control | Ground vehicle dynamics, navigation |
| Purdue | ME 675 Multivariable Control | MIMO vehicle model, estimation |
| Tsinghua | Automotive Control | Full vehicle dynamics, intelligent vehicles |

## References
1. Rajamani, "Vehicle Dynamics and Control" (2012)
2. Gillespie, "Fundamentals of Vehicle Dynamics" (1992)
3. Pacejka, "Tire and Vehicle Dynamics" (2012)
4. LaValle, "Planning Algorithms" (2006)
5. Simon, "Optimal State Estimation" (2006)
6. Thrun, Burgard, Fox, "Probabilistic Robotics" (2005)
7. Ericson, "Real-Time Collision Detection" (2005)
8. Shalev-Shwartz et al., "RSS" (2017)
9. Paden et al., "Survey of Motion Planning and Control" (2016)
10. Hoffmann et al., "Stanley Controller" (2007)
11. Werling et al., "Optimal Trajectory for Lane Changes" (2010)
