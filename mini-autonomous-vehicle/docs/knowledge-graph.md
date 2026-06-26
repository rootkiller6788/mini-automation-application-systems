# Knowledge Graph — mini-autonomous-vehicle

## L1: Definitions ✅
VehiclePose2D, VehicleVelocity, VehicleState, VehicleParams, PacejkaParams, VehicleControl, Waypoint2D, Path2D, SearchGraph, GraphNode, GraphEdge, RRTree, OccupancyGrid, TrackingError, TrackingControllerParams, MPCParams, EstimateState, MeasurementVector, LinearSystemModel, IMUMeasurement, GPSMeasurement, NavState15, TrajectoryPoint, Trajectory, SpeedProfile, FrenetTrajectory, Point2D, Polygon2D, AABB, OBB, Circle, CollisionResult, Particle, ParticleFilter

## L2: Core Concepts ✅
Understeer/oversteer/neutral steer, sideslip angle, yaw rate, curvature response, tire slip angle, friction circle, combined slip, cross-track error, heading error, look-ahead distance, TTC, THW, TTR, safe braking distance, RSS safety distance, path smoothness, collision cost, comfort metrics

## L3: Mathematical Structures ✅
SE(2) Lie group, graph adjacency/heuristics, Gaussian covariance, Mahalanobis distance, Minkowski sum/difference, Frenet frame, Unscented Transform, polynomial splines (cubic, quintic, septimic, B-spline)

## L4: Fundamental Laws ✅
Kalman optimality, A* optimality theorem, Bellman principle, RRT completeness, RRT* optimality, SAT, GJK correctness, Pontryagin Minimum Principle, RSS formal safety, Lyapunov stability (backstepping), Nonholonomic constraint (Brockett)

## L5: Computational Methods ✅
A*, Dijkstra, ARA*, Theta*, Hybrid A*, RRT, RRT*, RRT-Connect, cubic/quintic/clothoid/Bezier paths, Dubins & Reeds-Shepp, Pure Pursuit, Stanley, LQR, MPC, Kalman, EKF, UKF, Particle Filter, GJK, EPA, SAT, swept collision, quintic trajectory, trapezoidal/double-S speed profiles, forward-backward speed optimization

## L6: Canonical Systems ✅
Compact car, sports sedan, race car, heavy truck, urban shuttle, parallel parking, lane change, roundabout, emergency stop, car following, intersection crossing

## L7: Applications ✅
LKA, ACC, GNSS/INS loose coupling, dead reckoning, GPS+IMU fusion, sideslip estimation, road bank estimation, velocity obstacle, future collision check, lane departure warning, multi-vehicle RSS safety

## L8: Advanced Topics ⬜ (Partial)
Backstepping, NMPC, RSS verification, covariance intersection, IEKF, information filter

## L9: Research Frontiers ⬜
Safety guarantees, learning-based control, multi-agent coordination
