/**
 * @file collision_avoidance.h
 * @brief Collision checking and obstacle avoidance for autonomous vehicles
 *
 * L1 -- Definitions: Safety distance, Time-To-Collision (TTC),
 *       Time Headway (THW), collision cone, safe state
 * L2 -- Core Concepts: Responsibility-Sensitive Safety (RSS),
 *       inevitable collision states (ICS), safe braking distance
 * L3 -- Mathematical Structures: Minkowski sum, support function,
 *       separating axis theorem (SAT), GJK algorithm, convex hull
 * L4 -- Fundamental Laws: Separating Hyperplane Theorem, Caratheodory's
 *       theorem (GJK termination), RSS formal safety model
 * L5 -- Computational Methods: GJK distance, EPA penetration depth,
 *       SAT for OBBs, swept volume collision, safety envelope
 * L6 -- Canonical Systems: Highway safety (Mobileye RSS), urban driving
 *       with mixed traffic, intersection safety zones
 *
 * Course alignment:
 *   MIT 6.302 -- safety in feedback systems
 *   Stanford CS225A -- collision detection in motion planning
 *   Berkeley ME232 -- safe trajectory verification
 *   Caltech CDS 212 -- robust safety margins
 *   ETH 151-0567 -- MPC with collision constraints
 *   Cambridge 4F2 -- robust control + safety
 *   Georgia Tech CS7643 -- collision checking
 *   Tsinghua -- intelligent vehicle safety
 *
 * Textbook: Ericson, "Real-Time Collision Detection" (2005)
 *           Shalev-Shwartz et al., "On a Formal Model of Safe and
 *           Scalable Self-driving Cars" (RSS, 2017)
 */

#ifndef COLLISION_AVOIDANCE_H
#define COLLISION_AVOIDANCE_H

#include "vehicle_model.h"
#include "trajectory_optimization.h"
#include <stddef.h>

#define CA_EPS 1e-8
#define CA_MAX_POLY_VERTICES 16
#define CA_MAX_GJK_ITER 64

/* ==========================================================================
 * L1: Geometry primitives for collision modeling
 * ========================================================================== */

/** 2D point / vector. */
typedef struct {
    double x;
    double y;
} Point2D;

/** 2D polygon as a set of vertices in CCW order. */
typedef struct {
    Point2D vertices[CA_MAX_POLY_VERTICES];
    int     num_vertices;
} Polygon2D;

/** Axis-aligned bounding box (AABB). */
typedef struct {
    double x_min;
    double x_max;
    double y_min;
    double y_max;
} AABB;

/** Oriented bounding box (OBB) for vehicle approximation. */
typedef struct {
    double  cx;     /**< center x */
    double  cy;     /**< center y */
    double  theta;  /**< orientation angle */
    double  half_len;  /**< half-length (along x of body) */
    double  half_wid;  /**< half-width (along y of body) */
} OBB;

/** Circle for obstacle approximation. */
typedef struct {
    double cx;
    double cy;
    double radius;
} Circle;

/** Bounding volume hierarchy node. */
typedef struct {
    AABB    box;
    int     left_child;
    int     right_child;
    int     object_index;
    int     is_leaf;
} BVHNode;

/** Collision detection result. */
typedef struct {
    int     collision;
    double  distance;         /**< minimum separation distance (negative if penetration) */
    double  ttc;              /**< time-to-collision (inf if not on collision course) */
    double  closest_pt_a_x;   /**< closest point on object A */
    double  closest_pt_a_y;
    double  closest_pt_b_x;   /**< closest point on object B */
    double  closest_pt_b_y;
} CollisionResult;

/* ==========================================================================
 * L2: Safety metrics
 * ========================================================================== */

/**
 * Time-To-Collision (TTC) assuming constant velocity.
 * TTC = distance / relative_speed (with sign convention).
 * Returns INF if vehicles are not closing.
 */
double ttc_constant_velocity(double rel_distance, double rel_speed);

/**
 * Time-To-Collision with acceleration (TTC2).
 * Solves: d0 + v_rel*t + 0.5*a_rel*t^2 = 0
 * Returns min positive real root, or INF.
 */
double ttc_with_acceleration(double distance, double rel_speed, double rel_accel);

/**
 * Time Headway (THW): distance / ego_speed.
 * Minimum safe THW is typically 2 seconds.
 */
double time_headway(double distance, double ego_speed);

/**
 * Time-To-React (TTR): time until collision if ego does emergency brake.
 */
double time_to_react(double distance, double ego_speed,
                     double lead_speed, double max_decel);

/**
 * Safe braking distance: d_safe = v*t_reaction + v^2/(2*a_max).
 */
double safe_braking_distance(double speed, double reaction_time, double max_decel);

/**
 * RSS (Responsibility-Sensitive Safety) safe longitudinal distance.
 * d_min = [v_r*rho + 0.5*a_max_accel*rho^2 + (v_r + rho*a_max_accel)^2/(2*a_min_brake)
 *          - v_f^2/(2*a_max_brake)]_+
 * where v_r = rear vehicle speed, v_f = front vehicle speed, rho = response time.
 */
double rss_longitudinal_distance(double v_rear, double v_front,
                                 double response_time,
                                 double max_accel, double min_brake,
                                 double max_brake);

/**
 * RSS safe lateral distance.
 */
double rss_lateral_distance(double v1, double v2,
                            double response_time,
                            double max_lat_accel, double min_lat_brake);

/* ==========================================================================
 * L3: Geometric collision primitives
 * ========================================================================== */

/** Point2D operations. */
Point2D point2d_add(Point2D a, Point2D b);
Point2D point2d_sub(Point2D a, Point2D b);
Point2D point2d_scale(Point2D p, double s);
double  point2d_dot(Point2D a, Point2D b);
double  point2d_cross(Point2D a, Point2D b);
double  point2d_length(Point2D p);
double  point2d_length_sq(Point2D p);
Point2D point2d_normalize(Point2D p);
Point2D point2d_perpendicular(Point2D p);
Point2D point2d_triple_product(Point2D a, Point2D b, Point2D c);

/** AABB-AABB intersection test. */
int aabb_aabb_intersect(const AABB *a, const AABB *b);

/** AABB from OBB. */
AABB obb_to_aabb(const OBB *obb);

/** Circle-Circle intersection test. */
int circle_circle_intersect(const Circle *a, const Circle *b);

/** Circle-AABB intersection test. */
int circle_aabb_intersect(const Circle *c, const AABB *box);

/** Polygon area (signed, CCW positive). */
double polygon_area(const Polygon2D *poly);

/** Polygon centroid. */
Point2D polygon_centroid(const Polygon2D *poly);

/** Check if point is inside convex polygon (CCW winding). */
int point_in_convex_polygon(Point2D p, const Polygon2D *poly);

/** Create vehicle OBB from state and dimensions. */
void vehicle_to_obb(const VehicleState *s, double length, double width, OBB *obb);

/** Create vehicle footprint polygon (rectangle at vehicle pose). */
void vehicle_to_polygon(const VehicleState *s, double length, double width,
                        double rear_overhang, Polygon2D *poly);

/** Minkowski sum of two polygons (used for configuration space obstacle). */
void minkowski_sum_polygons(const Polygon2D *A, const Polygon2D *B, Polygon2D *C);

/** Minkowski difference for penetration computation. */
void minkowski_diff_polygons(const Polygon2D *A, const Polygon2D *B, Polygon2D *D);

/** Convex hull of a set of points (Graham scan). */
int convex_hull(const Point2D *points, int n, Polygon2D *hull);

/* ==========================================================================
 * L4: GJK algorithm (Gilbert-Johnson-Keerthi)
 * ========================================================================== */

/**
 * GJK algorithm: determines if two convex sets intersect.
 * Based on the Minkowski difference: A and B intersect iff
 * origin is in Minkowski difference.
 *
 * Theorem (Gilbert, Johnson, Keerthi 1988): GJK computes the minimum
 * distance between two convex sets in O(n+m) expected time for
 * polytypes with n and m vertices.
 *
 * Returns 1 if intersecting, 0 if separate.
 */
int gjk_intersect(const Polygon2D *A, const Polygon2D *B);

/**
 * GJK distance: computes minimum distance between convex polygons.
 * Returns distance (>= 0). If polygons intersect, returns 0.
 */
double gjk_distance(const Polygon2D *A, const Polygon2D *B,
                    Point2D *closest_a, Point2D *closest_b);

/**
 * Support function: farthest point of polygon in direction d.
 * Used internally by GJK.
 */
Point2D support_function(const Polygon2D *poly, Point2D direction);

/**
 * EPA (Expanding Polytope Algorithm): computes penetration depth
 * and contact normal when GJK detects collision.
 */
void epa_penetration(const Polygon2D *A, const Polygon2D *B,
                     double *penetration_depth, Point2D *contact_normal);

/* ==========================================================================
 * L4: Separating Axis Theorem (SAT)
 * ========================================================================== */

/**
 * SAT for two convex polygons.
 * Projects onto candidate axes and checks for gaps.
 * Candidate axes = face normals of both polygons.
 */
int sat_intersect(const Polygon2D *A, const Polygon2D *B);

/**
 * SAT with penetration info.
 */
int sat_intersect_with_info(const Polygon2D *A, const Polygon2D *B,
                            double *penetration, Point2D *axis);

/**
 * SAT for two OBBs (optimized for boxes).
 */
int sat_obb_intersect(const OBB *a, const OBB *b);

/* ==========================================================================
 * L5: Swept collision and continuous collision detection
 * ========================================================================== */

/**
 * Swept AABB collision: moving AABB over time step.
 * Returns TOI (time of impact) in [0, 1] where 0 = start, 1 = end.
 * Returns >1 if no collision.
 */
double swept_aabb_collision(const AABB *a, const Point2D *vel_a,
                            const AABB *b, const Point2D *vel_b);

/**
 * Swept circle collision.
 */
double swept_circle_collision(const Circle *c, double vx, double vy,
                              const Circle *obstacle, double ovx, double ovy);

/**
 * Future collision check along vehicle trajectory.
 */
int future_collision_check(const Trajectory *ego_traj,
                           const Trajectory *obs_traj,
                           double safety_distance,
                           double *first_collision_time);

/* ==========================================================================
 * L6: Safety verification
 * ========================================================================== */

/**
 * RSS safety verification for longitudinal scenario.
 * Returns 1 if the response is proper (safe), 0 if improper (dangerous).
 *
 * Proper response: if a collision is possible without proper response,
 * then the ego vehicle must brake at least at a_min_brake.
 */
int rss_longitudinal_safety_check(double ego_s, double ego_v,
                                  double lead_s, double lead_v,
                                  double response_time,
                                  double max_accel, double min_brake,
                                  double max_brake);

/**
 * RSS lateral safety check for lane change / adjacent lanes.
 */
int rss_lateral_safety_check(double ego_d, double ego_v_d,
                             double other_d, double other_v_d,
                             double response_time,
                             double max_lat_accel, double min_lat_brake,
                             double vehicle_width);

/**
 * Safe state checker: is the current state safe?
 * Combines longitudinal RSS + lateral RSS.
 */
int is_safe_state(const VehicleState *ego,
                  const VehicleState *others, int n_others,
                  const VehicleParams *vp);

/**
 * Inevitable Collision State (ICS) checker.
 * Returns 1 if collision is inevitable regardless of control.
 */
int is_inevitable_collision(const VehicleState *ego,
                            const VehicleState *obs,
                            const VehicleParams *vp,
                            double time_horizon);

/**
 * Compute minimum safe distance for highway driving.
 */
double minimum_safe_distance(double ego_speed, double lead_speed,
                             double reaction_time, double max_decel_ego,
                             double max_decel_lead);

/**
 * Lane keeping safety envelope: max safe lateral deviation.
 */
double lane_safety_envelope(double lane_width, double vehicle_width,
                            double speed, double max_lat_accel);

#endif /* COLLISION_AVOIDANCE_H */