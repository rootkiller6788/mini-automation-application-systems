/**
 * @file path_planning.h
 * @brief Path planning algorithms for autonomous vehicles
 *
 * L1 -- Definitions: Configuration space, free space, path, trajectory,
 *       waypoint, cost functional, heuristic function
 * L2 -- Core Concepts: Completeness, optimality, resolution completeness,
 *       anytime planning, lattice planning, sampling-based planning
 * L3 -- Mathematical Structures: Graph theory (nodes, edges, adjacency),
 *       C-space topology, metric spaces, spline manifolds
 * L4 -- Fundamental Laws: Bellman optimality principle, Dijkstra shortest-path
 *       theorem, A* admissibility/consistency conditions
 * L5 -- Computational Methods: A-star/Dijkstra, RRT/RRT-star, cubic/quintic spline,
 *       lattice state space construction, collision checking integration
 * L6 -- Canonical Systems: Parking (Stanford), lane change (MIT 6.302),
 *       highway merge (Berkeley ME232), intersection crossing
 *
 * Course alignment:
 *   MIT 6.302 -- feedback + planning integration
 *   Stanford CS225A -- motion planning
 *   Berkeley ME232 -- optimal trajectory generation
 *   Caltech CDS 240 -- optimal control + planning
 *   ETH 151-0567 -- MPC path planning
 *   Cambridge 4F03 -- nonlinear control + planning
 *   Georgia Tech CS7643 -- robot motion planning
 *   Purdue ME 675 -- multivariable planning
 *   Tsinghua -- intelligent vehicle planning
 *
 * Textbook: LaValle, "Planning Algorithms" (2006)
 *           Latombe, "Robot Motion Planning" (1991)
 */

#ifndef PATH_PLANNING_H
#define PATH_PLANNING_H

#include "vehicle_model.h"
#include <stddef.h>

#define PP_MAX_WAYPOINTS 2048
#define PP_MAX_NODES 8192
#define PP_MAX_EDGES 16384
#define PP_EPS 1e-8
#define PP_INF 1e100

/* ==========================================================================
 * L1: Core type definitions
 * ========================================================================== */

/** A single waypoint in a path. */
typedef struct {
    double x;
    double y;
    double theta;
    double kappa;
    double s;
} Waypoint2D;

/** A path as a list of waypoints. */
typedef struct {
    Waypoint2D waypoints[PP_MAX_WAYPOINTS];
    int        num_waypoints;
    double     total_length;
    double     max_curvature;
    int        closed;
} Path2D;

/** Graph node for search-based planning. */
typedef struct {
    int    id;
    double x, y;
    double g_cost;
    double h_cost;
    double f_cost;
    int    parent_id;
    int    closed;
    int    occupied;
} GraphNode;

/** Graph edge connecting two nodes. */
typedef struct {
    int    from_id;
    int    to_id;
    double cost;
    double length;
    int    valid;
} GraphEdge;

/** Search graph for A* / Dijkstra. */
typedef struct {
    GraphNode nodes[PP_MAX_NODES];
    GraphEdge edges[PP_MAX_EDGES];
    int       num_nodes;
    int       num_edges;
} SearchGraph;

/** RRT node for sampling-based planning. */
typedef struct {
    double x, y;
    int    parent_idx;
    double cost_from_start;
} RRTNode;

/** RRT tree data structure. */
typedef struct {
    RRTNode nodes[PP_MAX_NODES];
    int     num_nodes;
} RRTree;

/** Occupancy grid (2D occupancy map). */
typedef struct {
    int    *data;
    int    width;
    int    height;
    double resolution;
    double origin_x;
    double origin_y;
} OccupancyGrid;

/* ==========================================================================
 * L2: Core path planning concepts
 * ========================================================================== */

/** Euclidean distance between two 2D points. */
double pp_distance(double x1, double y1, double x2, double y2);

/** Path total arc length using numerical integration. */
double pp_path_length(const Path2D *path);

/** Path curvature at a waypoint using central differences. */
double pp_path_curvature_at(const Path2D *path, int idx);

/** Maximum curvature along path (curvature constraint check). */
double pp_path_max_curvature(const Path2D *path);

/** Check if path is kinematically feasible given min turning radius. */
int pp_path_is_feasible(const Path2D *path, double min_turn_radius);

/** Smoothness metric: integral of squared curvature derivative. */
double pp_path_smoothness(const Path2D *path);

/** Collision cost along path against occupancy grid. */
double pp_path_collision_cost(const Path2D *path, const OccupancyGrid *grid,
                              double vehicle_width, double vehicle_length);

/** Multi-objective path cost: length + smoothness + clearance. */
double pp_path_combined_cost(const Path2D *path, const OccupancyGrid *grid,
                             double w_len, double w_smooth, double w_clear,
                             double vehicle_width, double vehicle_length);

/* ==========================================================================
 * L3: Graph-based planning
 * ========================================================================== */

/** Initialize a search graph. */
void search_graph_init(SearchGraph *g);

/** Add a node to the search graph. Returns node id. */
int search_graph_add_node(SearchGraph *g, double x, double y, int occupied);

/** Add an edge with cost. */
int search_graph_add_edge(SearchGraph *g, int from, int to, double cost);

/** Build a 4-connected grid graph from an occupancy grid. */
void search_graph_from_grid(const OccupancyGrid *grid, SearchGraph *g);

/** Build an 8-connected grid graph from an occupancy grid. */
void search_graph_from_grid_8conn(const OccupancyGrid *grid, SearchGraph *g);

/** Euclidean heuristic for A*. */
double pp_heuristic_euclidean(double x1, double y1, double x2, double y2);

/** Non-holonomic heuristic: Dubins distance lower bound. */
double pp_heuristic_dubins_lb(double x1, double y1, double t1,
                              double x2, double y2, double t2,
                              double min_radius);

/* ==========================================================================
 * L4: A* and Dijkstra algorithms
 * ========================================================================== */

/**
 * A* search on a graph.
 * Uses f(n) = g(n) + h(n) with an admissible heuristic.
 * Returns path length on success, -1 on failure.
 *
 * Theorem (Hart, Nilsson, Raphael 1968): A* is optimal if heuristic is
 * admissible (h(n) <= h*(n)) and consistent (h(n) <= c(n,n') + h(n')).
 */
int a_star_search(SearchGraph *g, int start_id, int goal_id,
                  double (*heuristic)(double,double,double,double),
                  int *path_out, int *path_len, int max_path_len);

/**
 * Dijkstra shortest path (A* with zero heuristic).
 * Returns path length on success, -1 on failure.
 *
 * Theorem (Dijkstra 1959): Correctly finds shortest paths from a single
 * source in a graph with non-negative edge weights. O(V^2) or O(E log V).
 */
int dijkstra_search(SearchGraph *g, int start_id, int goal_id,
                    int *path_out, int *path_len, int max_path_len);

/**
 * Anytime A* (ARA*): rapidly finds suboptimal path, then improves.
 * Returns 1 if path found, 0 if none exists.
 */
int ara_star_search(SearchGraph *g, int start_id, int goal_id,
                    double (*heuristic)(double,double,double,double),
                    double epsilon, int *path_out, int *path_len, int max_path_len);

/**
 * Theta* variant: any-angle path planning on grids.
 */
int theta_star_search(const OccupancyGrid *grid,
                      double sx, double sy, double gx, double gy,
                      Path2D *path_out);

/**
 * Hybrid A*: combines graph search with continuous state.
 * Incorporates kinematic constraints of the vehicle.
 */
int hybrid_a_star(const OccupancyGrid *grid,
                  const VehicleState *start, const VehicleState *goal,
                  const VehicleParams *vp, Path2D *path_out,
                  int max_nodes);

/* ==========================================================================
 * L5: Sampling-based planning (RRT / RRT*)
 * ========================================================================== */

/**
 * Basic RRT (Rapidly-exploring Random Tree).
 *
 * Theorem (LaValle 1998): RRT is probabilistically complete for
 * feasible path planning problems.
 */
void rrt_init(RRTree *tree, double start_x, double start_y);
int rrt_extend(RRTree *tree, double target_x, double target_y,
               double step_size);
int rrt_plan(const OccupancyGrid *grid,
             double sx, double sy, double gx, double gy,
             double step_size, int max_iter,
             Path2D *path_out);

/**
 * RRT* (asymptotically optimal variant).
 *
 * Theorem (Karaman & Frazzoli 2011): RRT* is asymptotically optimal
 * for the path planning problem with obstacle constraints.
 */
int rrt_star_plan(const OccupancyGrid *grid,
                  double sx, double sy, double gx, double gy,
                  double step_size, double search_radius,
                  int max_iter, Path2D *path_out);

/**
 * Goal-biased RRT: biases sampling toward goal.
 */
int rrt_goal_bias_plan(const OccupancyGrid *grid,
                       double sx, double sy, double gx, double gy,
                       double step_size, double goal_bias_prob,
                       int max_iter, Path2D *path_out);

/**
 * Bidirectional RRT: grows two trees from start and goal.
 */
int rrt_connect_plan(const OccupancyGrid *grid,
                     double sx, double sy, double gx, double gy,
                     double step_size, int max_iter,
                     Path2D *path_out);

/* ==========================================================================
 * L5: Spline-based path smoothing
 * ========================================================================== */

/**
 * Cubic spline interpolation of a path.
 * C2 continuous, natural boundary conditions.
 */
int cubic_spline_path(const double *x, const double *y, int n,
                      int num_samples, Path2D *smooth_path);

/**
 * Quintic spline: smoother path with continuous curvature.
 */
int quintic_spline_path(const double *x, const double *y,
                        const double *theta_start, const double *theta_end,
                        int n, int num_samples, Path2D *smooth_path);

/**
 * Clothoid (Cornu spiral) path segment.
 * Curvature varies linearly with arc length: kappa(s) = kappa0 + alpha*s.
 * Used in road design and vehicle path smoothing.
 */
void clothoid_segment(double x0, double y0, double theta0,
                      double kappa0, double alpha, double s_max,
                      int num_points, Path2D *segment);

/**
 * Dubins curve: shortest path between two poses with curvature constraint.
 * LSL, LSR, RSL, RSR, LRL, RLR word combinations.
 */
int dubins_path(double x0, double y0, double theta0,
                double x1, double y1, double theta1,
                double min_radius, Path2D *path_out);

/**
 * Reeds-Shepp curve: shortest path with curvature constraint,
 * allows reverse motion (unlike Dubins).
 */
int reeds_shepp_path(double x0, double y0, double theta0,
                     double x1, double y1, double theta1,
                     double min_radius, Path2D *path_out);

/* ==========================================================================
 * L6: Canonical planning problems
 * ========================================================================== */

/** Parallel parking path planner (minimum-space parking). */
int plan_parallel_parking(double spot_length, double spot_width,
                          const VehicleParams *vp, Path2D *path_out);

/** Lane change trajectory smooth S-curve. */
void lane_change_path(double start_x, double start_y, double start_theta,
                      double lane_width, double change_length,
                      int direction, Path2D *path_out);

/** Roundabout path through a circular intersection. */
int roundabout_path(double center_x, double center_y, double radius,
                    double entry_angle, double exit_angle,
                    const VehicleParams *vp, Path2D *path_out);

/* ==========================================================================
 * Occupancy grid utilities
 * ========================================================================== */

/** Initialize an occupancy grid. */
void occupancy_grid_init(OccupancyGrid *grid, int width, int height,
                         double resolution, double origin_x, double origin_y);

/** Free previously allocated grid memory. */
void occupancy_grid_free(OccupancyGrid *grid);

/** Set cell occupancy. */
void occupancy_grid_set(OccupancyGrid *grid, int x, int y, int occupied);

/** Get cell occupancy. Returns -1 if out of bounds. */
int occupancy_grid_get(const OccupancyGrid *grid, int x, int y);

/** World coordinates to grid indices. */
int occupancy_grid_world_to_grid_x(const OccupancyGrid *grid, double wx);
int occupancy_grid_world_to_grid_y(const OccupancyGrid *grid, double wy);

/** Grid indices to world coordinates. */
double occupancy_grid_grid_to_world_x(const OccupancyGrid *grid, int gx);
double occupancy_grid_grid_to_world_y(const OccupancyGrid *grid, int gy);

/** Check if a line segment collides with occupied grid cells. */
int occupancy_grid_line_collision(const OccupancyGrid *grid,
                                  double x0, double y0,
                                  double x1, double y1);

/** Inflate obstacles by a safety radius. */
void occupancy_grid_inflate(OccupancyGrid *grid, int radius_cells);

/** Erode free space (grow obstacles from edges). */
void occupancy_grid_erode(OccupancyGrid *grid, int radius_cells);

/** Path utility functions */
void path2d_init(Path2D *path);
void path2d_add_waypoint(Path2D *path, double x, double y, double theta, double kappa);
void path2d_reverse(Path2D *path);
void path2d_sample_equidistant(const Path2D *path, int n_samples, Path2D *sampled);
double path2d_curvature_profile(const Path2D *path, double *curvatures, int max_points);

#endif /* PATH_PLANNING_H */