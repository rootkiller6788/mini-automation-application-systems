/* robot_motion_planning.c - Path Planning and Workspace Analysis
 * L6 Canonical Systems: configuration space, C-obstacles, potential fields
 * L7 Applications: collision-free path planning, motion primitives
 * L8 Advanced: artificial potential fields (Khatib 1986), probabilistic roadmaps
 *
 * Ref: Latombe "Robot Motion Planning" (1991)
 *      Khatib (1986) "Real-Time Obstacle Avoidance for Manipulators"
 *      LaValle "Planning Algorithms" (2006)
 * Courses: Stanford ENGR207B, MIT 6.243, Berkeley ME234 */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include "robot_trajectory.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* ===== Workspace Bounds Computation (L6) =====
 * Estimate reachable workspace via sampling joint limits.
 * Returns axis-aligned bounding box. */
int compute_workspace_bounds(const RobotArm *robot, int n_samples,
                              WorkspaceBounds *bounds) {
    if (!robot || !bounds || n_samples<1) return -5;
    int n = robot->n_joints;

    /* Initialize bounds to extreme values */
    bounds->min.x = 1e10; bounds->min.y = 1e10; bounds->min.z = 1e10;
    bounds->max.x = -1e10; bounds->max.y = -1e10; bounds->max.z = -1e10;

    for (int s=0;s<n_samples;s++) {
        /* Random joint configuration within limits */
        double q[12];
        for (int j=0;j<n;j++) {
            double range = (robot->joints[j].limits.has_limits) ?
                (robot->joints[j].limits.q_max - robot->joints[j].limits.q_min) :
                (2.0*M_PI);
            double q_min = robot->joints[j].limits.has_limits ?
                robot->joints[j].limits.q_min : -M_PI;
            /* Deterministic sampling for reproducibility */
            double t = (double)s/(double)n_samples;
            q[j] = q_min + range * t;
            /* Add pseudo-random offset based on joint index */
            q[j] += range * ((j*7+3)%11)/11.0;
            if (q[j] > q_min+range) q[j] -= range;
        }

        /* FK to get end-effector position */
        RobotArm rw = *robot;
        for (int j=0;j<n;j++) rw.joints[j].q = q[j];
        RobotPose pose;
        if (forward_kinematics(&rw, &pose) == 0) {
            if (pose.position.x < bounds->min.x) bounds->min.x = pose.position.x;
            if (pose.position.y < bounds->min.y) bounds->min.y = pose.position.y;
            if (pose.position.z < bounds->min.z) bounds->min.z = pose.position.z;
            if (pose.position.x > bounds->max.x) bounds->max.x = pose.position.x;
            if (pose.position.y > bounds->max.y) bounds->max.y = pose.position.y;
            if (pose.position.z > bounds->max.z) bounds->max.z = pose.position.z;
        }
    }
    return 0;
}

/* Check if point is within workspace bounds */
int point_in_workspace(const Vec3 *point, const WorkspaceBounds *bounds) {
    return (point->x >= bounds->min.x && point->x <= bounds->max.x &&
            point->y >= bounds->min.y && point->y <= bounds->max.y &&
            point->z >= bounds->min.z && point->z <= bounds->max.z) ? 1 : 0;
}

/* ===== C-Space Distance Metric (L6) =====
 * Weighted Euclidean distance in configuration space.
 * Weights account for different joint ranges. */
double cspace_distance(const double q1[12], const double q2[12],
                       int n, const double weights[12]) {
    double d2 = 0.0;
    for (int i=0;i<n;i++) {
        double diff = q1[i] - q2[i];
        /* Handle angle wrapping for revolute joints */
        while (diff > M_PI) diff -= 2.0*M_PI;
        while (diff < -M_PI) diff += 2.0*M_PI;
        double w = weights ? weights[i] : 1.0;
        d2 += w * diff * diff;
    }
    return sqrt(d2);
}

/* ===== Artificial Potential Field (Khatib 1986) [L8] =====
 * Attractive potential: U_att = 0.5*k_att * ||q - q_goal||^2
 * Repulsive potential: U_rep = 0.5*k_rep * (1/rho - 1/rho_0)^2 if rho < rho_0
 * Total force: F = -grad(U_att + U_rep)
 *
 * This is the classic real-time obstacle avoidance method.
 * Limitation: local minima can trap the robot. */
int potential_field_plan(const double q[12], const double q_goal[12],
                          int n_joints,
                          const double obstacles[][12], int n_obstacles,
                          double k_att, double k_rep, double rho_0,
                          double tau_virtual[12]) {
    if (!q || !q_goal || !tau_virtual) return -5;

    /* Zero output */
    memset(tau_virtual, 0, 12*sizeof(double));

    /* Attractive force: F_att = k_att * (q_goal - q) */
    for (int i=0;i<n_joints;i++) {
        double diff = q_goal[i] - q[i];
        /* Angle wrapping */
        while (diff > M_PI) diff -= 2.0*M_PI;
        while (diff < -M_PI) diff += 2.0*M_PI;
        tau_virtual[i] = k_att * diff;
    }

    /* Repulsive force from each obstacle */
    for (int o=0;o<n_obstacles;o++) {
        double rho = 0.0;
        double dir[12];
        for (int i=0;i<n_joints;i++) {
            double diff = q[i] - obstacles[o][i];
            while (diff > M_PI) diff -= 2.0*M_PI;
            while (diff < -M_PI) diff += 2.0*M_PI;
            rho += diff*diff;
            dir[i] = diff;
        }
        rho = sqrt(rho);
        if (rho < rho_0 && rho > 1e-6) {
            double factor = k_rep * (1.0/rho - 1.0/rho_0) * (1.0/(rho*rho*rho));
            for (int i=0;i<n_joints;i++) tau_virtual[i] += factor * dir[i];
        }
    }
    return 0;
}

/* ===== Straight-Line C-Space Interpolation (L5) =====
 * Generate waypoints along straight line in C-space from q_start to q_goal.
 * Simple but may pass through obstacles. */
int cspace_straight_line(const double q_start[12], const double q_goal[12],
                          int n, int n_steps, TrajectoryWaypoint *waypoints) {
    if (!q_start || !q_goal || !waypoints || n_steps<2) return -5;
    for (int s=0;s<n_steps;s++) {
        double t = (double)s/(double)(n_steps-1);
        waypoints[s].time = t;
        waypoints[s].n = n;
        for (int i=0;i<n;i++) {
            double diff = q_goal[i] - q_start[i];
            while (diff > M_PI) diff -= 2.0*M_PI;
            while (diff < -M_PI) diff += 2.0*M_PI;
            waypoints[s].q[i] = q_start[i] + t*diff;
            waypoints[s].q_dot[i] = 0.0;
            waypoints[s].q_ddot[i] = 0.0;
        }
    }
    return 0;
}

/* ===== Rapidly-exploring Random Tree (RRT) Connect - Simplified (L8) =====
 * Basic RRT-Connect for single-query path planning in C-space.
 * Grows two trees (from start and goal) until they connect.
 * Each iteration: random sample -> nearest neighbor -> extend step.
 *
 * Ref: Kuffner & LaValle (2000) "RRT-Connect: An Efficient Approach
 *      to Single-Query Path Planning", IEEE ICRA. */
#define RRT_MAX_NODES 1000

typedef struct { double q[12]; int parent; double cost; } RRTNode;

typedef struct {
    RRTNode nodes[RRT_MAX_NODES];
    int n_nodes;
    int n_joints;
} RRTree;

static void __attribute__((unused)) rrt_init_tree(RRTree *tree, const double q_root[12], int n_joints) {
    tree->n_nodes = 1;
    tree->n_joints = n_joints;
    for (int i=0;i<n_joints;i++) tree->nodes[0].q[i] = q_root[i];
    tree->nodes[0].parent = -1;
    tree->nodes[0].cost = 0.0;
}

static int __attribute__((unused)) rrt_random_config(double q_rand[12], int n_joints,
                              const JointLimits *limits) {
    for (int i=0;i<n_joints;i++) {
        if (limits && limits[i].has_limits) {
            double range = limits[i].q_max - limits[i].q_min;
            q_rand[i] = limits[i].q_min + range * ((double)rand()/RAND_MAX);
        } else {
            q_rand[i] = -M_PI + 2.0*M_PI * ((double)rand()/RAND_MAX);
        }
    }
    return 0;
}

static int __attribute__((unused)) rrt_nearest(const RRTree *tree, const double q[12], int *nearest_idx) {
    double min_dist = 1e20;
    *nearest_idx = 0;
    for (int i=0;i<tree->n_nodes;i++) {
        double d2 = 0.0;
        for (int j=0;j<tree->n_joints;j++) {
            double diff = tree->nodes[i].q[j] - q[j];
            while (diff > M_PI) diff -= 2.0*M_PI;
            while (diff < -M_PI) diff += 2.0*M_PI;
            d2 += diff*diff;
        }
        if (d2 < min_dist) { min_dist = d2; *nearest_idx = i; }
    }
    return 0;
}

static int __attribute__((unused)) rrt_extend(RRTree *tree, const double q_target[12],
                       double step_size) {
    if (tree->n_nodes >= RRT_MAX_NODES-1) return -1;
    int nearest_idx;
    rrt_nearest(tree, q_target, &nearest_idx);

    /* Steer from nearest toward target */
    double dir[12], dist=0.0;
    for (int i=0;i<tree->n_joints;i++) {
        dir[i] = q_target[i] - tree->nodes[nearest_idx].q[i];
        while (dir[i] > M_PI) dir[i] -= 2.0*M_PI;
        while (dir[i] < -M_PI) dir[i] += 2.0*M_PI;
        dist += dir[i]*dir[i];
    }
    dist = sqrt(dist);
    if (dist < 1e-10) return 0;

    double q_new[12];
    if (dist > step_size) {
        for (int i=0;i<tree->n_joints;i++)
            q_new[i] = tree->nodes[nearest_idx].q[i] + dir[i]*step_size/dist;
    } else {
        for (int i=0;i<tree->n_joints;i++) q_new[i] = q_target[i];
    }

    int idx = tree->n_nodes;
    for (int i=0;i<tree->n_joints;i++) tree->nodes[idx].q[i] = q_new[i];
    tree->nodes[idx].parent = nearest_idx;
    tree->nodes[idx].cost = tree->nodes[nearest_idx].cost + step_size;
    tree->n_nodes++;
    return idx;
}

/* ===== Collision Detection: Sphere-Sphere (L7 Application) =====
 * Simple bounding-sphere collision check for robot links.
 * Returns 1 if collision detected, 0 if free. */
int collision_check_sphere(const Vec3 *link_positions, const double *radii,
                            int n_links, const Vec3 *obstacle_positions,
                            const double *obstacle_radii, int n_obstacles) {
    for (int i=0;i<n_links;i++)
        for (int j=0;j<n_obstacles;j++) {
            double d = vec3_distance(link_positions[i], obstacle_positions[j]);
            if (d < radii[i] + obstacle_radii[j]) return 1;
        }
    return 0;
}

/* ===== Self-Collision Check (L7) =====
 * Check if robot links collide with each other.
 * Simplified: check minimum distance between consecutive link pairs. */
int self_collision_check(const Vec3 *link_positions, const double *radii,
                          int n_links, double safety_margin) {
    for (int i=0;i<n_links;i++)
        for (int j=i+2;j<n_links;j++) { /* skip adjacent links */
            double d = vec3_distance(link_positions[i], link_positions[j]);
            if (d < radii[i] + radii[j] + safety_margin) return 1;
        }
    return 0;
}

/* ===== Motion Primitive: Joint-Space Move (L7) =====
 * Generate a simple joint-space move from current to desired configuration.
 * Uses minimum-jerk trajectory for each joint. */
int motion_primitive_joint_move(const double q_start[12], const double q_goal[12],
                                 int n, double duration, int n_steps,
                                 TrajectoryWaypoint *waypoints) {
    if (!q_start || !q_goal || !waypoints || n_steps<2) return -5;
    double a_coeffs[12][6];
    for (int i=0;i<n;i++)
        trajectory_minimum_jerk(q_start[i], q_goal[i], duration, a_coeffs[i]);

    for (int s=0;s<n_steps;s++) {
        double t = (double)s/(double)(n_steps-1) * duration;
        waypoints[s].time = t;
        waypoints[s].n = n;
        for (int i=0;i<n;i++) {
            waypoints[s].q[i] = poly_evaluate(a_coeffs[i], t);
            waypoints[s].q_dot[i] = poly_evaluate_dot(a_coeffs[i], t);
            waypoints[s].q_ddot[i] = poly_evaluate_ddot(a_coeffs[i], t);
        }
    }
    return 0;
}

/* ===== Reachability Check (L6 Canonical) =====
 * Check if a desired end-effector pose is reachable.
 * Uses numerical IK to attempt reaching the pose. */
int check_reachability(const RobotArm *robot, const RobotPose *target,
                        int max_ik_attempts) {
    if (!robot || !target) return 0;
    int n = robot->n_joints;
    double q_sol[12];

    for (int attempt=0;attempt<max_ik_attempts;attempt++) {
        /* Random initial guess */
        double q_guess[12];
        for (int i=0;i<n;i++) {
            if (robot->joints[i].limits.has_limits) {
                double range = robot->joints[i].limits.q_max - robot->joints[i].limits.q_min;
                q_guess[i] = robot->joints[i].limits.q_min
                           + range * ((double)rand()/RAND_MAX);
            } else {
                q_guess[i] = -M_PI + 2.0*M_PI * ((double)rand()/RAND_MAX);
            }
        }

        if (inverse_kinematics_nr(robot, target, q_guess, q_sol, 100, 1e-3, 0.1) == 0) {
            if (check_joint_limits(q_sol, n, &robot->joints[0].limits) == 0) {
                return 1;
            }
        }
    }
    return 0;
}
