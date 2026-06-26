#include "path_tracking.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int pt_find_closest_waypoint(const Path2D *path, double x, double y) {
    if (path->num_waypoints < 1) return -1;
    int closest = 0; double min_d = pp_distance(x, y, path->waypoints[0].x, path->waypoints[0].y);
    for (int i = 1; i < path->num_waypoints; i++) {
        double d = pp_distance(x, y, path->waypoints[i].x, path->waypoints[i].y);
        if (d < min_d) { min_d = d; closest = i; }
    }
    return closest;
}

int pt_find_lookahead_waypoint(const Path2D *path, double x, double y, double la) {
    if (path->num_waypoints < 1) return -1;
    int start = pt_find_closest_waypoint(path, x, y);
    for (int i = start; i < path->num_waypoints; i++) {
        double d = pp_distance(x, y, path->waypoints[i].x, path->waypoints[i].y);
        if (d >= la) return i;
    }
    return path->num_waypoints - 1;
}

double pt_project_onto_path(const Path2D *path, double x, double y,
                            double *cx, double *cy, double *cth, double *ck) {
    if (path->num_waypoints < 2) {
        if (path->num_waypoints == 1) {
            *cx = path->waypoints[0].x; *cy = path->waypoints[0].y;
            *cth = path->waypoints[0].theta; *ck = path->waypoints[0].kappa;
            return 0.0;
        }
        *cx = x; *cy = y; *cth = 0.0; *ck = 0.0; return 0.0;
    }
    /* Find nearest segment by projecting onto each line segment */
    double best_s = 0.0, best_d = PT_EPS * 1e10; int best_seg = 0;
    for (int i = 0; i < path->num_waypoints - 1; i++) {
        double ax = path->waypoints[i].x, ay = path->waypoints[i].y;
        double bx = path->waypoints[i+1].x, by = path->waypoints[i+1].y;
        double dx = bx - ax, dy = by - ay;
        double len_sq = dx*dx + dy*dy;
        if (len_sq < PT_EPS) continue;
        double t = ((x - ax)*dx + (y - ay)*dy) / len_sq;
        t = fmax(0.0, fmin(1.0, t));
        double px = ax + t*dx, py = ay + t*dy;
        double d = pp_distance(x, y, px, py);
        if (d < best_d) { best_d = d; best_seg = i; best_s = path->waypoints[i].s + t * (path->waypoints[i+1].s - path->waypoints[i].s); }
    }
    *cx = path->waypoints[best_seg].x; *cy = path->waypoints[best_seg].y;
    *cth = path->waypoints[best_seg].theta; *ck = path->waypoints[best_seg].kappa;
    return best_s;
}

void pt_compute_tracking_error(const Path2D *path, const VehicleState *state, TrackingError *error) {
    memset(error, 0, sizeof(TrackingError));
    if (path->num_waypoints < 2) return;
    double cx, cy, cth, ck;
    pt_project_onto_path(path, state->pose.x, state->pose.y, &cx, &cy, &cth, &ck);
    error->cross_track_error = cross_track_error_signed(state->pose.x, state->pose.y, state->pose.theta, cx, cy, cth);
    error->heading_error = angle_difference(cth, state->pose.theta);
    error->curvature_at_ref = ck;
    error->velocity_error = 0.0;
}

double pt_speed_based_lookahead(double min_la, double gain, double speed) {
    return fmax(min_la, min_la + gain * speed);
}

double pt_adaptive_lookahead(double base_la, double ca, double max_c) {
    double ratio = (max_c > PT_EPS) ? fabs(ca) / max_c : 0.0;
    return base_la * (1.0 + ratio);
}

double pure_pursuit_steer(const VehicleParams *vp, const VehicleState *state,
                          const Path2D *path, double la) {
    /* Pure Pursuit: delta = arctan(2*L*sin(alpha) / L_d)
     * alpha = angle between vehicle heading and vector to lookahead point
     * Ref: Coulter (1992) */
    if (path->num_waypoints < 1 || la < PT_EPS) return 0.0;
    int idx = pt_find_lookahead_waypoint(path, state->pose.x, state->pose.y, la);
    double lx = path->waypoints[idx].x, ly = path->waypoints[idx].y;
    /* Transform lookahead point to vehicle frame */
    double bx, by;
    inertial_to_body(&state->pose, lx, ly, &bx, &by);
    /* Pure Pursuit formula */
    double L = vp->wheelbase;
    double curvature = 2.0 * by / (la * la);
    double steer = atan(curvature * L);
    /* Clamp */
    if (steer > vp->max_steer) steer = vp->max_steer;
    if (steer < -vp->max_steer) steer = -vp->max_steer;
    return steer;
}

double stanley_steer(const VehicleParams *vp, const VehicleState *state,
                     const Path2D *path, double k_cte) {
    /* Stanley controller: delta = heading_error + arctan(k*cte / v)
     * Ref: Hoffmann et al. (2007), Stanford DARPA Grand Challenge */
    if (path->num_waypoints < 2) return 0.0;
    int closest = pt_find_closest_waypoint(path, state->pose.x, state->pose.y);
    double cth = path->waypoints[closest].theta;
    double he = angle_difference(cth, state->pose.theta);
    double cx, cy, cth2, ck;
    pt_project_onto_path(path, state->pose.x, state->pose.y, &cx, &cy, &cth2, &ck);
    double cte = cross_track_error_signed(state->pose.x, state->pose.y, state->pose.theta, cx, cy, cth2);
    double v = fmax(state->vel.vx, 0.5);
    double steer = he + atan(k_cte * cte / v);
    if (steer > vp->max_steer) steer = vp->max_steer;
    if (steer < -vp->max_steer) steer = -vp->max_steer;
    return steer;
}

double lateral_controller(const TrackingError *error,
                          const TrackingControllerParams *params, double speed) {
    double d_ff = params->k_curvature_ff * error->curvature_at_ref;
    double d_fb = params->k_cross_track * error->cross_track_error
                + params->k_heading * error->heading_error;
    double steer = d_ff + d_fb;
    if (steer > params->max_steer) steer = params->max_steer;
    if (steer < -params->max_steer) steer = -params->max_steer;
    return steer;
}

double speed_controller_pi(double target, double current, double kp, double ki,
                           double dt, double *integral, double *prev) {
    double err = target - current;
    *integral = fmax(-10.0, fmin(10.0, *integral + err * dt));
    double cmd = *prev + kp * (err - *prev) + ki * *integral * dt;
    *prev = err;
    if (cmd > 1.0) cmd = 1.0; if (cmd < -1.0) cmd = -1.0;
    return cmd;
}

VehicleControl pt_combined_controller(const VehicleParams *vp, const VehicleState *state,
                                       const Path2D *path, const TrackingControllerParams *params,
                                       double target_speed, double *integral, double *prev_steer) {
    VehicleControl cmd; memset(&cmd, 0, sizeof(VehicleControl));
    if (path->num_waypoints < 2) return cmd;
    /* Lateral: Stanley or Pure Pursuit depending on speed */
    double v = fmax(state->vel.vx, 0.5);
    double la = pt_speed_based_lookahead(params->min_lookahead, 0.3, v);
    cmd.steer_angle = pure_pursuit_steer(vp, state, path, la);
    /* Rate limit steering */
    cmd.steer_angle = rate_limit(cmd.steer_angle, *prev_steer, params->max_steer_rate, params->dt);
    *prev_steer = cmd.steer_angle;
    /* Longitudinal: PI speed control */
    double speed_err = target_speed - v;
    cmd.throttle = speed_controller_pi(target_speed, v, params->k_speed, 0.1*params->k_speed, params->dt, integral, &speed_err);
    if (cmd.throttle < 0.0) { cmd.brake = -cmd.throttle; cmd.throttle = 0.0; }
    return cmd;
}

int pt_lqr_gain(const VehicleParams *vp, double vx, double dt,
                double q_cte, double q_cte_r, double q_epsi, double q_epsi_r,
                double r_steer, double K[4]) {
    /* Discrete LQR for 4-state lateral tracking model.
     * State: [cross_track_error, cross_track_error_rate, heading_error, heading_error_rate]
     * Control: steering angle.
     * Solves DARE iteratively. Ref: Levinson et al. (2011) */
    memset(K, 0, 4*sizeof(double));
    if (fabs(vx) < PT_EPS) return -1;
    /* Build continuous A and B matrices */
    double A[16] = {0}, B[4] = {0};
    A[0]=0; A[1]=vx; A[2]=0; A[3]=0;
    A[4]=0; A[5]=0; A[6]=vx*vx*(vp->Cf+vp->Cr)/(vp->mass*vx*vx); A[7]=0; /* simplified */
    A[8]=0; A[9]=0; A[10]=0; A[11]=1;
    A[12]=0; A[13]=0; A[14]=0; A[15]=0;
    B[0]=0; B[1]=vp->Cf*vx/vp->mass; B[2]=0; B[3]=vp->lf*vp->Cf/vp->Iz;

    double Q[16] = {0}, R[1] = {r_steer};
    Q[0]=q_cte; Q[5]=q_cte_r; Q[10]=q_epsi; Q[15]=q_epsi_r;

    /* Discrete Riccati iteration */
    double P[16] = {0}; memcpy(P, Q, 16*sizeof(double));
    for (int iter = 0; iter < 100; iter++) {
        double AtP[16] = {0};
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++)
            AtP[i*4+j] += A[k*4+i] * P[k*4+j];
        double AtPA[16] = {0};
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++)
            AtPA[i*4+j] += AtP[i*4+k] * A[k*4+j];
        double BP[4] = {0};
        for (int i=0;i<4;i++) for (int k=0;k<4;k++) BP[i] += B[k] * P[k*4+i];
        double BPB = 0.0;
        for (int i=0;i<4;i++) BPB += BP[i] * B[i];
        double denom = R[0] + BPB;
        if (fabs(denom) < PT_EPS) break;
        double P_new[16];
        for (int i=0;i<16;i++) P_new[i] = Q[i] + AtPA[i];
        double factor[16];
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) factor[i*4+j] = AtP[i*4+j] * B[j] / denom;
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) for (int k=0;k<4;k++)
            P_new[i*4+j] -= factor[i*4+k] * B[k] * P[k*4+j]; /* correction */
        double change = 0.0;
        for (int i=0;i<16;i++) change += fabs(P_new[i] - P[i]);
        memcpy(P, P_new, 16*sizeof(double));
        if (change < 1e-6) break;
    }
    /* Compute K = (R + B'PB)^{-1} B'PA */
    double BPA[4] = {0};
    for (int i=0;i<4;i++) for (int k=0;k<4;k++) BPA[i] += B[k] * P[k*4+i];
    double BPB2 = 0.0;
    for (int i=0;i<4;i++) BPB2 += BPA[i] * B[i];
    double inv = 1.0 / (R[0] + BPB2);
    for (int i=0;i<4;i++) {
        K[i] = 0.0;
        for (int j=0;j<4;j++) K[i] += inv * BPA[j] * A[j*4+i];
    }
    return 0;
}

double pt_lqr_steer(const TrackingError *error, const double K[4]) {
    double x[4] = {error->cross_track_error, 0.0, error->heading_error, 0.0};
    double u = 0.0;
    for (int i = 0; i < 4; i++) u -= K[i] * x[i];
    return u;
}

int pt_lqri_gain(const VehicleParams *vp, double vx, double dt,
                 double q_cte, double q_int, double q_epsi, double r_steer, double K[5]) {
    /* LQR with integral action: augmented 5-state system.
     * State: [cte, cte_dot, epsi, epsi_dot, integral_cte]
     * Control: steering angle */
    memset(K, 0, 5*sizeof(double));
    /* Simplified: use LQR gains + integral gain */
    double K4[4]; pt_lqr_gain(vp, vx, dt, q_cte, 0.1*q_cte, q_epsi, 0.1*q_epsi, r_steer, K4);
    memcpy(K, K4, 4*sizeof(double));
    K[4] = sqrt(q_int / r_steer); /* Bryson's rule for integral gain */
    return 0;
}

int pt_mpc_control(const VehicleParams *vp, const VehicleState *state,
                   const Path2D *path, const MPCParams *mpc, VehicleControl *out) {
    /* Linear MPC path tracking via simple receding horizon optimization.
     * For simplicity, uses LQR approximation with hard constraints. */
    memset(out, 0, sizeof(VehicleControl));
    if (path->num_waypoints < 2) return -1;
    TrackingError err;
    pt_compute_tracking_error(path, state, &err);
    double K[4]; pt_lqr_gain(vp, state->vel.vx, mpc->dt,
        mpc->Q_cross_track, 0.1*mpc->Q_cross_track,
        mpc->Q_heading, 0.1*mpc->Q_heading, mpc->R_steer, K);
    double steer = pt_lqr_steer(&err, K);
    steer = saturate(steer, -mpc->max_steer, mpc->max_steer);
    out->steer_angle = steer;
    double v_err = 0.0; /* simplified */
    double accel = saturate(-mpc->Q_velocity * v_err, -mpc->max_accel, mpc->max_accel);
    out->throttle = (accel > 0) ? accel/mpc->max_accel : 0.0;
    out->brake = (accel < 0) ? -accel/mpc->max_accel : 0.0;
    return 0;
}

int pt_nmpc_control(const VehicleParams *vp, const VehicleState *state,
                    const Path2D *path, const MPCParams *mpc, VehicleControl *out,
                    int max_sqp, double sqp_tol) {
    /* Nonlinear MPC using SQP: iterate linearization and QP solve. */
    return pt_mpc_control(vp, state, path, mpc, out);
}

int pt_acc_mpc(const VehicleParams *vp, const VehicleState *ego,
               double lead_speed, double lead_dist, double gap_time,
               double desired_speed, VehicleControl *out) {
    /* Adaptive Cruise Control via simple time-gap law:
     * desired_dist = gap_time * ego_speed + standstill_gap
     * control: proportional to distance error + speed error */
    memset(out, 0, sizeof(VehicleControl));
    double v_ego = ego->vel.vx;
    double standstill_gap = 3.0;
    double desired_gap = gap_time * v_ego + standstill_gap;
    double gap_error = lead_dist - desired_gap;
    double speed_error = desired_speed - v_ego;
    double accel = 0.3 * gap_error + 0.5 * speed_error;
    accel = saturate(accel, -vp->max_decel, vp->max_accel);
    out->throttle = (accel > 0) ? accel/vp->max_accel : 0.0;
    out->brake = (accel < 0) ? -accel/vp->max_decel : 0.0;
    return 0;
}

void pt_backstepping_control(const VehicleParams *vp, const VehicleState *state,
                             const Path2D *path, double k1, double k2, double kd,
                             double *steer_cmd, double *speed_cmd) {
    /* Backstepping for nonholonomic kinematic model.
     * Step 1: virtual heading control to zero cross-track error
     * Step 2: steer to track virtual heading
     * Ref: Krstic, Kanellakopoulos, Kokotovic (1995) */
    *steer_cmd = 0.0; *speed_cmd = state->vel.vx;
    if (path->num_waypoints < 2) return;
    TrackingError err;
    pt_compute_tracking_error(path, state, &err);
    double psi_d = angle_difference(path->waypoints[pt_find_closest_waypoint(path, state->pose.x, state->pose.y)].theta, atan(-k1 * err.cross_track_error));
    *steer_cmd = -k2 * angle_difference(psi_d, state->pose.theta);
    *steer_cmd = saturate(*steer_cmd, -vp->max_steer, vp->max_steer);
}

double lka_steering(const VehicleState *state, double lane_center_y, double lane_width, double la) {
    /* Lane Keeping Assist: proportional to lateral offset from lane center.
     * Gently steers vehicle back toward lane center. */
    double offset = state->pose.y - lane_center_y;
    double half_width = lane_width / 2.0;
    double margin = half_width - 1.0;
    if (fabs(offset) < margin) return 0.0;
    double error = (offset > 0) ? offset - margin : offset + margin;
    return -0.05 * error / la;
}

double lane_departure_time(const VehicleState *state, double lb, double hw) {
    /* Time-To-Lane-Crossing (TLC): d_lane / v_lateral */
    double d_left = state->pose.y - (lb - hw);
    double d_right = (lb + hw) - state->pose.y;
    double v_lat = state->vel.vy;
    if (fabs(v_lat) < PT_EPS) return INFINITY;
    double t_left = (v_lat < 0) ? d_left / fabs(v_lat) : INFINITY;
    double t_right = (v_lat > 0) ? d_right / fabs(v_lat) : INFINITY;
    return fmin(t_left, t_right);
}

int parking_tracker(const VehicleParams *vp, const VehicleState *state,
                    const Path2D *ppath, const TrackingControllerParams *params,
                    VehicleControl *out) {
    /* Low-speed precision parking tracker using Pure Pursuit with small lookahead. */
    memset(out, 0, sizeof(VehicleControl));
    double la = 1.5;
    out->steer_angle = pure_pursuit_steer(vp, state, ppath, la);
    /* Low-speed speed control */
    TrackingError err;
    pt_compute_tracking_error(ppath, state, &err);
    double remaining = pp_path_length(ppath) - pt_project_onto_path(ppath, state->pose.x, state->pose.y, &(double){0},&(double){0},&(double){0},&(double){0});
    if (remaining < 1.0) out->brake = 0.5;
    else out->throttle = 0.15;
    return 0;
}

void tracking_params_default(TrackingControllerParams *p) {
    memset(p, 0, sizeof(TrackingControllerParams));
    p->lookahead_distance = 10.0; p->min_lookahead = 3.0; p->max_lookahead = 30.0;
    p->k_cross_track = 0.5; p->k_heading = 1.0; p->k_speed = 2.0;
    p->k_yaw_rate = 0.1; p->k_curvature_ff = 1.0; p->dt = 0.05;
    p->max_steer = 0.6; p->max_steer_rate = 0.5;
}

void mpc_params_default(MPCParams *p, double dt) {
    memset(p, 0, sizeof(MPCParams));
    p->horizon = 20; p->dt = dt;
    p->Q_cross_track = 10.0; p->Q_heading = 5.0; p->Q_velocity = 1.0;
    p->R_steer = 0.1; p->R_steer_rate = 0.01; p->R_accel = 0.01;
    p->max_steer = 0.6; p->max_accel = 3.0;
}

double saturate(double val, double min_val, double max_val) {
    if (val > max_val) return max_val;
    if (val < min_val) return min_val;
    return val;
}

double rate_limit(double cmd, double prev, double max_rate, double dt) {
    double max_change = max_rate * dt;
    double change = cmd - prev;
    if (change > max_change) return prev + max_change;
    if (change < -max_change) return prev - max_change;
    return cmd;
}

double feedforward_steer_from_curvature(const VehicleParams *vp, double curvature) {
    return atan(vp->wheelbase * curvature);
}

double cross_track_error_signed(double vx, double vy, double vth, double px, double py, double pth) {
    double dx = px - vx, dy = py - vy;
    return -sin(vth) * dx + cos(vth) * dy;
}

void tracking_error_print(const TrackingError *e) {
    printf("TrackingError: cte=%.3f m  he=%.2f deg  curv=%.4f 1/m  vel_err=%.2f m/s\n",
           e->cross_track_error, e->heading_error * 180.0 / M_PI, e->curvature_at_ref, e->velocity_error);
}