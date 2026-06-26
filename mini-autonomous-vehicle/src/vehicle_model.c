/**
 * @file vehicle_model.c
 * @brief Vehicle dynamics models for autonomous driving
 * Implements: kinematic/dynamic bicycle, four-wheel, Pacejka tire,
 * SE(2) transforms, RK4 integration, Jacobians for linearization.
 */
#include "vehicle_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* =========================================================================
 * L2: Vehicle dynamics quantities
 * ========================================================================= */

double vehicle_understeer_gradient(const VehicleParams *p) {
    if (fabs(p->Cf) < VM_EPS || fabs(p->Cr) < VM_EPS || fabs(p->wheelbase) < VM_EPS) return 0.0;
    return (p->mass / p->wheelbase) * (p->lr / p->Cf - p->lf / p->Cr);
}

double vehicle_sideslip(const VehicleState *s) {
    if (fabs(s->vel.vx) < VM_EPS) return (s->vel.vy > 0.0) ? M_PI/2.0 : -M_PI/2.0;
    return atan2(s->vel.vy, s->vel.vx);
}

double vehicle_yaw_rate_gain(const VehicleParams *p, double vx) {
    if (fabs(p->wheelbase) < VM_EPS) return 0.0;
    double Kus = vehicle_understeer_gradient(p);
    double denom = p->wheelbase + Kus * vx * vx / VM_G;
    if (fabs(denom) < VM_EPS) return 1e10;
    return vx / denom;
}

double vehicle_lateral_accel(const VehicleState *s) {
    return s->vel.vx * s->vel.omega;
}

double vehicle_curvature_from_steer(const VehicleParams *p, double vx, double delta) {
    if (fabs(p->wheelbase) < VM_EPS) return 0.0;
    double Kus = vehicle_understeer_gradient(p);
    double denom = p->wheelbase + Kus * vx * vx / VM_G;
    if (fabs(denom) < VM_EPS) return 0.0;
    return delta / denom;
}

double vehicle_turn_radius(const VehicleParams *p, double vx, double delta) {
    double kappa = vehicle_curvature_from_steer(p, vx, delta);
    if (fabs(kappa) < VM_EPS) return 1e10;
    return 1.0 / kappa;
}

double vehicle_critical_speed(const VehicleParams *p) {
    double Kus = vehicle_understeer_gradient(p);
    if (Kus >= 0.0) return INFINITY;
    double arg = -VM_G * p->wheelbase / Kus;
    return (arg > 0.0) ? sqrt(arg) : INFINITY;
}

double vehicle_characteristic_speed(const VehicleParams *p) {
    double Kus = vehicle_understeer_gradient(p);
    if (Kus <= 0.0) return INFINITY;
    double arg = VM_G * p->wheelbase / Kus;
    return (arg > 0.0) ? sqrt(arg) : INFINITY;
}

void ackermann_steering(double wheelbase, double track, double turn_radius,
                        double *delta_inner, double *delta_outer) {
    if (fabs(turn_radius) < VM_EPS) { *delta_inner = 0.0; *delta_outer = 0.0; return; }
    double h = track / 2.0;
    *delta_inner = atan(wheelbase / (turn_radius - h));
    *delta_outer = atan(wheelbase / (turn_radius + h));
}

double tire_slip_angle(double vx, double vy, double omega, double l, double steer) {
    if (fabs(vx) < VM_EPS) return steer;
    return steer - atan2(vy + l * omega, vx);
}

double pacejka_magic_formula(const PacejkaParams *params, double alpha) {
    double x = alpha + params->Sh;
    double Bx = params->B * x;
    double term = Bx - params->E * (Bx - atan(Bx));
    return params->D * sin(params->C * atan(term)) + params->Sv;
}

double linear_tire_force(double cornering_stiffness, double slip_angle) {
    return -cornering_stiffness * slip_angle;
}

double max_lateral_accel(double friction_coeff) { return friction_coeff * VM_G; }

double lateral_load_transfer(const VehicleParams *p, double ay) {
    if (fabs(p->track_width) < VM_EPS) return 0.0;
    return p->mass * fabs(ay) * p->cog_height / p->track_width;
}

/* =========================================================================
 * L3: SE(2) transforms
 * ========================================================================= */

void body_to_inertial(const VehiclePose2D *pose, double bx, double by,
                      double *ix, double *iy) {
    double c = cos(pose->theta), s = sin(pose->theta);
    *ix = c * bx - s * by + pose->x;
    *iy = s * bx + c * by + pose->y;
}

void inertial_to_body(const VehiclePose2D *pose, double ix, double iy,
                      double *bx, double *by) {
    double dx = ix - pose->x, dy = iy - pose->y;
    double c = cos(pose->theta), s = sin(pose->theta);
    *bx =  c * dx + s * dy;
    *by = -s * dx + c * dy;
}

VehiclePose2D pose_compose(const VehiclePose2D *a, const VehiclePose2D *b) {
    VehiclePose2D r;
    double c = cos(a->theta), s = sin(a->theta);
    r.x = a->x + c * b->x - s * b->y;
    r.y = a->y + s * b->x + c * b->y;
    r.theta = normalize_angle(a->theta + b->theta);
    return r;
}

VehiclePose2D pose_inverse(const VehiclePose2D *p) {
    VehiclePose2D inv;
    double c = cos(p->theta), s = sin(p->theta);
    inv.x = -c * p->x - s * p->y;
    inv.y =  s * p->x - c * p->y;
    inv.theta = normalize_angle(-p->theta);
    return inv;
}

VehiclePose2D pose_between(const VehiclePose2D *from, const VehiclePose2D *to) {
    VehiclePose2D inv = pose_inverse(from);
    return pose_compose(&inv, to);
}

void rotation_matrix_2d(double theta, double R[4]) {
    R[0] = cos(theta); R[1] = -sin(theta);
    R[2] = sin(theta); R[3] =  cos(theta);
}

void rotate_point_2d(double theta, double x, double y, double *rx, double *ry) {
    double c = cos(theta), s = sin(theta);
    *rx = c * x - s * y; *ry = s * x + c * y;
}

void se2_adjoint(const VehiclePose2D *pose, const VehicleVelocity *v_body,
                 double *dx, double *dy, double *dtheta) {
    double c = cos(pose->theta), s = sin(pose->theta);
    *dx = c * v_body->vx - s * v_body->vy;
    *dy = s * v_body->vx + c * v_body->vy;
    *dtheta = v_body->omega;
}

double normalize_angle(double angle) {
    angle = fmod(angle, 2.0 * M_PI);
    if (angle > M_PI) angle -= 2.0 * M_PI;
    else if (angle < -M_PI) angle += 2.0 * M_PI;
    return angle;
}

double angle_difference(double a, double b) { return normalize_angle(a - b); }

/* =========================================================================
 * L4: Equations of motion
 * ========================================================================= */

void kinematic_bicycle_deriv(const VehicleState *s, const VehicleControl *u,
                             VehicleState *dsdt) {
    memset(dsdt, 0, sizeof(VehicleState));
    double v = s->vel.vx, steer = u->steer_angle;
    double beta = atan(0.5 * tan(steer));
    dsdt->pose.x = v * cos(s->pose.theta + beta);
    dsdt->pose.y = v * sin(s->pose.theta + beta);
    dsdt->pose.theta = v * cos(beta) * tan(steer) / 2.7;
    dsdt->vel.vx = s->ax;
    dsdt->vel.omega = dsdt->pose.theta;
    dsdt->delta = steer;
}

void dynamic_bicycle_2dof_deriv(const VehicleParams *p, double vx,
                                 double vy, double omega, double delta,
                                 double *dvy_dt, double *domega_dt) {
    if (fabs(vx) < VM_EPS) { *dvy_dt = 0.0; *domega_dt = 0.0; return; }
    double af = (vy + p->lf * omega) / vx - delta;
    double ar = (vy - p->lr * omega) / vx;
    double Fyf = -p->Cf * af, Fyr = -p->Cr * ar;
    *dvy_dt = (Fyf + Fyr) / p->mass - vx * omega;
    *domega_dt = (p->lf * Fyf - p->lr * Fyr) / p->Iz;
}

void dynamic_bicycle_full(const VehicleParams *p, const VehicleState *s,
                          const VehicleControl *u, VehicleState *dsdt) {
    memset(dsdt, 0, sizeof(VehicleState));
    double vx = s->vel.vx, vy = s->vel.vy, omega = s->vel.omega;
    double steer = u->steer_angle;
    double dvy_dt, domega_dt;
    dynamic_bicycle_2dof_deriv(p, vx, vy, omega, steer, &dvy_dt, &domega_dt);
    double Fp = u->throttle * p->max_accel * p->mass;
    double Fb = -u->brake * p->max_decel * p->mass;
    double vs = (vx > 0.0) ? 1.0 : ((vx < 0.0) ? -1.0 : 0.0);
    double Fd = -0.5 * 1.225 * p->drag_coeff * p->frontal_area * vx * fabs(vx);
    double Fr = -p->rolling_resist * p->mass * VM_G * vs;
    double dvx_dt = (Fp + Fb + Fd + Fr) / p->mass + vy * omega;
    double c = cos(s->pose.theta), si = sin(s->pose.theta);
    dsdt->pose.x = c * vx - si * vy;
    dsdt->pose.y = si * vx + c * vy;
    dsdt->pose.theta = omega;
    dsdt->vel.vx = dvx_dt; dsdt->vel.vy = dvy_dt; dsdt->vel.omega = domega_dt;
    dsdt->delta = steer; dsdt->ax = dvx_dt;
}

void four_wheel_model(const VehicleParams *p, const VehicleState *s,
                      const VehicleControl *u,
                      double wheel_forces[4], VehicleState *dsdt) {
    memset(dsdt, 0, sizeof(VehicleState));
    double L = p->wheelbase, t = p->track_width, h = p->cog_height;
    double ax = s->ax, ay = vehicle_lateral_accel(s);
    double m = p->mass, g = VM_G, lf = p->lf, lr = p->lr;
    double Fsf = m*g*lr/(2.0*L), Fsr = m*g*lf/(2.0*L);
    double dFl = m*ax*h/(2.0*L);
    double dFf = (fabs(t)>VM_EPS) ? m*ay*h*lr/(L*t) : 0.0;
    double dFr = (fabs(t)>VM_EPS) ? m*ay*h*lf/(L*t) : 0.0;
    double Fz[4] = {Fsf-dFl-dFf, Fsf-dFl+dFf, Fsr+dFl-dFr, Fsr+dFl+dFr};
    for (int i = 0; i < 4; i++) {
        if (Fz[i] < 0.0) Fz[i] = 0.0;
        wheel_forces[i] = Fz[i] * 0.85;
    }
    double v = sqrt(s->vel.vx*s->vel.vx + s->vel.vy*s->vel.vy);
    double net = u->throttle*p->max_accel*m - u->brake*p->max_decel*m
                 - 0.5*1.225*p->drag_coeff*p->frontal_area*v*v
                 - p->rolling_resist*m*g;
    dsdt->vel.vx = net/m;
    dsdt->pose.x = s->vel.vx; dsdt->pose.y = s->vel.vy;
}

void point_mass_model(const VehicleState *s, double accel, VehicleState *dsdt) {
    memset(dsdt, 0, sizeof(VehicleState));
    dsdt->pose.x = s->vel.vx; dsdt->vel.vx = accel;
}

/* =========================================================================
 * L5: Integration & Jacobians
 * ========================================================================= */

void vehicle_integrate_euler(VehicleState *s, const VehicleState *dsdt, double dt) {
    s->pose.x += dsdt->pose.x*dt; s->pose.y += dsdt->pose.y*dt;
    s->pose.theta += dsdt->pose.theta*dt; s->vel.vx += dsdt->vel.vx*dt;
    s->vel.vy += dsdt->vel.vy*dt; s->vel.omega += dsdt->vel.omega*dt;
    s->delta = dsdt->delta; s->ax = dsdt->ax;
    s->pose.theta = normalize_angle(s->pose.theta);
}

void vehicle_integrate_rk4(void (*deriv)(const VehicleState*, const VehicleControl*, VehicleState*),
                           const VehicleParams *p, VehicleState *s,
                           const VehicleControl *u, double dt) {
    (void)p;
    VehicleState k1, k2, k3, k4, tmp;
    deriv(s, u, &k1);
    memcpy(&tmp, s, sizeof(VehicleState)); vehicle_integrate_euler(&tmp, &k1, dt/2); deriv(&tmp, u, &k2);
    memcpy(&tmp, s, sizeof(VehicleState)); vehicle_integrate_euler(&tmp, &k2, dt/2); deriv(&tmp, u, &k3);
    memcpy(&tmp, s, sizeof(VehicleState)); vehicle_integrate_euler(&tmp, &k3, dt); deriv(&tmp, u, &k4);
    s->pose.x += dt/6*(k1.pose.x + 2*k2.pose.x + 2*k3.pose.x + k4.pose.x);
    s->pose.y += dt/6*(k1.pose.y + 2*k2.pose.y + 2*k3.pose.y + k4.pose.y);
    s->pose.theta += dt/6*(k1.pose.theta + 2*k2.pose.theta + 2*k3.pose.theta + k4.pose.theta);
    s->vel.vx += dt/6*(k1.vel.vx + 2*k2.vel.vx + 2*k3.vel.vx + k4.vel.vx);
    s->vel.vy += dt/6*(k1.vel.vy + 2*k2.vel.vy + 2*k3.vel.vy + k4.vel.vy);
    s->vel.omega += dt/6*(k1.vel.omega + 2*k2.vel.omega + 2*k3.vel.omega + k4.vel.omega);
    s->pose.theta = normalize_angle(s->pose.theta);
}

void kinematic_bicycle_jacobian_state(const VehicleState *s,
                                       const VehicleControl *u, double dt, double A[9]) {
    double v = s->vel.vx, th = s->pose.theta; (void)u;
    memset(A, 0, 9*sizeof(double));
    A[0]=1.0; A[4]=1.0; A[8]=1.0;
    A[2] = -v*sin(th)*dt; A[5] = v*cos(th)*dt;
}

void kinematic_bicycle_jacobian_control(const VehicleState *s,
                                         const VehicleControl *u, double dt, double B[6]) {
    double v = s->vel.vx, th = s->pose.theta, delta = u->steer_angle;
    memset(B, 0, 6*sizeof(double));
    B[0]=cos(th)*dt; B[2]=sin(th)*dt; B[4]=tan(delta)/2.7*dt;
    double cd = cos(delta);
    if (fabs(cd) > VM_EPS) B[5] = v*dt/(2.7*cd*cd);
}

void vehicle_linearize(const VehicleParams *p, const VehicleState *s_op,
                       const VehicleControl *u_op, double dt,
                       double A[16], double B[8]) {
    double vx = s_op->vel.vx;
    (void)s_op->vel.vy; (void)s_op->vel.omega; (void)u_op->steer_angle;
    memset(A, 0, 16*sizeof(double)); memset(B, 0, 8*sizeof(double));
    if (fabs(vx) < VM_EPS) { A[0]=A[5]=A[10]=A[15]=1.0; return; }
    double mi = 1.0/p->mass, Ii = 1.0/p->Iz;
    double a11 = -(p->Cf+p->Cr)*mi/vx;
    double a12 = -(p->lf*p->Cf - p->lr*p->Cr)*mi/vx - vx;
    double a21 = -(p->lf*p->Cf - p->lr*p->Cr)*Ii/vx;
    double a22 = -(p->lf*p->lf*p->Cf + p->lr*p->lr*p->Cr)*Ii/vx;
    A[0]=1+dt*a11; A[1]=dt*a12;  A[2]=0;     A[3]=0;
    A[4]=dt*a21;   A[5]=1+dt*a22; A[6]=0;     A[7]=0;
    A[8]=dt;       A[9]=0;        A[10]=1;    A[11]=dt*vx;
    A[12]=0;       A[13]=dt;      A[14]=0;    A[15]=1;
    B[0]=dt*p->Cf*mi; B[1]=dt*p->lf*p->Cf*Ii;
}

void dynamic_bicycle_jacobian(const VehicleParams *p, double vx,
                               double vy, double omega, double delta,
                               double A[4], double B[2]) {
    (void)vy; (void)omega; (void)delta;
    if (fabs(vx) < VM_EPS) { memset(A,0,4*sizeof(double)); A[0]=A[3]=1.0; B[0]=B[1]=0.0; return; }
    double mi = 1.0/p->mass, Ii = 1.0/p->Iz;
    A[0]=-(p->Cf+p->Cr)*mi/vx;
    A[1]=-(p->lf*p->Cf - p->lr*p->Cr)*mi/vx - vx;
    A[2]=-(p->lf*p->Cf - p->lr*p->Cr)*Ii/vx;
    A[3]=-(p->lf*p->lf*p->Cf + p->lr*p->lr*p->Cr)*Ii/vx;
    B[0]=p->Cf*mi; B[1]=p->lf*p->Cf*Ii;
}

void vehicle_path_derivative(const VehicleState *s, double *dx, double *dy) {
    double c = cos(s->pose.theta), si = sin(s->pose.theta);
    *dx = c*s->vel.vx - si*s->vel.vy; *dy = si*s->vel.vx + c*s->vel.vy;
}

double effective_wheelbase(const VehicleParams *p, double vx, double ay) {
    (void)ay;
    double Kus = vehicle_understeer_gradient(p);
    return p->wheelbase + Kus*vx*vx/VM_G;
}

/* =========================================================================
 * L6: Canonical vehicle configurations
 * ========================================================================= */

VehicleParams vehicle_params_compact_car(void) {
    /* Toyota Camry-like. Ref: Rajamani (2012) Table 2.1 */
    VehicleParams p; memset(&p, 0, sizeof(VehicleParams));
    p.mass=1500; p.Iz=2500; p.lf=1.2; p.lr=1.5; p.wheelbase=2.7;
    p.track_width=1.55; p.Cf=80000; p.Cr=80000;
    p.max_steer=0.6; p.max_steer_rate=0.5; p.max_accel=3.0;
    p.max_decel=8.0; p.max_speed=50; p.steering_ratio=16;
    p.cog_height=0.55; p.drag_coeff=0.30; p.frontal_area=2.2; p.rolling_resist=0.015;
    return p;
}

VehicleParams vehicle_params_sports_sedan(void) {
    /* BMW 3-series-like: lower CG, stiffer chassis */
    VehicleParams p = vehicle_params_compact_car();
    p.mass=1600; p.Iz=2800; p.lf=1.3; p.lr=1.55; p.wheelbase=2.85;
    p.track_width=1.58; p.Cf=100000; p.Cr=110000;
    p.max_steer=0.65; p.max_speed=70; p.cog_height=0.50;
    return p;
}

VehicleParams vehicle_params_race_car(void) {
    /* Formula-style: very low CG, high power/weight, high cornering stiffness */
    VehicleParams p; memset(&p, 0, sizeof(VehicleParams));
    p.mass=750; p.Iz=1200; p.lf=1.5; p.lr=1.2; p.wheelbase=2.7;
    p.track_width=1.8; p.Cf=150000; p.Cr=180000;
    p.max_steer=0.45; p.max_steer_rate=0.8; p.max_accel=10.0;
    p.max_decel=20.0; p.max_speed=90; p.steering_ratio=10;
    p.cog_height=0.30; p.drag_coeff=0.70; p.frontal_area=1.5; p.rolling_resist=0.025;
    return p;
}

VehicleParams vehicle_params_heavy_truck(void) {
    /* 18-wheeler tractor: high mass, high inertia, long wheelbase */
    VehicleParams p; memset(&p, 0, sizeof(VehicleParams));
    p.mass=8000; p.Iz=40000; p.lf=2.0; p.lr=3.5; p.wheelbase=5.5;
    p.track_width=2.0; p.Cf=200000; p.Cr=300000;
    p.max_steer=0.5; p.max_steer_rate=0.3; p.max_accel=1.5;
    p.max_decel=5.0; p.max_speed=30; p.steering_ratio=20;
    p.cog_height=1.0; p.drag_coeff=0.65; p.frontal_area=8.0; p.rolling_resist=0.008;
    return p;
}

VehicleParams vehicle_params_urban_shuttle(void) {
    /* Low-speed autonomous shuttle (Local Motors Olli-like) */
    VehicleParams p; memset(&p, 0, sizeof(VehicleParams));
    p.mass=1200; p.Iz=1800; p.lf=1.0; p.lr=1.1; p.wheelbase=2.1;
    p.track_width=1.45; p.Cf=60000; p.Cr=60000;
    p.max_steer=0.7; p.max_steer_rate=0.4; p.max_accel=2.0;
    p.max_decel=6.0; p.max_speed=12; p.steering_ratio=14;
    p.cog_height=0.45; p.drag_coeff=0.40; p.frontal_area=3.0; p.rolling_resist=0.012;
    return p;
}

PacejkaParams pacejka_passenger_tire(void) {
    /* Typical Pacejka MF parameters for passenger car tire. Ref: Pacejka (2012) App.3 */
    PacejkaParams pp;
    pp.B=10.0; pp.C=1.9; pp.D=1.0; pp.E=0.97; pp.Sv=0.0; pp.Sh=0.0; pp.mu=0.85;
    return pp;
}

double road_friction_dry_asphalt(void) { return 0.85; }
double road_friction_wet_asphalt(void) { return 0.60; }
double road_friction_snow(void) { return 0.30; }
double road_friction_ice(void) { return 0.10; }

void tire_friction_circle(double *Fx, double *Fy, double Fz, double mu) {
    /* Kamm circle: sqrt(Fx^2+Fy^2) <= mu*Fz */
    double maxf = mu * Fz;
    double comb = sqrt((*Fx)*(*Fx) + (*Fy)*(*Fy));
    if (comb > maxf && comb > VM_EPS) {
        double s = maxf / comb;
        *Fx *= s; *Fy *= s;
    }
}

void combined_slip_forces(double kappa, double alpha, double Fz,
                          const PacejkaParams *p, double *Fx, double *Fy) {
    /* Combined slip via friction ellipse coupling. Ref: Pacejka (2012) Ch.4.3.3 */
    double mu = p->mu, By = p->B, Cy = p->C, Ey = p->E;
    double Bx=12.0, Cx=1.65, Dx=mu*Fz, Ex=-1.0;
    double Bxk = Bx*kappa;
    double Fx0 = Dx*sin(Cx*atan(Bxk - Ex*(Bxk - atan(Bxk))));
    double xa = alpha + p->Sh, Bya = By*xa;
    double Fy0 = mu*Fz*sin(Cy*atan(Bya - Ey*(Bya - atan(Bya))));
    double sx = fabs(kappa)/(1.0+fabs(kappa));
    double ac = fmax(-1.5, fmin(1.5, alpha));
    double sy = fabs(tan(ac))/(1.0+fabs(tan(ac)));
    double sigma = sqrt(sx*sx + sy*sy);
    if (sigma > 1.0 && sigma > VM_EPS) {
        double inv = 1.0/sigma;
        *Fx = Fx0*sx*inv; *Fy = Fy0*sy*inv;
    } else { *Fx = Fx0; *Fy = Fy0; }
}

/* =========================================================================
 * Utility functions
 * ========================================================================= */

double vehicle_kinetic_energy(const VehicleParams *p, const VehicleState *s) {
    double v2 = s->vel.vx*s->vel.vx + s->vel.vy*s->vel.vy;
    return 0.5*p->mass*v2 + 0.5*p->Iz*s->vel.omega*s->vel.omega;
}

double vehicle_potential_energy(const VehicleParams *p, double grade, double distance) {
    return p->mass * VM_G * grade * distance;
}

double tractive_force_required(const VehicleParams *p, const VehicleState *s,
                               double grade, double accel_cmd) {
    double v = sqrt(s->vel.vx*s->vel.vx + s->vel.vy*s->vel.vy);
    double Fd = 0.5*1.225*p->drag_coeff*p->frontal_area*v*v;
    double ga = atan(grade);
    double Fg = p->mass*VM_G*sin(ga);
    double Fr = p->rolling_resist*p->mass*VM_G*cos(ga);
    return p->mass*accel_cmd + Fd + Fr + Fg;
}

void wheel_speeds(const VehicleParams *p, const VehicleState *s, double ws[4]) {
    double vx = s->vel.vx, omega = s->vel.omega, ht = p->track_width/2.0;
    ws[0]=vx - omega*ht; ws[1]=vx + omega*ht;
    ws[2]=vx - omega*ht; ws[3]=vx + omega*ht;
    double steer = s->delta;
    if (fabs(steer) > VM_EPS) {
        double R = p->wheelbase / tan(fabs(steer));
        if (fabs(R) > VM_EPS) {
            double ri = (R - ht)/R, ro = (R + ht)/R;
            if (steer > 0.0) { ws[0]*=ri; ws[1]*=ro; }
            else { ws[0]*=ro; ws[1]*=ri; }
        }
    }
}

int vehicle_params_validate(const VehicleParams *p) {
    if (p->mass <= 0.0 || p->mass > 100000.0) return 0;
    if (p->Iz <= 0.0) return 0;
    if (p->lf <= 0.0 || p->lr <= 0.0) return 0;
    if (p->wheelbase <= 0.0) return 0;
    if (fabs(p->lf + p->lr - p->wheelbase) > 0.1) return 0;
    if (p->track_width <= 0.0) return 0;
    if (p->Cf <= 0.0 || p->Cr <= 0.0) return 0;
    if (p->cog_height < 0.0 || p->cog_height > 3.0) return 0;
    return 1;
}

void vehicle_state_print(const VehicleState *s) {
    printf("VehicleState: pos=(%.2f,%.2f) heading=%.1f deg | "
           "v=(%.2f,%.2f) omega=%.3f | steer=%.1f deg ax=%.2f\n",
           s->pose.x, s->pose.y, s->pose.theta*180.0/M_PI,
           s->vel.vx, s->vel.vy, s->vel.omega,
           s->delta*180.0/M_PI, s->ax);
}