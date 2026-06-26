/**
 * @file vehicle_dynamics.c
 * @brief Vehicle dynamics models ? bicycle model, four-wheel, tire forces.
 *
 * L1: BicycleModel, FourWheelModel, TireContact structs implemented
 * L2: Vehicle body dynamics, tire-road interaction
 * L3: State-space A/B matrices for bicycle model, Jacobian linearization
 * L4: Newton-Euler equations, Pacejka Magic Formula, Coulomb friction
 * L5: RK4 integration for vehicle state, coordinate frames
 * L6: Bicycle model as canonical vehicle dynamics problem
 *
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", 2nd ed., 2012
 * Ref: H. Pacejka, "Tire and Vehicle Dynamics", 3rd ed., 2012
 * Ref: T. Gillespie, "Fundamentals of Vehicle Dynamics", SAE 1992
 */
#include "vehicle_dynamics.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* =========================================================================
 * Bicycle Model ? linear lateral dynamics
 * ========================================================================= */

void bicycle_model_init(BicycleModel *bike, const VehicleParams *vp, double Cf,
                        double Cr, double Vx) {
    if (!bike || !vp) return;
    bike->Cf = Cf;
    bike->Cr = Cr;
    bike->lf = vp->cg_front_dist;
    bike->lr = vp->cg_rear_dist;
    bike->m = vp->mass;
    bike->Iz = vp->yaw_inertia;
    bike->Vx = (Vx > 0.1) ? Vx : 0.1; /* avoid division by zero */

    /* Build A matrix: 2x2
     * A[0][0] = -(Cf+Cr)/(m*Vx)
     * A[0][1] = -(lf*Cf - lr*Cr)/(m*Vx) - Vx
     * A[1][0] = -(lf*Cf - lr*Cr)/(Iz*Vx)
     * A[1][1] = -(lf^2*Cf + lr^2*Cr)/(Iz*Vx) */
    double m = bike->m, Iz = bike->Iz, V = bike->Vx;
    double lf = bike->lf, lr = bike->lr;
    bike->ss.num_states = 2;
    bike->ss.num_inputs = 1;
    bike->ss.num_outputs = 2;
    bike->ss.A.rows = 2; bike->ss.A.cols = 2;
    bike->ss.B.rows = 2; bike->ss.B.cols = 1;
    bike->ss.C.rows = 2; bike->ss.C.cols = 2;
    bike->ss.D.rows = 2; bike->ss.D.cols = 1;

    double A_data[4] = {
        -(Cf + Cr) / (m * V),
        -(lf * Cf - lr * Cr) / (m * V) - V,
        -(lf * Cf - lr * Cr) / (Iz * V),
        -(lf * lf * Cf + lr * lr * Cr) / (Iz * V)
    };
    double B_data[2] = { Cf / m, lf * Cf / Iz };
    double C_data[4] = { 1.0, 0.0, 0.0, 1.0 };
    double D_data[2] = { 0.0, 0.0 };

    bike->ss.A.data = (double*)malloc(4 * sizeof(double));
    bike->ss.B.data = (double*)malloc(2 * sizeof(double));
    bike->ss.C.data = (double*)malloc(4 * sizeof(double));
    bike->ss.D.data = (double*)malloc(2 * sizeof(double));
    if (bike->ss.A.data) memcpy(bike->ss.A.data, A_data, 4 * sizeof(double));
    if (bike->ss.B.data) memcpy(bike->ss.B.data, B_data, 2 * sizeof(double));
    if (bike->ss.C.data) memcpy(bike->ss.C.data, C_data, 4 * sizeof(double));
    if (bike->ss.D.data) memcpy(bike->ss.D.data, D_data, 2 * sizeof(double));
}

void bicycle_model_dx(const BicycleModel *bike, const double *x,
                      double delta_f, double *dx) {
    if (!bike || !x || !dx) return;
    /* x[0]=vy, x[1]=wz */
    double m = bike->m, Iz = bike->Iz, Vx = bike->Vx;
    double Cf = bike->Cf, Cr = bike->Cr, lf = bike->lf, lr = bike->lr;
    double vy = x[0], wz = x[1];

    /* d(vy)/dt = -(Cf+Cr)/(m*Vx)*vy + (-(lf*Cf-lr*Cr)/(m*Vx) - Vx)*wz + Cf/m*delta_f */
    dx[0] = -(Cf + Cr) / (m * Vx) * vy
            - ((lf * Cf - lr * Cr) / (m * Vx) + Vx) * wz
            + Cf / m * delta_f;

    /* d(wz)/dt = -(lf*Cf-lr*Cr)/(Iz*Vx)*vy - (lf^2*Cf+lr^2*Cr)/(Iz*Vx)*wz + lf*Cf/Iz*delta_f */
    dx[1] = -(lf * Cf - lr * Cr) / (Iz * Vx) * vy
            - (lf * lf * Cf + lr * lr * Cr) / (Iz * Vx) * wz
            + lf * Cf / Iz * delta_f;
}

/* =========================================================================
 * Pacejka Magic Formula ? the standard tire model
 * ========================================================================= */

double pacejka_fx(double kappa, double Fz, double mu, const PacejkaCoeffs *pc) {
    if (!pc || Fz <= 0.0) return 0.0;
    double B = pc->B, C = pc->C, D = pc->D * Fz * mu, E = pc->E;
    double x = kappa + pc->SH;
    double Bx = B * x;
    /* F = D * sin(C * atan(Bx - E*(Bx - atan(Bx)))) + SV */
    double arg = C * atan(Bx - E * (Bx - atan(Bx)));
    return D * sin(arg) + pc->SV;
}

double pacejka_fy(double alpha, double Fz, double mu, const PacejkaCoeffs *pc) {
    if (!pc || Fz <= 0.0) return 0.0;
    double B = pc->B, C = pc->C, D = pc->D * Fz * mu, E = pc->E;
    double x = alpha + pc->SH;
    double Bx = B * x;
    double arg = C * atan(Bx - E * (Bx - atan(Bx)));
    return D * sin(arg) + pc->SV;
}

void pacejka_combined(double kappa, double alpha, double Fz, double mu,
                      const PacejkaCoeffs *pc, double *Fx_out, double *Fy_out) {
    if (!pc || Fz <= 0.0) {
        if (Fx_out) *Fx_out = 0.0;
        if (Fy_out) *Fy_out = 0.0;
        return;
    }
    /* Pure slip forces */
    double Fx0 = pacejka_fx(kappa, Fz, mu, pc);
    double Fy0 = pacejka_fy(alpha, Fz, mu, pc);

    /* Friction ellipse coupling:
     *   (Fx/Fx_max)^2 + (Fy/Fy_max)^2 <= 1
     * Normalize if outside the ellipse. */
    double Fx_max = mu * Fz;
    double Fy_max = mu * Fz;
    double rho_x = (Fx_max > 1e-6) ? fabs(Fx0) / Fx_max : 0.0;
    double rho_y = (Fy_max > 1e-6) ? fabs(Fy0) / Fy_max : 0.0;
    double rho = sqrt(rho_x * rho_x + rho_y * rho_y);

    if (rho > 1.0 && rho > 1e-9) {
        /* Scale both forces proportionally to stay within friction ellipse */
        double scale = 1.0 / rho;
        if (Fx_out) *Fx_out = Fx0 * scale;
        if (Fy_out) *Fy_out = Fy0 * scale;
    } else {
        if (Fx_out) *Fx_out = Fx0;
        if (Fy_out) *Fy_out = Fy0;
    }
}

/* =========================================================================
 * Linear Tire Model
 * ========================================================================= */

double linear_tire_fy(double alpha, double C_alpha, double Fz, double mu) {
    if (Fz <= 0.0) return 0.0;
    double Fy = C_alpha * alpha; /* sign convention: positive alpha ? positive Fy */
    double Fy_max = mu * Fz;
    if (Fy >  Fy_max) return  Fy_max;
    if (Fy < -Fy_max) return -Fy_max;
    return Fy;
}

/* =========================================================================
 * Slip Angle and Slip Ratio Computation
 * ========================================================================= */

double compute_slip_angle(double vx, double vy, double wz, double l_dist,
                          double steer_angle) {
    /* alpha = delta - atan((vy + l*wz)/vx)
     * l_dist positive for front axle (distance ahead of CG)
     * l_dist negative for rear axle (distance behind CG) */
    double v_lat = vy + l_dist * wz;
    double abs_vx = (fabs(vx) < 0.01) ? (vx >= 0 ? 0.01 : -0.01) : vx;
    return steer_angle - atan2(v_lat, abs_vx);
}

double compute_slip_ratio(double wheel_omega, double wheel_radius,
                          double vx_wheel) {
    /* kappa = (omega*R - vx) / max(|omega*R|, |vx|)
     * Use a small epsilon to avoid division by zero at standstill. */
    double v_roll = wheel_omega * wheel_radius;
    double denom = (fabs(v_roll) > fabs(vx_wheel)) ? fabs(v_roll) : fabs(vx_wheel);
    if (denom < 0.01) denom = 0.01;
    return (v_roll - vx_wheel) / denom;
}

/* =========================================================================
 * Aerodynamic Drag and Rolling Resistance
 * ========================================================================= */

double aero_drag_force(double rho, double Cd, double A, double v) {
    /* F_drag = sign(v) * 0.5 * rho * Cd * A * v^2
     * Always opposes motion. */
    double v2 = v * v;
    return 0.5 * rho * Cd * A * v2 * ((v >= 0) ? 1.0 : -1.0);
}

double rolling_resist_force(double Cr, double m, double g, double slope) {
    /* F_roll = Cr * m * g * cos(slope), always opposes motion. */
    return Cr * m * g * cos(slope);
}

/* =========================================================================
 * Coordinate Transforms
 * ========================================================================= */

void global_to_body_velocity(double vx_global, double vy_global, double yaw,
                             double *vx_body, double *vy_body) {
    /* Body frame B = R_z(yaw)^T * Global frame G
     * [ vx_body ]   [ cos(yaw)  sin(yaw)] [ vx_global ]
     * [ vy_body ] = [-sin(yaw)  cos(yaw)] [ vy_global ] */
    double c = cos(yaw), s = sin(yaw);
    if (vx_body) *vx_body =  c * vx_global + s * vy_global;
    if (vy_body) *vy_body = -s * vx_global + c * vy_global;
}

double steady_state_yaw_rate(double Vx, double delta_f, double lf, double lr,
                             double Kus) {
    /* Yaw rate gain: wz = Vx * delta / (L + Kus * Vx^2)
     * where L = lf + lr, Kus = understeer gradient [rad/(m/s^2)] */
    if (Vx < 0.1) return 0.0;
    double L = lf + lr;
    return Vx * delta_f / (L + Kus * Vx * Vx);
}

double understeer_gradient(double m, double lf, double lr, double Cf, double Cr) {
    /* Kus = Wf/Cf - Wr/Cr where Wf = m*g*lr/L, Wr = m*g*lf/L, L = lf+lr
     * The g cancels out in the difference:
     * Kus = (m*lr)/(Cf*(lf+lr)) - (m*lf)/(Cr*(lf+lr)) */
    if (Cf <= 0.0 || Cr <= 0.0) return 0.0;
    double L = lf + lr;
    return (m * lr) / (Cf * L) - (m * lf) / (Cr * L);
}

/* =========================================================================
 * Four-Wheel Model Initialization and Dynamics
 * ========================================================================= */

void fourwheel_init(FourWheelModel *fw, const VehicleParams *vp) {
    if (!fw || !vp) return;
    fw->params = *vp;
    fw->steer_ratio = 16.0;
    memset(fw->prev_state, 0, sizeof(fw->prev_state));

    /* Initialize all four tires with default Pacejka coefficients */
    int i;
    for (i = 0; i < 4; i++) {
        fw->wheels[i].Fz = vp->mass * 9.81 / 4.0; /* static load */
        fw->wheels[i].slip_ratio = 0.0;
        fw->wheels[i].slip_angle = 0.0;
        fw->wheels[i].camber = 0.0;
        fw->wheels[i].rolling_resistance = vp->rolling_resist;
        /* Default Pacejka coefficients for passenger car tire */
        PacejkaCoeffs *pc = &fw->wheels[i].pacejka;
        pc->B = 10.0;   /* stiffness factor */
        pc->C = 1.9;    /* shape factor */
        pc->D = 1.0;    /* peak factor (scaled by Fz) */
        pc->E = 0.97;    /* curvature factor */
        pc->SH = 0.0;   /* horizontal shift */
        pc->SV = 0.0;   /* vertical shift */
        pc->mu_scale = 1.0;
        pc->Fz_nominal = vp->mass * 9.81 / 4.0;
    }
    fw->tire_model = TIRE_MODEL_PACEJKA_96;
}

/**
 * Helper: compute normal force per wheel accounting for load transfer.
 * Load transfer due to longitudinal acceleration (pitch) and
 * lateral acceleration (roll).
 *   delta_Fz_lon = (m * ax * h) / (2 * wheelbase)
 *   delta_Fz_lat = (m * ay * h) / track_width, split front/rear by CG position
 */
static void compute_wheel_normal_forces(const FourWheelModel *fw, double ax,
                                         double ay, double *Fz) {
    const VehicleParams *p = &fw->params;
    double static_Fz = p->mass * 9.81 / 4.0;
    double h = p->cg_height;
    double m = p->mass;

    /* Longitudinal load transfer: braking ? front load increase */
    double dFz_lon = m * ax * h / (2.0 * (p->cg_front_dist + p->cg_rear_dist));

    /* Lateral load transfer: left turn ? right side load increase */
    double dFz_lat_f = m * ay * h * p->cg_rear_dist /
                       (p->track_width * (p->cg_front_dist + p->cg_rear_dist));
    double dFz_lat_r = m * ay * h * p->cg_front_dist /
                       (p->track_width * (p->cg_front_dist + p->cg_rear_dist));

    /* FL = 0: -dFz_lon (lift on accel), -dFz_lat_f (unload on left turn) */
    Fz[0] = static_Fz - dFz_lon - dFz_lat_f;
    /* FR = 1: -dFz_lon (lift on accel), +dFz_lat_f (load on left turn) */
    Fz[1] = static_Fz - dFz_lon + dFz_lat_f;
    /* RL = 2: +dFz_lon (squat on accel), -dFz_lat_r (unload on left turn) */
    Fz[2] = static_Fz + dFz_lon - dFz_lat_r;
    /* RR = 3: +dFz_lon (squat on accel), +dFz_lat_r (load on left turn) */
    Fz[3] = static_Fz + dFz_lon + dFz_lat_r;

    /* Clamp normal forces to positive values (wheel cannot pull on ground) */
    int i;
    for (i = 0; i < 4; i++) {
        if (Fz[i] < 100.0) Fz[i] = 100.0; /* minimum contact force */
    }
}

void fourwheel_dx(FourWheelModel *fw, const double *x,
                  const ActuatorCmd *cmd, double *dx) {
    if (!fw || !x || !cmd || !dx) return;

    const VehicleParams *p = &fw->params;
    double mu_road = 0.85; /* default dry asphalt */
    double vx  = x[3], vy = x[4], wz = x[5];
    double m   = p->mass;
    double Iz  = p->yaw_inertia;
    double lf  = p->cg_front_dist;
    double lr  = p->cg_rear_dist;
    double tw  = p->track_width;
    double R   = p->tire_radius;

    /* Compute normal forces with load transfer */
    double Fz[4];
    compute_wheel_normal_forces(fw, x[8], x[9], Fz); /* ax, ay from state */

    /* Compute slip angles and forces at each wheel */
    double Fx[4] = {0, 0, 0, 0}, Fy[4] = {0, 0, 0, 0};
    int i;
    double l_dist[4] = { lf, lf, -lr, -lr };
    double track_sign[4] = { -tw/2, tw/2, -tw/2, tw/2 };

    for (i = 0; i < 4; i++) {
        /* Wheel longitudinal velocity (body-frame) */
        double vx_w = vx - track_sign[i] * wz;
        double vy_w = vy + l_dist[i] * wz;

        /* Slip angle and ratio */
        double steer = (i < 2) ? cmd->steer : 0.0;
        double alpha = compute_slip_angle(vx_w, vy_w, wz, l_dist[i], steer);
        fw->wheels[i].slip_angle = alpha;

        double omega = x[10 + i]; /* wheel angular speed from state */
        double kappa = compute_slip_ratio(omega, R, fabs(vx_w) + 0.001);
        fw->wheels[i].slip_ratio = kappa;

        /* Tire forces via Pacejka */
        if (fw->tire_model == TIRE_MODEL_LINEAR) {
            /* Use cornering stiffness ~80kN/rad as default for a sedan tire */
            double C_alpha = 80000.0;
            Fy[i] = linear_tire_fy(alpha, C_alpha, Fz[i], mu_road);
            Fx[i] = kappa * 100000.0; /* simplified linear longitudinal stiffness */
        } else {
            pacejka_combined(kappa, alpha, Fz[i], mu_road,
                            &fw->wheels[i].pacejka, &Fx[i], &Fy[i]);
        }
    }

    /* Vehicle body dynamics (Newton-Euler in body frame) */
    /* d(vx)/dt = (Fx_fl+Fx_fr+Fx_rl+Fx_rr - sin(steer)*(Fy_fl+Fy_fr))/m + vy*wz - drag */
    double Fx_total = Fx[0] + Fx[1] + Fx[2] + Fx[3];
    double Fy_total = Fy[0] + Fy[1] + Fy[2] + Fy[3];

    /* Aerodynamic drag on body */
    double F_drag = aero_drag_force(p->air_density, p->drag_coeff, p->frontal_area, vx);
    double F_roll = rolling_resist_force(p->rolling_resist, m, 9.81, 0.0);

    dx[3] = (Fx_total - F_drag - F_roll) / m + vy * wz;
    dx[4] = Fy_total / m - vx * wz;

    /* d(wz)/dt = (M_z)/Iz  where M_z = sum of yaw moments from each wheel force */
    double Mz = (Fy[0] + Fy[1]) * lf - (Fy[2] + Fy[3]) * lr
              + (-Fx[0] + Fx[1]) * tw / 2.0 + (-Fx[2] + Fx[3]) * tw / 2.0;
    dx[5] = Mz / Iz;

    /* Kinematics: position and yaw */
    double yaw = x[2];
    dx[0] = vx * cos(yaw) - vy * sin(yaw);  /* d(px)/dt */
    dx[1] = vx * sin(yaw) + vy * cos(yaw);  /* d(py)/dt */
    dx[2] = wz;                              /* d(yaw)/dt */

    /* Wheel rotational dynamics: I_w * d(omega)/dt = T_drive - T_brake - R*Fx */
    double Iw = 1.5; /* typical wheel inertia [kg m^2] */
    for (i = 0; i < 4; i++) {
        double T_brake = cmd->brake * 1500.0 * cmd->brake_balance; /* simplified brake torque */
        if (i >= 2) T_brake *= (1.0 - cmd->brake_balance); /* rear bias */
        /* Driving torque on front or all wheels depending on drivetrain */
        double T_drive = 0.0;
        if (i < 2) T_drive = x[9] * p->gear_ratios[0] * 0.5; /* simplified */
        dx[10 + i] = (T_drive - T_brake - R * Fx[i]) / Iw;
    }

    /* Pass-through for engine_rpm */
    dx[9] = 0.0; /* engine dynamics handled by powertrain module */
    dx[6] = 0.0; dx[7] = 0.0; dx[8] = 0.0; /* roll, pitch, accel rates handled elsewhere */
}

void vehicle_rk4_step(FourWheelModel *fw, double *x, const ActuatorCmd *cmd,
                      double dt) {
    if (!fw || !x || !cmd) return;
    /* 12-state RK4: x[12] */
    double k1[12], k2[12], k3[12], k4[12], xtmp[12];
    int i;

    fourwheel_dx(fw, x, cmd, k1);
    for (i = 0; i < 12; i++) xtmp[i] = x[i] + 0.5 * dt * k1[i];
    fourwheel_dx(fw, xtmp, cmd, k2);
    for (i = 0; i < 12; i++) xtmp[i] = x[i] + 0.5 * dt * k2[i];
    fourwheel_dx(fw, xtmp, cmd, k3);
    for (i = 0; i < 12; i++) xtmp[i] = x[i] + dt * k3[i];
    fourwheel_dx(fw, xtmp, cmd, k4);

    for (i = 0; i < 12; i++)
        x[i] += (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}
