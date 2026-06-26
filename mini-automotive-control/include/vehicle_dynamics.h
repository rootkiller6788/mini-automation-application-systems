/**
 * @file vehicle_dynamics.h
 * @brief Vehicle dynamics models ? longitudinal, lateral, vertical, and tire models.
 *
 * L1: BicycleModel, FourWheelModel, LongitudinalDyn, TireModel structs
 * L2: Vehicle-body dynamics, tire-road interaction, state-space forms
 * L3: State-space matrices (A, B, C, D), Jacobian linearization
 * L4: Newton-Euler equations for 6-DOF rigid body, Coulomb friction, Pacejka formula
 * L5: Numerical simulation (Euler/RK4), coordinate transformation
 * L6: Canonical bicycle model, quarter-car model, tire model identification
 *
 * Ref: R. Rajamani, "Vehicle Dynamics and Control", 2nd ed., Springer 2012
 * Ref: H. Pacejka, "Tire and Vehicle Dynamics", 3rd ed., Butterworth 2012
 * Ref: T. Gillespie, "Fundamentals of Vehicle Dynamics", SAE 1992
 * MIT 6.241 Dynamic Systems / Berkeley ME232 Advanced Control
 * Stanford ENGR207B Linear Systems / ETH 151-0555 Linear Systems
 */
#ifndef VEHICLE_DYNAMICS_H
#define VEHICLE_DYNAMICS_H

#include "automotive_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L3: Matrix/Vector types for state-space representation
 * ========================================================================= */

/** Dense matrix for state-space models.
 *  data: row-major storage [rows * cols]
 *  rows, cols: dimensions */
typedef struct {
    double *data;
    int     rows;
    int     cols;
} Matrix;

/** Linear state-space model: dx/dt = A*x + B*u, y = C*x + D*u */
typedef struct {
    Matrix A;
    Matrix B;
    Matrix C;
    Matrix D;
    int    num_states;
    int    num_inputs;
    int    num_outputs;
} StateSpace;

/* =========================================================================
 * L1/L3: Tire Models ? the critical interface between vehicle and road
 * ========================================================================= */

/**
 * Tire model types.
 * LINEAR: Cornering stiffness model (F_y = C_alpha * alpha) valid for small slip
 * PAC96: Magic Formula (Pacejka 1996) ? semi-empirical with 20+ parameters
 * FRICTION_ELLIPSE: Combined slip model coupling longitudinal and lateral
 */
typedef enum {
    TIRE_MODEL_LINEAR          = 0,
    TIRE_MODEL_PACEJKA_96      = 1,
    TIRE_MODEL_FRICTION_ELLIPSE = 2
} tire_model_type_t;

/**
 * Pacejka Magic Formula coefficients (1996 version).
 * Ref: H.B. Pacejka, "Tire and Vehicle Dynamics", 3rd ed., Ch. 4, 2012
 * F(x) = D * sin(C * atan(B*x - E*(B*x - atan(B*x))))
 * where x = slip_ratio (longitudinal) or slip_angle (lateral)
 *       B = stiffness_factor, C = shape_factor, D = peak_factor, E = curvature
 *       SH = horizontal shift, SV = vertical shift
 */
typedef struct {
    double B, C, D, E;    /* Magic Formula shape parameters */
    double SH, SV;        /* Horizontal/vertical shifts */
    double mu_scale;      /* Friction scaling (default 1.0 = dry asphalt) */
    double Fz_nominal;    /* [N] nominal vertical load for which params are fit */
} PacejkaCoeffs;

/**
 * Tire state at a single contact patch.
 * Fx: longitudinal force [N], Fy: lateral force [N], Fz: normal force [N]
 * Mz: aligning moment [Nm]
 * slip_ratio: longitudinal slip (kappa), slip_angle: lateral slip (alpha) [rad]
 * camber: camber angle [rad]
 */
typedef struct {
    double Fx, Fy, Fz;
    double Mz;
    double slip_ratio;
    double slip_angle;
    double camber;
    double rolling_resistance;
    PacejkaCoeffs pacejka;
} TireContact;

/* =========================================================================
 * L6: Bicycle Model ? simplified lateral dynamics
 * ========================================================================= */

/**
 * Linear Bicycle Model (single-track model).
 * State x = [v_y (lateral vel), yaw_rate]^T
 * Input u = [delta_f (front steer angle)]^T
 *
 * dx/dt = A*x + B*u where:
 *   A = [ -(C_f + C_r)/(m*Vx) ,  -(lf*C_f - lr*C_r)/(m*Vx) - Vx ]
 *       [ -(lf*C_f - lr*C_r)/(Iz*Vx), -(lf^2*C_f + lr^2*C_r)/(Iz*Vx) ]
 *   B = [ C_f/m, lf*C_f/Iz ]^T
 *
 * Assumptions: small angles, linear tires, constant Vx.
 * Ref: Rajamani Ch. 2.3, "Lateral Vehicle Dynamics"
 */
typedef struct {
    double Cf, Cr;     /* [N/rad] cornering stiffness front/rear */
    double lf, lr;     /* [m] CG-to-axle distances */
    double m;          /* [kg] vehicle mass */
    double Iz;         /* [kg m^2] yaw inertia */
    double Vx;         /* [m/s] longitudinal velocity (parameter) */
    StateSpace ss;     /* pre-computed state-space model */
} BicycleModel;

/**
 * Initialize bicycle model with physical parameters.
 * Computes A, B matrices and stores in ss.
 * Complexity: O(1)
 */
void bicycle_model_init(BicycleModel *bike, const VehicleParams *vp, double Cf,
                        double Cr, double Vx);

/**
 * Compute state derivative for bicycle model.
 * dx[0] = d(vy)/dt, dx[1] = d(yaw_rate)/dt
 * Complexity: O(1)
 */
void bicycle_model_dx(const BicycleModel *bike, const double *x,
                      double delta_f, double *dx);

/* =========================================================================
 * L6: Four-Wheel Vehicle Model ? full nonlinear dynamics
 * ========================================================================= */

/**
 * Four-Wheel Vehicle Model with nonlinear tire forces.
 * State: [vx, vy, wz, wx, wy]^T (longitudinal, lateral, yaw, roll, pitch)
 * Each wheel has independent slip computation.
 * Includes aerodynamic drag and rolling resistance.
 *
 * Full 6-DOF Newton-Euler equations with Pacejka tire model.
 * Ref: Gillespie, "Fundamentals of Vehicle Dynamics", Ch. 6, SAE 1992
 */
typedef struct {
    VehicleParams params;
    TireContact    wheels[4];       /* FL=0, FR=1, RL=2, RR=3 */
    tire_model_type_t tire_model;
    double         prev_state[12];  /* for numerical integration state */
    double         steer_ratio;     /* steering wheel to road wheel ratio */
} FourWheelModel;

/**
 * Initialize four-wheel model.
 * Complexity: O(1)
 */
void fourwheel_init(FourWheelModel *fw, const VehicleParams *vp);

/**
 * Compute full state derivative dx/dt for the four-wheel model.
 * x[12]: [px,py,yaw, vx,vy,wz, wx,wy, engine_rpm, wheel_speed(4)]
 * cmd: actuator commands
 * dx[12]: output state derivative
 * Uses Pacejka tire model for force computation.
 * Complexity: O(1) ? constant number of operations per wheel
 * Ref: Gillespie Ch. 6, Rajamani Ch. 3
 */
void fourwheel_dx(FourWheelModel *fw, const double *x,
                  const ActuatorCmd *cmd, double *dx);

/* =========================================================================
 * L4: Tire Force Computation (Pacejka Magic Formula)
 * ========================================================================= */

/**
 * Compute pure longitudinal tire force via Pacejka Magic Formula.
 * Fx = D * sin(C * atan(B*kappa - E*(B*kappa - atan(B*kappa)))) + SV
 * where kappa = slip_ratio
 * Fz: normal force [N], mu: friction coefficient
 * Complexity: O(1)
 * Ref: Pacejka, "Tire and Vehicle Dynamics", 3rd ed., Eq. 4.E1
 */
double pacejka_fx(double kappa, double Fz, double mu, const PacejkaCoeffs *pc);

/**
 * Compute pure lateral tire force via Pacejka Magic Formula.
 * Fy = D * sin(C * atan(B*alpha - E*(B*alpha - atan(B*alpha)))) + SV
 * where alpha = slip_angle [rad]
 * Complexity: O(1)
 * Ref: Pacejka, Eq. 4.E19
 */
double pacejka_fy(double alpha, double Fz, double mu, const PacejkaCoeffs *pc);

/**
 * Combined slip: friction ellipse coupling.
 * Fx_combined = Fx0 * sqrt(1 - (Fy/Fy_max)^2)
 * Fy_combined = Fy0 * sqrt(1 - (Fx/Fx_max)^2)
 * Complexity: O(1)
 */
void pacejka_combined(double kappa, double alpha, double Fz, double mu,
                      const PacejkaCoeffs *pc, double *Fx_out, double *Fy_out);

/* =========================================================================
 * L4: Linearized Tire Model (for controller design)
 * ========================================================================= */

/**
 * Linear tire model: F_y = C_alpha * alpha (for small slip angles < 4 deg)
 * C_alpha: cornering stiffness [N/rad]
 * Fz: normal force [N] (used only for saturation check)
 * alpha: slip angle [rad]
 * Returns lateral force, saturated at mu*Fz
 * Complexity: O(1)
 */
double linear_tire_fy(double alpha, double C_alpha, double Fz, double mu);

/**
 * Compute slip angle at a single wheel given vehicle state.
 * alpha_i = delta_i - atan((vy + l_i*wz) / vx)
 * where delta_i = steer angle (front only)
 * Complexity: O(1)
 * Ref: Rajamani Eq. 2.12
 */
double compute_slip_angle(double vx, double vy, double wz, double l_dist,
                          double steer_angle);

/**
 * Compute longitudinal slip ratio at a wheel.
 * kappa = (omega*R - vx) / max(|omega*R|, |vx|, eps)
 * during braking: (omega*R < vx) ? kappa < 0
 * during acceleration: (omega*R > vx) ? kappa > 0
 * Complexity: O(1)
 */
double compute_slip_ratio(double wheel_omega, double wheel_radius,
                          double vx_wheel);

/* =========================================================================
 * L4: Aerodynamic Drag and Rolling Resistance
 * ========================================================================= */

/**
 * Aerodynamic drag force.
 * F_drag = 0.5 * rho * Cd * A * v^2
 * Ref: Rajamani Eq. 2.1
 * Complexity: O(1)
 */
double aero_drag_force(double rho, double Cd, double A, double v);

/**
 * Rolling resistance force.
 * F_roll = Cr * m * g * cos(slope)
 * Complexity: O(1)
 */
double rolling_resist_force(double Cr, double m, double g, double slope);

/* =========================================================================
 * L5: Numerical Integration for Vehicle Simulation
 * ========================================================================= */

/**
 * Single RK4 integration step for the full vehicle state.
 * advances state by dt using fourwheel_dx as the ODE right-hand side.
 * Complexity: O(1) per substep (4 substeps for RK4)
 * Ref: Butcher, "Numerical Methods for ODEs", 2008
 */
void vehicle_rk4_step(FourWheelModel *fw, double *x, const ActuatorCmd *cmd,
                      double dt);

/* =========================================================================
 * L2: Vehicle State Utilities
 * ========================================================================= */

/**
 * Global-to-body coordinate transform for velocity.
 * body_v = R_z(yaw)^T * global_v
 * Complexity: O(1)
 */
void global_to_body_velocity(double vx_global, double vy_global, double yaw,
                             double *vx_body, double *vy_body);

/**
 * Compute yaw rate from steering angle and velocity (steady-state cornering).
 * wz_ss = Vx * delta_f / (lf + lr + Kus*Vx^2)
 * where Kus = understeer gradient
 * Complexity: O(1)
 */
double steady_state_yaw_rate(double Vx, double delta_f, double lf, double lr,
                             double Kus);

/**
 * Understeer gradient from vehicle parameters.
 * Kus = (m*lr)/(Cf*(lf+lr)) - (m*lf)/(Cr*(lf+lr))
 * Kus > 0: understeer (stable), Kus < 0: oversteer (potentially unstable)
 * Ref: Gillespie Ch. 6, Eq. 6-24
 * Complexity: O(1)
 */
double understeer_gradient(double m, double lf, double lr, double Cf, double Cr);

#ifdef __cplusplus
}
#endif

#endif /* VEHICLE_DYNAMICS_H */
