/**
 * @file vehicle_model.h
 * @brief Vehicle dynamics models for autonomous driving
 *
 * L1 -- Definitions: Kinematic bicycle model, dynamic bicycle model,
 *       Ackermann steering geometry, tire models (Pacejka, linear)
 * L2 -- Core Concepts: Understeer gradient, sideslip angle, yaw rate,
 *       curvature response, steering ratio
 * L3 -- Mathematical Structures: SE(2) kinematics, body-fixed frame vs
 *       inertial frame transformations, state-space representation
 * L4 -- Fundamental Laws: Conservation of momentum, Newton-Euler
 *       for rigid bodies, nonholonomic constraints
 * L5 -- Computational Methods: RK4 integration, Euler integration,
 *       Jacobian computation for vehicle models
 * L6 -- Canonical Systems: Bicycle model (MIT 6.302), four-wheel model
 *       (Stanford ENGR105), Pacejka tire (Berkeley ME232)
 *
 * Course alignment:
 *   MIT 6.302 Feedback Systems -- vehicle lateral dynamics
 *   Stanford ENGR105 Feedback Control -- kinematic bicycle model
 *   Berkeley ME232 Advanced Control -- dynamic bicycle + tire models
 *   Caltech CDS 240 Optimal Control -- vehicle state equations
 *   ETH 151-0591 Control I -- Ackermann geometry
 *   Cambridge 3F2 Systems & Control -- vehicle handling
 *   Georgia Tech AE 6530 Optimal Control -- ground vehicle dynamics
 *   Purdue ME 675 Multivariable Control -- MIMO vehicle model
 *   Tsinghua Automotive Control -- full vehicle dynamics
 *
 * Textbook: Rajamani, "Vehicle Dynamics and Control" (2012)
 *           Gillespie, "Fundamentals of Vehicle Dynamics" (1992)
 *           Pacejka, "Tire and Vehicle Dynamics" (2012)
 */

#ifndef VEHICLE_MODEL_H
#define VEHICLE_MODEL_H

#include <math.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define VM_EPS 1e-10
#define VM_G 9.80665

/* ==========================================================================
 * L1: Core type definitions --- vehicle state in SE(2) and derivatives
 * ========================================================================== */

/**
 * @brief 2D pose of the vehicle in inertial frame.
 * SE(2) manifold: (x, y) for position, theta for heading.
 */
typedef struct {
    double x;
    double y;
    double theta;
} VehiclePose2D;

/**
 * @brief Velocity state of the vehicle in body frame.
 */
typedef struct {
    double vx;
    double vy;
    double omega;
} VehicleVelocity;

/**
 * @brief Full vehicle state for kinematic/dynamic models.
 */
typedef struct {
    VehiclePose2D    pose;
    VehicleVelocity  vel;
    double           delta;
    double           ax;
} VehicleState;

/**
 * @brief Vehicle physical parameters.
 */
typedef struct {
    double mass;
    double Iz;
    double lf;
    double lr;
    double wheelbase;
    double track_width;
    double Cf;
    double Cr;
    double max_steer;
    double max_steer_rate;
    double max_accel;
    double max_decel;
    double max_speed;
    double steering_ratio;
    double cog_height;
    double drag_coeff;
    double frontal_area;
    double rolling_resist;
} VehicleParams;

/**
 * @brief Tire model parameters (Pacejka "Magic Formula").
 */
typedef struct {
    double B;
    double C;
    double D;
    double E;
    double Sv;
    double Sh;
    double mu;
} PacejkaParams;

/**
 * @brief Control input to the vehicle.
 */
typedef struct {
    double steer_angle;
    double throttle;
    double brake;
} VehicleControl;

/* ==========================================================================
 * L2: Core Concepts --- vehicle dynamics fundamental quantities
 * ========================================================================== */

double vehicle_understeer_gradient(const VehicleParams *p);
double vehicle_sideslip(const VehicleState *s);
double vehicle_yaw_rate_gain(const VehicleParams *p, double vx);
double vehicle_lateral_accel(const VehicleState *s);
double vehicle_curvature_from_steer(const VehicleParams *p, double vx, double delta);
double vehicle_turn_radius(const VehicleParams *p, double vx, double delta);
double vehicle_critical_speed(const VehicleParams *p);
double vehicle_characteristic_speed(const VehicleParams *p);
void ackermann_steering(double wheelbase, double track, double turn_radius,
                        double *delta_inner, double *delta_outer);
double tire_slip_angle(double vx, double vy, double omega, double l, double steer);
double pacejka_magic_formula(const PacejkaParams *params, double alpha);
double linear_tire_force(double cornering_stiffness, double slip_angle);
double max_lateral_accel(double friction_coeff);
double lateral_load_transfer(const VehicleParams *p, double ay);

/* ==========================================================================
 * L3: Mathematical Structures --- SE(2) transformations
 * ========================================================================== */

void body_to_inertial(const VehiclePose2D *pose, double bx, double by,
                      double *ix, double *iy);
void inertial_to_body(const VehiclePose2D *pose, double ix, double iy,
                      double *bx, double *by);
VehiclePose2D pose_compose(const VehiclePose2D *a, const VehiclePose2D *b);
VehiclePose2D pose_inverse(const VehiclePose2D *p);
VehiclePose2D pose_between(const VehiclePose2D *from, const VehiclePose2D *to);
void rotation_matrix_2d(double theta, double R[4]);
void rotate_point_2d(double theta, double x, double y, double *rx, double *ry);
void se2_adjoint(const VehiclePose2D *pose, const VehicleVelocity *v_body,
                 double *dx, double *dy, double *dtheta);
double normalize_angle(double angle);
double angle_difference(double a, double b);

/* ==========================================================================
 * L4: Fundamental Laws --- vehicle equations of motion
 * ========================================================================== */

void kinematic_bicycle_deriv(const VehicleState *s, const VehicleControl *u,
                             VehicleState *dsdt);
void dynamic_bicycle_2dof_deriv(const VehicleParams *p, double vx,
                                 double vy, double omega, double delta,
                                 double *dvy_dt, double *domega_dt);
void dynamic_bicycle_full(const VehicleParams *p, const VehicleState *s,
                          const VehicleControl *u, VehicleState *dsdt);
void four_wheel_model(const VehicleParams *p, const VehicleState *s,
                      const VehicleControl *u,
                      double wheel_forces[4], VehicleState *dsdt);
void point_mass_model(const VehicleState *s, double accel, VehicleState *dsdt);

/* ==========================================================================
 * L5: Computational Methods --- integration and Jacobians
 * ========================================================================== */

void vehicle_integrate_euler(VehicleState *s, const VehicleState *dsdt, double dt);
void vehicle_integrate_rk4(void (*deriv)(const VehicleState*, const VehicleControl*, VehicleState*),
                           const VehicleParams *p,
                           VehicleState *s, const VehicleControl *u, double dt);
void kinematic_bicycle_jacobian_state(const VehicleState *s,
                                       const VehicleControl *u, double dt,
                                       double A[9]);
void kinematic_bicycle_jacobian_control(const VehicleState *s,
                                         const VehicleControl *u, double dt,
                                         double B[6]);
void vehicle_linearize(const VehicleParams *p, const VehicleState *s_op,
                       const VehicleControl *u_op, double dt,
                       double A[16], double B[8]);
void dynamic_bicycle_jacobian(const VehicleParams *p, double vx,
                               double vy, double omega, double delta,
                               double A[4], double B[2]);
void vehicle_path_derivative(const VehicleState *s, double *dx, double *dy);
double effective_wheelbase(const VehicleParams *p, double vx, double ay);

/* ==========================================================================
 * L6: Canonical Systems --- specific vehicle configurations
 * ========================================================================== */

VehicleParams vehicle_params_compact_car(void);
VehicleParams vehicle_params_sports_sedan(void);
VehicleParams vehicle_params_race_car(void);
VehicleParams vehicle_params_heavy_truck(void);
VehicleParams vehicle_params_urban_shuttle(void);
PacejkaParams pacejka_passenger_tire(void);
double road_friction_dry_asphalt(void);
double road_friction_wet_asphalt(void);
double road_friction_snow(void);
double road_friction_ice(void);
void tire_friction_circle(double *Fx, double *Fy, double Fz, double mu);
void combined_slip_forces(double kappa, double alpha, double Fz,
                          const PacejkaParams *p, double *Fx, double *Fy);

/* ==========================================================================
 * Utility functions
 * ========================================================================== */

double vehicle_kinetic_energy(const VehicleParams *p, const VehicleState *s);
double vehicle_potential_energy(const VehicleParams *p, double grade, double distance);
double tractive_force_required(const VehicleParams *p, const VehicleState *s,
                               double grade, double accel_cmd);
void wheel_speeds(const VehicleParams *p, const VehicleState *s, double ws[4]);
int vehicle_params_validate(const VehicleParams *p);
void vehicle_state_print(const VehicleState *s);

#endif /* VEHICLE_MODEL_H */