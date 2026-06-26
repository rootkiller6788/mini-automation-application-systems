/*
 * servo_advanced.h — Advanced Servo Control Topics
 *
 * Knowledge Coverage:
 *   L6 (Canonical Systems): Inverted pendulum, ball-beam, gantry crane
 *   L7 (Applications): CNC contouring, robot joint control, pick-and-place
 *   L8 (Advanced Topics): Friction compensation, adaptive gain scheduling,
 *       iterative learning control, sliding mode servo
 *   L9 (Research Frontiers): Safety-critical servo, digital twin calibration
 *
 * Reference: Slotine & Li, "Applied Nonlinear Control"
 *            Isidori, "Nonlinear Control Systems" 3rd Ed
 *            Ellis, "Control System Design Guide" 4th Ed
 */

#ifndef SERVO_ADVANCED_H
#define SERVO_ADVANCED_H

#include "servo_types.h"
#include "servo_model.h"
#include "servo_control.h"

/*===========================================================================
 * L6: Inverted Pendulum (Classic Servo Benchmark)
 *===========================================================================*/

/** Inverted pendulum on cart parameters
 *
 *  Linearized state-space around upright (θ ≈ 0):
 *    x = [cart_pos, cart_vel, pendulum_angle, pendulum_rate]^T
 *
 *  Reference: MIT 6.302 Lab 3, Ogata Ch.12
 */
typedef struct {
    double M_cart;        /* Cart mass [kg]                        */
    double m_pend;        /* Pendulum mass [kg]                    */
    double l_pend;        /* Pendulum length to COM [m]            */
    double b_cart;        /* Cart friction [N/(m/s)]               */
    double b_pend;        /* Pendulum friction [N·m/(rad/s)]       */
    double I_pend;        /* Pendulum inertia [kg·m²]              */
    double g;              /* Gravity [m/s²]                       */
} inv_pendulum_params_t;

/** Compute linearized state-space for inverted pendulum */
void inv_pendulum_linearize(const inv_pendulum_params_t *p,
                            double A[16], double B[4]);

/** LQR-based swing-up + stabilization controller
 *
 *  Energy-based swing-up for large angles, switching to LQR near upright.
 *
 *  Reference: Åström & Furuta (2000), Automatica
 */
int inv_pendulum_control(const inv_pendulum_params_t *p,
                         double x[4], double dt,
                         double *force_cmd);

/*===========================================================================
 * L6: Ball-Beam System
 *===========================================================================*/

/** Ball-beam system parameters
 *
 *  Transfer function from beam angle to ball position:
 *    G(s) = (5/7)*g / (L*s²)  (approximate, neglecting ball inertia)
 *
 *  Reference: Hauser, Sastry & Kokotovic (1992), IEEE TAC
 */
typedef struct {
    double L_beam;        /* Beam length [m]                       */
    double J_beam;        /* Beam inertia [kg·m²]                 */
    double m_ball;        /* Ball mass [kg]                        */
    double r_ball;        /* Ball radius [m]                       */
    double g;              /* Gravity [m/s²]                       */
} ball_beam_params_t;

/** Cascade control for ball-beam: outer ball pos → inner beam angle */
int ball_beam_control(const ball_beam_params_t *p,
                      double ball_pos, double ball_vel,
                      double beam_angle, double beam_rate,
                      double ball_ref, double dt,
                      double *servo_cmd);

/*===========================================================================
 * L7: CNC Contouring Control — Cross-Coupled Control
 *===========================================================================*/

/** Cross-coupled controller (CCC) for multi-axis contour tracking
 *
 *  In CNC, the contour error (normal to path) is more important than
 *  individual axis tracking errors.
 *
 *  e_contour = -sin(θ) * e_x + cos(θ) * e_y  (tangential direction)
 *
 *  CCC adds a coupling gain between axes to reduce contour error.
 *
 *  Reference: Koren (1980), ASME J. Eng. Ind.
 */
typedef struct {
    double Kc;            /* Cross-coupling gain                   */
    double contour_error; /* Current contour error                 */
    double tangential_angle; /* Path tangential direction [rad]   */
    double prev_pos[2];   /* Previous position [x, y]             */
} ccc_controller_t;

/** Initialize cross-coupled controller */
void ccc_init(ccc_controller_t *ccc, double Kc);

/** Compute contour error and correction for 2-axis linear path */
void ccc_linear_path(ccc_controller_t *ccc,
                     double pos_x, double pos_y,
                     double path_start_x, double path_start_y,
                     double path_end_x, double path_end_y,
                     double *corr_x, double *corr_y);

/** Compute contour error for circular path */
void ccc_circular_path(ccc_controller_t *ccc,
                       double pos_x, double pos_y,
                       double center_x, double center_y,
                       double radius,
                       double *contour_error, double *corr_normal);

/*===========================================================================
 * L7: Robot Joint Control — Independent Joint with Gravity Compensation
 *===========================================================================*/

/** Robot joint dynamics (1-DOF with gravity)
 *
 *  τ = J*θ̈ + B*θ̇ + m*g*l*sin(θ) + τ_friction
 *
 *  Reference: Spong, Hutchinson & Vidyasagar, "Robot Modeling and Control"
 */
typedef struct {
    double J;             /* Joint inertia [kg·m²]                */
    double B;             /* Joint damping [N·m/(rad/s)]          */
    double m;             /* Link mass [kg]                        */
    double g;              /* Gravity [m/s²]                       */
    double l;              /* Distance to COM [m]                  */
    double tau_coulomb;   /* Coulomb friction [N·m]              */
    double gear_ratio;    /* Transmission ratio (τ_motor : τ_joint) */
    double backlash;      /* Gear backlash [rad]                   */
} robot_joint_params_t;

/** Computed torque control with gravity compensation
 *
 *  τ = J * (θ̈_ref + Kp*e + Kd*ė) + B*θ̇ + m*g*l*sin(θ) + τ_fric_comp
 *
 *  Reference: Craig, "Introduction to Robotics" 3rd Ed, Ch.10
 */
double robot_joint_computed_torque(const robot_joint_params_t *p,
                                   double theta, double theta_dot,
                                   double theta_ref, double theta_dot_ref,
                                   double theta_ddot_ref,
                                   double Kp, double Kd);

/*===========================================================================
 * L8: Friction Compensation — Model-Based + Adaptive
 *===========================================================================*/

/** Friction model parameters for compensation */
typedef struct {
    double Fc;            /* Coulomb friction [N·m]               */
    double Fs;            /* Static friction / stiction [N·m]     */
    double Fv;            /* Viscous friction coefficient         */
    double vs;            /* Stribeck velocity [rad/s]            */
    double delta;         /* Stribeck shape factor                */
    double dv_threshold;  /* Zero-speed threshold for Karnopp     */
} friction_model_t;

/** Compute friction compensation torque */
double friction_compensate(const friction_model_t *fm,
                           double velocity, double accel_direction);

/** Online friction parameter adaptation via gradient descent
 *
 *  Minimizes J = 0.5 * (τ_measured - τ_model)²
 *  Updates: Fc, Fv via gradient descent
 *
 *  Reference: Canudas de Wit et al. (1995), Automatica
 */
int friction_adaptive_update(friction_model_t *fm,
                             double velocity, double torque_measured,
                             double torque_commanded, double learn_rate);

/*===========================================================================
 * L8: Iterative Learning Control (ILC) for Repetitive Servo Tasks
 *===========================================================================*/

/** ILC structure for repetitive point-to-point moves
 *
 *  u_{j+1}(k) = u_j(k) + L * e_j(k+1)
 *
 *  where j = trial index, k = time index within trial
 *  L = learning gain matrix (PID-type or model-based)
 *
 *  Reference: Bristow, Tharayil & Alleyne (2006), IEEE Control Syst. Mag.
 */
typedef struct {
    double L_p;           /* P-type learning gain                  */
    double L_d;           /* D-type learning gain                  */
    double q_filter;      /* Q-filter bandwidth coefficient        */
    double *u_trial;      /* Control signal from previous trial    */
    double *e_trial;      /* Error from previous trial             */
    int    N;             /* Number of samples per trial           */
    int    trial_count;   /* Current trial number                  */
    double rms_error;     /* RMS tracking error of last trial      */
} ilc_controller_t;

/** Initialize ILC with sample count and learning gains */
int ilc_init(ilc_controller_t *ilc, int N, double L_p, double L_d, double q_alpha);

/** Compute ILC control signal for current trial at sample k */
double ilc_compute(ilc_controller_t *ilc, int k, double error);

/** Store completed trial data for next iteration */
int ilc_store_trial(ilc_controller_t *ilc,
                    const double *u_trial, const double *e_trial);

/** Free ILC memory */
void ilc_free(ilc_controller_t *ilc);

/*===========================================================================
 * L8: Sliding Mode Servo Control
 *===========================================================================*/

/** Sliding mode controller for servo position tracking
 *
 *  Sliding surface: s = ė + λ*e  (where e = θ_ref - θ)
 *
 *  Control law: u = u_eq + K * sat(s/Φ)
 *
 *  u_eq = equivalent control (model-based)
 *  K   = switching gain
 *  Φ   = boundary layer thickness
 *
 *  Reference: Slotine & Li, "Applied Nonlinear Control", Ch.7
 */
typedef struct {
    double lambda;        /* Sliding surface slope                 */
    double K;             /* Switching gain                        */
    double phi;           /* Boundary layer thickness              */
    double J_nom;         /* Nominal inertia for u_eq             */
    double B_nom;         /* Nominal damping for u_eq             */
} smc_servo_t;

/** Initialize sliding mode controller */
void smc_init(smc_servo_t *smc, double lambda, double K, double phi,
              double J_nom, double B_nom);

/** Compute SMC control output */
double smc_compute(smc_servo_t *smc,
                   double pos, double vel,
                   double pos_ref, double vel_ref,
                   double dt);

/*===========================================================================
 * L8: Gain Scheduling — Velocity-Dependent PID
 *===========================================================================*/

/** Gain schedule based on operating point (velocity)
 *
 *  Many servo applications require different gains at low speed
 *  (to overcome stiction) vs high speed (to maintain stability).
 *
 *  Reference: Åström & Wittenmark, "Adaptive Control" 2nd Ed, Ch.9
 */
typedef struct {
    double breakpoints[10]; /* Velocity breakpoints [rad/s]       */
    double Kp_table[10];    /* Kp at each breakpoint               */
    double Ki_table[10];    /* Ki at each breakpoint               */
    double Kd_table[10];    /* Kd at each breakpoint               */
    int    n_points;        /* Number of breakpoints               */
} gain_schedule_t;

/** Initialize gain schedule */
void gain_schedule_init(gain_schedule_t *gs);

/** Add a breakpoint to the schedule */
int gain_schedule_add_point(gain_schedule_t *gs,
                            double velocity, double Kp, double Ki, double Kd);

/** Interpolate gains at given velocity */
void gain_schedule_lookup(const gain_schedule_t *gs, double velocity,
                          double *Kp, double *Ki, double *Kd);

/*===========================================================================
 * L7: Servo Autotuning — System Identification + Tuning
 *===========================================================================*/

/** Automated servo tuning procedure
 *
 *  1. Inject test signal (chirp / PRBS) to identify plant
 *  2. Fit FOPDT or rigid-body model
 *  3. Compute optimal PID gains via IMC or pole placement
 *  4. Validate with closed-loop step response
 *
 *  Reference: Ellis, "Control System Design Guide" 4th Ed, Ch.15
 */
typedef struct {
    double *freq;         /* Frequency vector for FRF              */
    double *mag_db;       /* Magnitude response [dB]               */
    double *phase_deg;    /* Phase response [deg]                  */
    int    n_freq;        /* Number of frequency points            */
    double identified_bw; /* Identified bandwidth [Hz]             */
    double identified_J;  /* Identified inertia [kg·m²]            */
    double identified_B;  /* Identified friction                   */
    double tuning_bw_pos; /* Desired position loop bandwidth [Hz]  */
    double tuning_bw_vel; /* Desired velocity loop bandwidth [Hz] */
    double pm_target;     /* Target phase margin [deg]             */
} autotune_config_t;

/** Run full autotune procedure, returns tuned cascade gains */
int servo_autotune(autotune_config_t *cfg,
                   cascade_controller_t *tuned);

#endif /* SERVO_ADVANCED_H */
