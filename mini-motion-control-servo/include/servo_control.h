/*
 * servo_control.h — Servo Control Algorithms (PID, Cascade, Feedforward, LQR)
 *
 * Knowledge Coverage:
 *   L1 (Definitions): PID structure, cascade topology
 *   L2 (Core Concepts): Feedback/feedforward separation, anti-windup
 *   L4 (Fundamental Laws): Nyquist stability margin evaluation for servo loops
 *   L5 (Computational Methods): Ziegler-Nichols, Cohen-Coon, LQR, gain-scheduling
 *   L8 (Advanced Topics): Active disturbance rejection, notch filtering
 *
 * Reference: Åström & Hägglund, MIT 6.302, Ellis "Control System Design Guide"
 */

#ifndef SERVO_CONTROL_H
#define SERVO_CONTROL_H

#include "servo_types.h"

/*===========================================================================
 * L1/L5: PID Controller — Core Implementation
 *===========================================================================*/

/** Initialize PID controller with gains and limits */
void pid_init(pid_controller_t *pid, double Kp, double Ki, double Kd,
              double Ts, double out_min, double out_max);

/** Reset PID internal state (integral accumulator, previous error) */
void pid_reset(pid_controller_t *pid);

/** Compute one PID iteration
 *
 *  Algorithm:
 *    e[k] = setpoint - measurement
 *    P = Kp * (b * setpoint - measurement)     // setpoint weighting
 *    D = Kd * (Td_alpha * setpoint - measurement) / (1 + s*Td/N)
 *    I[k] = I[k-1] + Ki * Ts * e[k]            // anti-windup clamping
 *    u = P + I + D
 *    u = clamp(u, out_min, out_max)
 *
 *  Returns PID output u.
 *
 *  Reference: Åström & Hägglund, "Advanced PID Control", Ch.3
 */
double pid_update(pid_controller_t *pid, double setpoint, double measurement);

/** PID with derivative-on-measurement (no setpoint kick) */
double pid_update_dom(pid_controller_t *pid, double setpoint, double measurement);

/** PID setpoint-on-P-only (I-PD structure), industrial standard for servo */
double pid_update_ipd(pid_controller_t *pid, double setpoint, double measurement);

/*===========================================================================
 * L2/L5: Cascaded Servo Control — Three-Loop Tuning
 *===========================================================================*/

/** Initialize cascaded servo controller */
void cascade_init(cascade_controller_t *csc, double Ts_pos,
                  double Ts_vel, double Ts_torq);

/** Execute one cascaded control iteration
 *
 *  Outer → Inner cascade:
 *    vel_ref = pos_pid(position_ref, position_meas) + vel_ff * d(position_ref)/dt
 *    torq_ref = vel_pid(vel_ref, velocity_meas) + acc_ff * d²(position_ref)/dt²
 *    volt_ref = torq_pid(torq_ref, torque_meas)
 *
 *  Returns voltage/current command.
 */
double cascade_update(cascade_controller_t *csc,
                      double pos_ref, double pos_meas,
                      double vel_ref_ff, double vel_meas,
                      double torq_meas);

/** Tuning cascade from innermost to outermost loop
 *
 *  Method:
 *    1. Torque loop: set Kp,I for current bandwidth ~ 1/(2.2*τ_elec)
 *    2. Velocity loop: PI tuning with equivalent 1st-order torque loop
 *    3. Position loop: P + velocity FF based on bandwidth separation (≈ 1/5)
 *
 *  Reference: Ellis, "Control System Design Guide" 4th Ed, Ch.5
 */
void cascade_auto_tune(cascade_controller_t *csc,
                       const dc_motor_params_t *motor,
                       double desired_bw_torque_hz,
                       double desired_bw_vel_hz,
                       double desired_bw_pos_hz);

/*===========================================================================
 * L5: PID Tuning Rules — Classic Methods
 *===========================================================================*/

/** Ziegler-Nichols ultimate sensitivity method
 *
 *  1. Set Ki=Kd=0, increase Kp until sustained oscillation → Ku (ultimate gain)
 *  2. Measure oscillation period → Tu
 *  3. Compute gains from the ZN table:
 *       P:    Kp = 0.5*Ku
 *       PI:   Kp = 0.45*Ku,  Ti = Tu/1.2
 *       PID:  Kp = 0.6*Ku,   Ti = Tu/2,  Td = Tu/8
 *
 *  Reference: Ziegler & Nichols (1942), "Optimum Settings for Automatic Controllers"
 */
typedef enum { ZN_TYPE_P, ZN_TYPE_PI, ZN_TYPE_PID } zn_type_t;

void zn_tune(double Ku, double Tu, zn_type_t type,
             double *Kp, double *Ki, double *Kd, double Ts);

/** Cohen-Coon open-loop reaction curve method
 *
 *  Fit FOPDT model: G(s) = K * exp(-θ*s) / (τ*s + 1)
 *  where θ = dead time, τ = time constant, K = process gain
 *
 *  Reference: Cohen & Coon (1953)
 */
void cohen_coon_tune(double K_process, double tau_process, double theta_deadtime,
                     double Ts, double *Kp, double *Ki, double *Kd);

/** Internal Model Control (IMC) PID tuning
 *
 *  G(s) ≈ K/(τ*s+1) for first-order, or more complex
 *  λ = desired closed-loop time constant
 *
 *  Reference: Rivera, Morari & Skogestad (1986)
 */
void imc_pid_tune(double K_process, double tau_process,
                  double lambda_cl, double Ts,
                  double *Kp, double *Ki, double *Kd);

/** Fit FOPDT model from step response data */
int fit_fopdt(const double *t, const double *y, int n_points,
              double step_amplitude, double y0,
              double *K, double *tau, double *theta);

/*===========================================================================
 * L4: Stability Margin Computation for Servo Loops
 *===========================================================================*/

/** Compute gain margin and phase margin from open-loop frequency response
 *
 *  Given G(jω)*H(jω) = open-loop transfer function evaluated at frequencies ω[],
 *  compute:
 *    GM = 1/|G(jω_pc)*H(jω_pc)|   where phase = -180° (phase crossover)
 *    PM = 180° + ∠G(jω_gc)*H(jω_gc) where |GH| = 1 (gain crossover)
 *
 *  Returns: 0 on success, -1 if crossover not found
 *
 *  Reference: MIT 6.302 Lecture 12, Ogata Ch.8
 */
int compute_margins(const double *omega, const double *mag_db,
                    const double *phase_deg, int n_points,
                    double *gm_db, double *pm_deg,
                    double *omega_pc, double *omega_gc);

/** Bode integral / waterbed effect: sensitivity integral constraint
 *
 *  For stable plants: ∫₀^∞ ln|S(jω)| dω = 0
 *  For unstable plants: ∫₀^∞ ln|S(jω)| dω = π * Σ Re(p_i) for RHP poles
 *
 *  Returns the integral approximation.
 *
 *  Reference: Freudenberg & Looze (1985), IEEE TAC
 */
double bode_sensitivity_integral(const double *omega, const double *S_mag,
                                 int n_points);

/*===========================================================================
 * L5: LQR Optimal Servo Control — State Feedback
 *===========================================================================*/

/** Solve algebraic Riccati equation for continuous-time LQR
 *
 *  A^T * P + P * A - P * B * R^{-1} * B^T * P + Q = 0
 *
 *  Uses iterative Kleinman algorithm.
 *  Returns optimal gain K = R^{-1} * B^T * P
 *
 *  Reference: Lewis, Vrabie & Syrmos, "Optimal Control" 3rd Ed, Ch.3
 */
int lqr_solve(int n, int m, const double *A, const double *B,
              const double *Q, const double *R,
              double *P, double *K, int max_iter);

/** LQR servo with integral action (LQI)
 *
 *  Augmented state: z = [x; ∫(r-y)dt]^T
 *  Eliminates steady-state error for step references.
 *
 *  Reference: Ogata "Modern Control Engineering" 5th Ed, Ch.12
 */
int lqi_solve(int n, int m, int p,
              const double *A, const double *B, const double *C,
              const double *Q, const double *R, const double *Qi,
              double *K_x, double *K_i, int max_iter);

/*===========================================================================
 * L8: Advanced — Notch Filter and Active Disturbance Rejection
 *===========================================================================*/

/** Bi-quad notch filter for resonance suppression
 *
 *  H(s) = (s² + 2*ζ_z*ω_n*s + ω_n²) / (s² + 2*ζ_p*ω_n*s + ω_n²)
 *
 *  Discretized via Tustin (bilinear) transform for real-time use.
 *
 *  Reference: Ellis, "Control System Design Guide" 4th Ed, Ch.12
 */
typedef struct {
    double b0, b1, b2;    /* Numerator coefficients (discrete)    */
    double a1, a2;        /* Denominator coefficients (a0=1)     */
    double x1, x2;        /* Input history                        */
    double y1, y2;        /* Output history                       */
    double omega_n;       /* Notch center frequency [rad/s]      */
    double zeta_z;        /* Zero damping                         */
    double zeta_p;        /* Pole damping                         */
} notch_filter_t;

/** Design notch filter at frequency omega_n [rad/s] with given damping */
void notch_filter_design(notch_filter_t *nf, double omega_n,
                         double zeta_z, double zeta_p, double Ts);

/** Apply notch filter to one sample */
double notch_filter_apply(notch_filter_t *nf, double input);

/** Reset notch filter state */
void notch_filter_reset(notch_filter_t *nf);

/*===========================================================================
 * L8: Disturbance Observer (DOB)
 *===========================================================================*/

/** Disturbance observer structure
 *
 *  Estimates external disturbance torque from motor current and velocity.
 *  τ_dist_est = Q(s) * (τ_motor - J_nom * s * ω)
 *
 *  Q(s) is a low-pass filter: 1 / (τ_dob*s + 1)^r
 *
 *  Reference: Ohnishi et al. (1996), IEEE/ASME Trans. Mechatronics
 */
typedef struct {
    double J_nom;          /* Nominal inertia [kg·m²]              */
    double Kt_nom;         /* Nominal torque constant [N·m/A]      */
    double tau_dob;        /* DOB filter time constant [s]         */
    int    filter_order;   /* Q-filter order (1 or 2)              */
    double omega_cutoff;   /* Q-filter cutoff [rad/s]              */
    double state[2];       /* Q-filter state                       */
    double dist_est;       /* Estimated disturbance [N·m]          */
    double prev_current;   /* Previous current for derivative      */
    double prev_velocity;  /* Previous velocity for derivative     */
    double dt;             /* Sample time [s]                      */
} dob_observer_t;

/** Initialize disturbance observer */
void dob_init(dob_observer_t *dob, double J_nom, double Kt_nom,
              double tau_dob, int order, double dt);

/** Update DOB with new current and velocity measurement */
double dob_update(dob_observer_t *dob, double current, double velocity);

/*===========================================================================
 * L5: Feedforward — Model-Based Compensation
 *===========================================================================*/

/** Compute velocity feedforward from reference trajectory
 *
 *  Vel_FF = d(pos_ref)/dt
 */
double vel_feedforward(double pos_ref, double pos_ref_prev, double dt);

/** Compute acceleration feedforward
 *
 *  Acc_FF = (vel_ref - vel_ref_prev) / dt
 *  Torque_FF = J_total * Acc_FF + B * vel_ref + tau_coulomb * sign(vel_ref)
 *
 *  Reference: Tomizuka (1987), "Zero Phase Error Tracking Controller"
 */
double torque_feedforward(double vel_ref, double vel_ref_prev,
                          double J_total, double B, double tau_coulomb,
                          double dt);

/** Model-based feedforward with friction compensation */
double model_feedforward(double pos_ref, double vel_ref, double acc_ref,
                         const dc_motor_params_t *motor);

#endif /* SERVO_CONTROL_H */
