/*
 * servo_model.h — DC/BLDC/PMSM Motor and Mechanical System Models
 *
 * Knowledge Coverage:
 *   L1 (Definitions): State-space models, transfer functions for each motor type
 *   L2 (Core Concepts): Electromechanical energy conversion, d-q transformation
 *   L3 (Mathematical Structures): ODE systems, Park/Clarke transforms
 *   L4 (Fundamental Laws): Kirchhoff voltage law, Newton's 2nd law for rotation
 *
 * Reference: MIT 6.241, Berkeley ME232, ETH 151-0555
 */

#ifndef SERVO_MODEL_H
#define SERVO_MODEL_H

#include "servo_types.h"

/*===========================================================================
 * L1/L3: DC Motor Model — State-Space and Transfer Function
 *===========================================================================*/

/** DC motor state vector:
 *   x[0] = armature current i_a  [A]
 *   x[1] = rotor speed ω         [rad/s]
 *   x[2] = rotor position θ      [rad]
 */
#define DC_STATE_DIM 3
#define DC_INPUT_DIM 2
#define DC_OUTPUT_DIM 2

/** DC motor continuous-time state-space matrices
 *
 *  dx/dt = A*x + B*u,  y = C*x + D*u
 *
 *  A = [ -R/L     -Ke/L    0 ]
 *      [  Kt/J     -B/J    0 ]
 *      [    0        1     0 ]
 *
 *  B = [ 1/L    0 ]
 *      [   0  -1/J ]
 *
 *  x = [i_a, ω, θ]^T
 *  u = [V_in, τ_load]^T
 *  y = [ω, θ]^T
 *
 *  Reference: Ogata, "Modern Control Engineering" 5th Ed, Ch.3-5
 */
typedef struct {
    double A[DC_STATE_DIM * DC_STATE_DIM];
    double B[DC_STATE_DIM * DC_INPUT_DIM];
    double C[DC_OUTPUT_DIM * DC_STATE_DIM];
    double D[DC_OUTPUT_DIM * DC_INPUT_DIM];
    double x[DC_STATE_DIM];         /* Current state vector      */
    double dxdt[DC_STATE_DIM];      /* State derivative          */
    dc_motor_params_t params;       /* Motor physical parameters */
} dc_motor_ss_t;

/** Initialize DC motor state-space from physical parameters */
void dc_motor_ss_init(dc_motor_ss_t *motor, const dc_motor_params_t *p);

/** Compute state derivatives dx/dt = A*x + B*u */
void dc_motor_ss_deriv(const dc_motor_ss_t *motor,
                       const double u[DC_INPUT_DIM],
                       double dxdt[DC_STATE_DIM]);

/** Euler integration step (1st order) */
void dc_motor_ss_step(dc_motor_ss_t *motor,
                      const double u[DC_INPUT_DIM],
                      double dt);

/** Compute output y = C*x + D*u */
void dc_motor_ss_output(const dc_motor_ss_t *motor,
                        const double u[DC_INPUT_DIM],
                        double y[DC_OUTPUT_DIM]);

/** DC motor continuous transfer function coefficients
 *
 *  G_ωV(s) = Ω(s)/V(s) = Kt / (J*L*s² + (J*R+B*L)*s + B*R + Ke*Kt)
 *
 *  Matches dc_motor_ss_t exactly.
 */
typedef struct {
    double num[3];   /* Numerator coefficients, ascending powers: num[0]*s⁰ */
    double den[3];   /* Denominator: den[0] + den[1]*s + den[2]*s²         */
    double K_dc;     /* DC gain: Kt / (B*R + Ke*Kt)                        */
    double omega_n;  /* Natural frequency [rad/s]                          */
    double zeta;     /* Damping ratio                                       */
    double tau_e;    /* Electrical time constant L/R [s]                    */
    double tau_m;    /* Mechanical time constant J*R/(Ke*Kt) [s]            */
} dc_motor_tf_t;

/** Compute transfer function from physical parameters */
void dc_motor_tf_init(dc_motor_tf_t *tf, const dc_motor_params_t *p);

/** Evaluate G_ωV(s) at complex frequency s */
int dc_motor_tf_eval(const dc_motor_tf_t *tf,
                     double s_real, double s_imag,
                     double *g_real, double *g_imag);

/** Simulate DC motor step response (voltage step, no load torque) */
int dc_motor_step_response(const dc_motor_params_t *p,
                           double V_step, double dt, int n_steps,
                           double *omega_out, double *theta_out);

/*===========================================================================
 * L1/L3: BLDC / PMSM Model — d-q Frame
 *===========================================================================*/

/** PMSM state vector:
 *   x[0] = d-axis current i_d  [A]
 *   x[1] = q-axis current i_q  [A]
 *   x[2] = electrical speed ω_e [rad/s]
 *   x[3] = rotor position θ_e   [rad]
 */
#define PMSM_STATE_DIM 4
#define PMSM_INPUT_DIM 3

typedef struct {
    double A[PMSM_STATE_DIM * PMSM_STATE_DIM]; /* Jacobian (nonlinear → linearize) */
    double B[PMSM_STATE_DIM * PMSM_INPUT_DIM];
    double x[PMSM_STATE_DIM];
    pmsm_params_t params;
} pmsm_ss_t;

/** Initialize PMSM state-space at operating point */
void pmsm_ss_init(pmsm_ss_t *motor, const pmsm_params_t *p);

/** Nonlinear PMSM state derivative */
void pmsm_ss_deriv(const pmsm_ss_t *motor,
                   const double u[PMSM_INPUT_DIM],
                   double dxdt[PMSM_STATE_DIM]);

/** RK4 integration step for PMSM */
void pmsm_ss_step_rk4(pmsm_ss_t *motor,
                      const double u[PMSM_INPUT_DIM],
                      double dt);

/** Field-oriented control torque from d-q currents */
double pmsm_torque_from_idq(const pmsm_params_t *p, double id, double iq);

/** MTPA (Maximum Torque Per Ampere) current reference */
void pmsm_mtpa_currents(const pmsm_params_t *p, double torque_ref,
                        double *id_ref, double *iq_ref, double v_dc, double omega_e);

/*===========================================================================
 * L3: Clarke and Park Transformations
 *===========================================================================*/

/** Clarke transform: abc → αβ (amplitude-invariant)
 *
 *  [α] = 2/3 * [1  -1/2  -1/2 ] * [a]
 *  [β]        [0  √3/2 -√3/2]   [b]
 *                               [c]
 *
 *  Reference: Krause et al., "Analysis of Electric Machinery" 3rd Ed, Ch.3
 */
void clarke_transform(double a, double b, double c, double *alpha, double *beta);

/** Inverse Clarke: αβ → abc */
void clarke_inverse(double alpha, double beta, double *a, double *b, double *c);

/** Park transform: αβ → dq (rotating frame)
 *
 *  [d] = [ cos(θ_e)  sin(θ_e)] * [α]
 *  [q]   [-sin(θ_e)  cos(θ_e)]   [β]
 */
void park_transform(double alpha, double beta, double theta_e,
                    double *d, double *q);

/** Inverse Park: dq → αβ */
void park_inverse(double d, double q, double theta_e,
                  double *alpha, double *beta);

/** Direct abc → dq0 transform (combined Clarke+Park) */
void abc_to_dq0(double a, double b, double c, double theta_e,
                double *d, double *q, double *z);

/** Direct dq0 → abc transform */
void dq0_to_abc(double d, double q, double z, double theta_e,
                double *a, double *b, double *c);

/*===========================================================================
 * L2: Friction Models (Stribeck Curve)
 *===========================================================================*/

/** Compute friction torque using Stribeck + Coulomb + viscous model
 *
 *  τ_f(ω) = τ_c * sign(ω) + (τ_s - τ_c)*exp(-|ω/ω_s|^δ) * sign(ω) + B*ω
 *
 *  where τ_c = Coulomb, τ_s = static (stiction), ω_s = Stribeck velocity
 *
 *  Reference: Armstrong-Hélouvry, "Control of Machines with Friction", Ch.2
 */
double friction_stribeck(double omega, double tau_coulomb,
                         double tau_stiction, double omega_stribeck,
                         double B_viscous, double delta);

/** Compute friction torque considering zero-velocity regime (Karnopp model) */
double friction_karnopp(double omega, double external_torque,
                        double tau_coulomb, double tau_stiction,
                        double B_viscous, double dv_threshold);

/*===========================================================================
 * L5: Two-Mass System Analysis
 *===========================================================================*/

/** Compute resonance and anti-resonance frequencies */
void two_mass_frequencies(two_mass_system_t *sys);

/** Compute transfer function G(s) = ω_motor(s) / τ_motor(s) for two-mass */
int two_mass_tf_eval(const two_mass_system_t *sys,
                     double s_real, double s_imag,
                     double *g_real, double *g_imag);

/** Compute load-side position for given motor torque profile */
int two_mass_simulate(const two_mass_system_t *sys,
                      const double *tau_m_in, int n_steps, double dt,
                      double *omega_m_out, double *omega_l_out,
                      double *theta_l_out);

#endif /* SERVO_MODEL_H */
