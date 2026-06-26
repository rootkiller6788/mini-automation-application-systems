/*
 * servo_observer.h — State and Disturbance Observers for Servo Systems
 *
 * Knowledge Coverage:
 *   L1 (Definitions): Luenberger observer, Kalman filter, disturbance observer
 *   L2 (Core Concepts): Separation principle, duality estimation-control
 *   L3 (Mathematical Structures): Linear algebra for observer design
 *   L4 (Foundamental Laws): Luenberger observer convergence theorem
 *   L5 (Computational Methods): Pole placement observer, Kalman recursion
 *
 * Reference: Luenberger (1971), IEEE TAC; Simon, "Optimal State Estimation"
 *            MIT 6.241, Stanford ENGR207B
 */

#ifndef SERVO_OBSERVER_H
#define SERVO_OBSERVER_H

#include "servo_types.h"

/*===========================================================================
 * L1/L4: Luenberger Observer
 *===========================================================================*/

/** Luenberger observer for linear time-invariant systems
 *
 *  Plant:   dx/dt = A*x + B*u
 *           y      = C*x
 *
 *  Observer: dx̂/dt = A*x̂ + B*u + L*(y - C*x̂)
 *
 *  Error dynamics: dẽ/dt = (A - L*C)*ẽ
 *
 *  Theorem (Luenberger): If (A,C) is observable, then L can be chosen
 *  such that eigenvalues of (A-L*C) are placed arbitrarily.
 *
 *  Reference: Luenberger (1964), IEEE Trans. Military Electronics
 */
typedef struct {
    int    n;             /* State dimension                      */
    int    m;             /* Input dimension                      */
    int    p;             /* Output dimension                     */
    double *A;            /* System matrix [n×n]                  */
    double *B;            /* Input matrix [n×m]                   */
    double *C;            /* Output matrix [p×n]                  */
    double *L;            /* Observer gain [n×p]                  */
    double *x_hat;        /* Estimated state [n]                  */
    double *dx_hat;       /* State derivative [n]                 */
    double *y_tilde;      /* Innovation (y - C*x̂) [p]            */
    double *work;         /* Workspace for matrix ops             */
} luenberger_observer_t;

/** Allocate and initialize Luenberger observer */
int luenberger_alloc(luenberger_observer_t *obs, int n, int m, int p);

/** Set system matrices (A, B, C are copied internally) */
void luenberger_set_system(luenberger_observer_t *obs,
                           const double *A, const double *B, const double *C);

/** Design observer gain L via pole placement
 *
 *  Places eigenvalues of (A-L*C) at specified locations poles[0..n-1].
 *  Uses Ackermann-like formula for SISO, numerical optimization for MIMO.
 *
 *  Returns 0 on success, -1 if (A,C) is not observable.
 */
int luenberger_place_poles(luenberger_observer_t *obs,
                           const double *poles);

/** Check observability of (A,C) pair (rank of observability matrix)
 *
 *  O = [C; CA; CA²; ...; CAⁿ⁻¹]^T
 *
 *  Returns 1 if observable, 0 if not.
 */
int luenberger_check_observability(const double *A, const double *C,
                                   int n, int p);

/** Update observer estimate with new measurement
 *
 *  1. Compute innovation y_tilde = y - C*x̂
 *  2. dx̂/dt = A*x̂ + B*u + L*y_tilde
 *  3. x̂ += dx̂/dt * dt     (Euler integration)
 *
 *  Returns 0 on success.
 */
int luenberger_update(luenberger_observer_t *obs,
                      const double *u, const double *y, double dt);

/** Get current state estimate */
void luenberger_get_state(const luenberger_observer_t *obs, double *x_hat);

/** Free observer memory */
void luenberger_free(luenberger_observer_t *obs);

/*===========================================================================
 * L5: Servo-Specific Observer — Velocity from Position
 *===========================================================================*/

/** Reduced-order velocity observer
 *
 *  Only estimates unmeasured velocity from position encoder.
 *  For DC motor with state [i, ω, θ]^T and measurement y = θ:
 *
 *  Reduced observer for [i, ω]^T given θ.
 *
 *  This is the most common observer in industrial servo drives.
 *
 *  Reference: Lorenz & Van Patten (1991), IEEE Trans. Ind. Appl.
 */
typedef struct {
    double A_red[4];      /* Reduced system matrix [2×2]          */
    double L_red[2];      /* Reduced observer gain [2×1]          */
    double x_hat[2];      /* Estimated reduced state [î, ω̂]     */
    double Kt, J, B;      /* Motor parameters                     */
    double Ke, R, L;      /* Motor parameters                     */
    double dt;             /* Sample time                         */
    double vel_est;        /* Estimated velocity output           */
    double acc_est;        /* Estimated acceleration output       */
} vel_observer_t;

/** Initialize velocity observer from motor parameters */
void vel_observer_init(vel_observer_t *vobs, const dc_motor_params_t *p,
                       double bw_hz, double dt);

/** Update velocity estimate from position measurement and voltage input */
double vel_observer_update(vel_observer_t *vobs, double position,
                           double voltage, double dt);

/*===========================================================================
 * L5: Kalman Filter for Servo (Position-Velocity Estimation)
 *===========================================================================*/

/** Kalman filter for DC motor (position + velocity estimation)
 *
 *  Process model (discretized):
 *    x[k+1] = F*x[k] + G*u[k] + w[k],   w ~ N(0, Q)
 *    y[k]   = H*x[k] + v[k],             v ~ N(0, R)
 *
 *  where x = [θ, ω]^T, u = voltage command
 *
 *  Reference: Simon, "Optimal State Estimation", Ch.5
 */
typedef struct {
    double F[4];          /* State transition matrix [2×2]        */
    double G[2];          /* Input matrix [2×1]                   */
    double H[2];          /* Measurement matrix [1×2]             */
    double P[4];          /* Error covariance [2×2]              */
    double Q[4];          /* Process noise covariance [2×2]      */
    double R;             /* Measurement noise covariance [1×1]   */
    double x_hat[2];      /* State estimate [θ̂, ω̂]              */
    double x_pred[2];     /* Predicted state                      */
    double P_pred[4];     /* Predicted covariance                 */
    double K_gain[2];     /* Kalman gain [2×1]                    */
    double dt;             /* Sample time                         */
} kalman_servo_t;

/** Initialize Kalman filter from motor model */
void kalman_servo_init(kalman_servo_t *kf, const dc_motor_params_t *p,
                       double dt, double q_pos, double q_vel,
                       double r_meas);

/** Kalman predict step (time update) */
void kalman_servo_predict(kalman_servo_t *kf, double u);

/** Kalman update step (measurement update) */
void kalman_servo_update(kalman_servo_t *kf, double y_meas);

/** Get current Kalman estimate */
void kalman_servo_get_state(const kalman_servo_t *kf,
                            double *pos_est, double *vel_est);

/*===========================================================================
 * L4: Separation Principle Verification
 *===========================================================================*/

/** Verify separation principle for LTI system
 *
 *  Combined system (plant + observer + state feedback):
 *    [dx/dt ]   [A   -B*K   ] [x  ]
 *    [dẽ/dt] = [0  A-L*C   ] [ẽ]
 *
 *  The eigenvalues of the combined system are the union of
 *  eigenvalues of (A-B*K) and (A-L*C).
 *
 *  Returns 1 if verified (eigenvalues match union), 0 otherwise.
 *
 *  Reference: MIT 6.241, Lecture 15
 */
int verify_separation_principle(const double *A, const double *B,
                                const double *C, const double *K,
                                const double *L, int n, int m, int p);

#endif /* SERVO_OBSERVER_H */
