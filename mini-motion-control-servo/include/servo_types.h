/*
 * servo_types.h — Core Type Definitions for Motion Control Servo Systems
 *
 * Knowledge Coverage:
 *   L1 (Definitions): Motor parameter structs, control configuration types,
 *       enumerations for control modes, failure codes, feedback types
 *   L2 (Core Concepts): Data structures embodying the cascaded control concept,
 *       feedback/feedforward separation, motion profile abstraction
 *
 * Reference: MIT 6.302, Stanford ENGR207B, Berkeley ME232
 * Author: mini-automation-theory
 */

#ifndef SERVO_TYPES_H
#define SERVO_TYPES_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

/*===========================================================================
 * L1: Core Enumerations — Canonical Servo Control Classifications
 *===========================================================================*/

/** Control mode for servo drive (position/velocity/torque cascade) */
typedef enum {
    SERVO_MODE_POSITION      = 0,  /* Outer position loop active */
    SERVO_MODE_VELOCITY      = 1,  /* Velocity loop, position loop bypassed */
    SERVO_MODE_TORQUE        = 2,  /* Direct torque/current control */
    SERVO_MODE_HOMING        = 3,  /* Homing sequence to reference point */
    SERVO_MODE_INTERPOLATED  = 4,  /* PVT (Position-Velocity-Time) interpolation */
    SERVO_MODE_CYCLIC_SYNC   = 5   /* CSP/CSV/CST cyclic synchronous modes */
} servo_mode_t;

/** Motor type supported by the servo model */
typedef enum {
    MOTOR_DC_BRUSHED      = 0,  /* Classical DC motor with brushes */
    MOTOR_BLDC_TRAPEZOIDAL = 1,  /* Brushless DC with trapezoidal BEMF */
    MOTOR_PMSM_SINUSOIDAL  = 2,  /* Permanent magnet synchronous, sinusoidal */
    MOTOR_STEPPER          = 3,  /* Stepper motor, open/closed loop */
    MOTOR_LINEAR_VOICE_COIL = 4, /* Voice coil actuator, short stroke */
    MOTOR_INDUCTION        = 5   /* AC induction motor with VFD */
} motor_type_t;

/** Feedback sensor type */
typedef enum {
    FEEDBACK_INCREMENTAL_ENCODER = 0,  /* Quadrature incremental encoder */
    FEEDBACK_ABSOLUTE_ENCODER   = 1,  /* Absolute position encoder (SSI/BiSS) */
    FEEDBACK_RESOLVER           = 2,  /* Electromagnetic resolver */
    FEEDBACK_HALL_SENSORS       = 3,  /* Hall-effect commutation sensors */
    FEEDBACK_ANALOG_TACH        = 4,  /* Analog tachometer for velocity */
    FEEDBACK_LINEAR_ENCODER     = 5   /* Glass-scale linear encoder */
} feedback_type_t;

/** PID structure form (parallel vs ideal/series) */
typedef enum {
    PID_FORM_PARALLEL = 0,      /* u = Kp*e + Ki*∫e + Kd*de/dt */
    PID_FORM_IDEAL    = 1,      /* u = Kp*(e + 1/Ti*∫e + Td*de/dt) */
    PID_FORM_SERIES   = 2       /* u = Kc*(1 + 1/(τi*s))*(1 + τd*s) */
} pid_form_t;

/** Error/fault codes for servo system */
typedef enum {
    SERVO_OK                  = 0,
    SERVO_ERR_OVERCURRENT     = 1,
    SERVO_ERR_OVERVOLTAGE     = 2,
    SERVO_ERR_UNDERVOLTAGE    = 3,
    SERVO_ERR_OVERTEMP_MOTOR  = 4,
    SERVO_ERR_OVERTEMP_DRIVE  = 5,
    SERVO_ERR_FOLLOWING_ERROR = 6,   /* Position tracking error exceeds limit */
    SERVO_ERR_ENCODER_FAULT   = 7,
    SERVO_ERR_COMMUTATION     = 8,
    SERVO_ERR_BRAKE_OVERRIDE  = 9,
    SERVO_ERR_COMM_LOST       = 10,
    SERVO_ERR_ESTOP           = 11,
    SERVO_ERR_PHASE_LOSS      = 12,
    SERVO_ERR_WINDUP_LIMIT    = 13
} servo_error_t;

/*===========================================================================
 * L1: Core Data Structures — Motor Model Parameters
 *===========================================================================*/

/** DC brushed motor parameters (canonical model)
 *
 *  Governing equation:
 *    V = R*i + L*di/dt + Ke*ω
 *    J*dω/dt = Kt*i - B*ω - τ_load - τ_coulomb*sign(ω)
 *
 *  Transfer function from voltage to speed (neglecting inductance):
 *    G(s) = Kt / (J*L*s^2 + (J*R+B*L)*s + B*R + Ke*Kt)
 *
 *  Reference: MIT 6.302 Lecture 5, Ogata Chapter 3
 */
typedef struct {
    double R;             /* Armature resistance [Ω]             */
    double L;             /* Armature inductance [H]             */
    double Ke;            /* Back-EMF constant [V/(rad/s)]       */
    double Kt;            /* Torque constant [N·m/A], Kt ≈ Ke    */
    double J;             /* Rotor inertia [kg·m²]               */
    double B;             /* Viscous friction coefficient [N·m/(rad/s)] */
    double tau_coulomb;   /* Coulomb friction torque [N·m]       */
    double tau_stiction;  /* Static friction (Stribeck) [N·m]    */
    double omega_stribeck;/* Stribeck velocity [rad/s]           */
    double T_rated;       /* Rated continuous torque [N·m]       */
    double I_rated;       /* Rated continuous current [A]        */
    double T_peak;        /* Peak torque [N·m]                   */
    double I_peak;        /* Peak current [A]                    */
    double omega_max;     /* Max mechanical speed [rad/s]        */
    double N_pole_pairs;  /* Number of pole pairs                */
} dc_motor_params_t;

/** BLDC / PMSM motor parameters
 *
 *  d-q frame model (Park transformation):
 *    vd = R*id + Ld*did/dt - ωe*Lq*iq
 *    vq = R*iq + Lq*diq/dt + ωe*(Ld*id + λm)
 *    τ = (3/2)*N_pp*(λm*iq + (Ld-Lq)*id*iq)
 *
 *  Reference: Berkeley ME232, ETH 151-0555
 */
typedef struct {
    double R;             /* Phase resistance [Ω]                */
    double Ld;            /* d-axis inductance [H]               */
    double Lq;            /* q-axis inductance [H]               */
    double lambda_m;      /* PM flux linkage [Wb]                */
    double N_pp;          /* Pole pairs                          */
    double J;             /* Rotor inertia [kg·m²]               */
    double B;             /* Viscous damping [N·m/(rad/s)]       */
    double tau_coulomb;   /* Coulomb friction [N·m]              */
    double T_rated;       /* Rated torque [N·m]                  */
    double I_rated;       /* Rated phase current (RMS) [A]       */
    double omega_max_elec;/* Max electrical frequency [rad/s]    */
    double V_dc_bus;      /* DC bus voltage [V]                  */
} pmsm_params_t;

/*===========================================================================
 * L1: Control Configuration Structures
 *===========================================================================*/

/** PID controller gains (for each cascade loop)
 *
 *  Standard parallel form:
 *    u(t) = Kp * e(t) + Ki * ∫₀ᵗ e(τ)dτ + Kd * de(t)/dt
 *
 *  Discretized with backward Euler (Ts = sample time):
 *    u[k] = Kp*e[k] + Ki*Ts*Σe + (Kd/Ts)*(e[k]-e[k-1])
 *
 *  Reference: Åström & Hägglund, "PID Controllers" 2nd Ed, Ch.2-3
 */
typedef struct {
    double Kp;            /* Proportional gain                    */
    double Ki;            /* Integral gain                        */
    double Kd;            /* Derivative gain                      */
    double N;             /* Derivative filter coefficient (Td/N) */
    double Td_alpha;      /* Setpoint weighting for derivative    */
    double b;             /* Setpoint weighting for proportional  */
    double Ts;            /* Sample time [s]                      */
    double out_min;       /* Output lower saturation limit        */
    double out_max;       /* Output upper saturation limit        */
    double integ_min;     /* Integral anti-windup lower limit     */
    double integ_max;     /* Integral anti-windup upper limit     */
    double deriv_prev;    /* Previous derivative term (internal)  */
    double integ_accum;   /* Accumulated integral (internal)      */
    double error_prev;    /* Previous error for D term (internal) */
    int    anti_windup;   /* Anti-windup method: 0=clamp 1=back-calc 2=conditional */
    double backcalc_gain; /* Back-calculation gain for anti-windup */
} pid_controller_t;

/** Cascaded servo controller structure
 *
 *  Typical industrial cascade (outer→inner):
 *    Position Loop → Velocity Loop → Torque/Current Loop → Motor+Load
 *
 *  Each loop can be P, PI, PID, or PDF (pseudo-derivative feedback).
 *  The torque loop is typically PI at 1-10kHz, velocity loop PI at 100-1000Hz,
 *  position loop P/PI at 10-100Hz.
 *
 *  Reference: Ellis, "Control System Design Guide" 4th Ed, Ch.4-8
 */
typedef struct {
    pid_controller_t pos_pid;    /* Position loop controller      */
    pid_controller_t vel_pid;    /* Velocity loop controller      */
    pid_controller_t torq_pid;   /* Torque/current loop controller*/
    int    pos_loop_enabled;     /* Enable position loop          */
    int    vel_loop_enabled;     /* Enable velocity loop          */
    int    torq_loop_enabled;    /* Enable torque loop            */
    double vel_ff_gain;          /* Velocity feedforward gain     */
    double acc_ff_gain;          /* Acceleration feedforward gain */
    double torq_ff_gain;         /* Torque feedforward gain       */
    double pos_error_limit;      /* Following error limit [rad]   */
    int    use_pdf;              /* Use pseudo-derivative feedback */
} cascade_controller_t;

/*===========================================================================
 * L1: Motion Profile and State Structures
 *===========================================================================*/

/** Trapezoidal velocity profile parameters
 *
 *  Phases: acceleration → constant velocity → deceleration
 *    t ∈ [0, t_acc]:          a(t) = a_max,  v(t) = a_max*t,  x(t) = 0.5*a_max*t²
 *    t ∈ [t_acc, t_dec]:      a(t) = 0,      v(t) = v_max,    x(t) = v_max*(t-0.5*t_acc)
 *    t ∈ [t_dec, t_total]:    a(t) = -a_max, v(t) = v_max - a_max*(t-t_dec)
 *
 *  Reference: Biagiotti & Melchiorri, "Trajectory Planning", Ch.2
 */
typedef struct {
    double pos_start;     /* Starting position [rad]              */
    double pos_target;    /* Target position [rad]                */
    double v_max;         /* Maximum velocity [rad/s]             */
    double a_max;         /* Maximum acceleration [rad/s²]        */
    double d_max;         /* Maximum deceleration [rad/s²]        */
    double j_max;         /* Maximum jerk (S-curve) [rad/s³]      */
    double t_total;       /* Total motion time [s] (computed)     */
    int    use_s_curve;   /* Use S-curve (jerk-limited) profile   */
} motion_profile_t;

/** Instantaneous servo state (for feedback)
 *
 *  This struct captures the full observable state at one sample instant.
 */
typedef struct {
    double position;      /* Angular position [rad]               */
    double velocity;      /* Angular velocity [rad/s]             */
    double acceleration;  /* Angular acceleration [rad/s²]        */
    double torque;        /* Motor torque [N·m]                   */
    double current;       /* Motor current [A]                    */
    double voltage;       /* Applied voltage [V]                  */
    double position_ref;  /* Reference position [rad]             */
    double velocity_ref;  /* Reference velocity [rad/s]           */
    double torque_ref;    /* Reference torque [N·m]               */
    double pos_error;     /* Position tracking error [rad]        */
    double vel_error;     /* Velocity tracking error [rad/s]      */
    double temperature;   /* Motor winding temperature [°C]       */
    uint64_t timestamp_us;/* Microsecond timestamp                */
    servo_error_t fault;  /* Active fault code                    */
} servo_state_t;

/** System identification result for servo tuning */
typedef struct {
    double K_dc;          /* DC gain of plant                     */
    double tau_mech;      /* Mechanical time constant [s]         */
    double tau_elec;      /* Electrical time constant [s]         */
    double zeta;          /* Damping ratio                        */
    double omega_n;       /* Natural frequency [rad/s]            */
    double B_fric;        /* Identified viscous friction          */
    double T_coulomb;     /* Identified Coulomb friction          */
    double J_ident;       /* Identified inertia [kg·m²]           */
    double J_ratio;       /* Load-to-motor inertia ratio          */
    double backlash_deg;  /* Identified backlash [degrees]        */
    double bandwidth_cl;  /* Closed-loop bandwidth estimate [Hz]  */
} sysid_result_t;

/*===========================================================================
 * L2: Feedback Concept — Double-mass Resonant Load
 *===========================================================================*/

/** Two-mass resonant system (motor + load via flexible coupling)
 *
 *  Transfer function from motor torque to motor speed:
 *    ω_m / τ_m = (J_l*s² + B_l*s + K_s) / (s * D(s))
 *    where D(s) = J_m*J_l*s³ + (J_m*B_l + J_l*B_m)*s²
 *               + (J_m*K_s + J_l*K_s + B_m*B_l)*s + (B_m*K_s + B_l*K_s)
 *
 *  Anti-resonance frequency: ω_AR = sqrt(K_s / J_l)
 *  Resonance frequency:      ω_R  = sqrt(K_s * (J_m+J_l) / (J_m*J_l))
 *
 *  Reference: Ellis, "Control System Design Guide" 4th Ed, Ch.12
 */
typedef struct {
    double J_m;           /* Motor inertia [kg·m²]                */
    double J_l;           /* Load inertia [kg·m²]                 */
    double K_s;           /* Shaft stiffness [N·m/rad]            */
    double B_s;           /* Shaft damping [N·m/(rad/s)]          */
    double B_m;           /* Motor viscous friction [N·m/(rad/s)] */
    double B_l;           /* Load viscous friction [N·m/(rad/s)]  */
    double omega_ar;      /* Anti-resonance frequency [rad/s]     */
    double omega_r;       /* Resonance frequency [rad/s]          */
    double J_total;       /* Total reflected inertia [kg·m²]      */
} two_mass_system_t;

/*===========================================================================
 * L1: CANopen / EtherCAT overlaid PDO mapping (industry standard)
 *===========================================================================*/

/** Process Data Object mapping for CiA 402 drive profile */
typedef struct {
    uint16_t controlword;        /* 0x6040: Controlword           */
    int32_t  target_position;    /* 0x607A: Target position       */
    int32_t  target_velocity;    /* 0x60FF: Target velocity       */
    int16_t  target_torque;      /* 0x6071: Target torque         */
    uint32_t profile_accel;      /* 0x6083: Profile acceleration  */
    uint32_t profile_decel;      /* 0x6084: Profile deceleration  */
    uint16_t statusword;         /* 0x6041: Statusword            */
    int32_t  actual_position;    /* 0x6064: Actual position       */
    int32_t  actual_velocity;    /* 0x606C: Actual velocity       */
    int16_t  actual_torque;      /* 0x6077: Actual torque         */
    int16_t  actual_current;     /* 0x6078: motor current         */
    uint16_t error_code;         /* 0x603F: Error code            */
    uint8_t  modes_of_operation; /* 0x6060: Modes of operation    */
    uint8_t  modes_display;      /* 0x6061: Modes of operation display */
} cia402_pdo_t;

#endif /* SERVO_TYPES_H */
