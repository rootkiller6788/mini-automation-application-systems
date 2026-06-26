/**
 * @file powertrain_control.h
 * @brief Powertrain control ? engine, transmission, torque management.
 *
 * L1: EngineModel, TransmissionModel, TorqueConverter, EngineMap structs
 * L2: Engine torque control, idle speed regulation, gear shift strategy
 * L3: Engine maps as 2D lookup tables, throttle-body dynamics
 * L4: Thermodynamic Otto/Diesel cycle energy balance, torque-speed characteristic
 * L5: PID idle speed control, map-based feedforward, gear scheduling
 * L6: Engine idle speed control canonical problem, Toyota Prius hybrid paradigm
 *
 * Ref: U. Kiencke & L. Nielsen, "Automotive Control Systems", 2nd ed., Springer
 * Ref: Bosch, "Automotive Handbook", 10th ed., 2018
 * Ref: L. Guzzella & C. Onder, "Introduction to Modeling and Control of ICE Systems", 2nd ed.
 * MIT 6.302 Feedback / Berkeley ME232 / Cambridge 4F2 Robust
 */
#ifndef POWERTRAIN_CONTROL_H
#define POWERTRAIN_CONTROL_H

#include "automotive_control.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Engine Model ? torque production and dynamics
 * ========================================================================= */

/**
 * Engine map: 2D lookup table for torque = f(rpm, throttle).
 * Based on engine dynamometer data.
 * rpm_breakpoints[n_rpm]: sorted ascending RPM values
 * throttle_breakpoints[n_thr]: sorted [0,1] throttle values
 * torque_map[n_rpm * n_thr]: row-major torque values [Nm]
 */
typedef struct {
    double *rpm_breakpoints;
    double *throttle_breakpoints;
    double *torque_map;
    int     n_rpm;
    int     n_thr;
    double  max_torque;
    double  max_power_rpm;
    double  fuel_cutoff_rpm;
} EngineMap;

/**
 * EngineModel: complete engine with thermal, mechanical, and control dynamics.
 *
 * State variables:
 *   omega_e: engine angular speed [rad/s]
 *   T_e: engine torque output [Nm]
 *   m_dot_fuel: fuel mass flow rate [kg/s]
 *
 * Engine dynamics:
 *   J_e * d(omega_e)/dt = T_e - T_load - T_friction
 *   tau_e * d(T_e)/dt = T_e_map - T_e  (first-order torque lag)
 *
 * Where T_e_map = f(omega_e, throttle) from engine map.
 * T_friction = f(omega_e, temperature) from Stribeck curve.
 * Ref: Guzzella & Onder, Ch. 2, "Mean-Value Engine Models"
 */
typedef struct {
    double J_e;              /* [kg m^2] engine rotational inertia */
    double V_d;              /* [m^3] engine displacement */
    double tau_e;            /* [s] torque production time constant */
    double eta_vol;          /* [-] volumetric efficiency */
    double lambda_stoich;    /* [-] stoichiometric air/fuel ratio (~14.7) */
    double heating_value;    /* [J/kg] fuel lower heating value */
    EngineMap map;           /* torque lookup table */
    double idle_target_rpm;  /* [rpm] idle speed setpoint */
    double T_friction_nom;   /* [Nm] nominal friction torque at idle */
} EngineModel;

/**
 * Initialize engine model with sensible defaults.
 * type: VEHICLE_TYPE_* determines default sizing.
 * Complexity: O(1)
 */
void engine_model_init(EngineModel *eng, vehicle_type_t vtype);

/**
 * Lookup engine torque from the map given RPM and throttle.
 * Uses bilinear interpolation for smooth output.
 * Complexity: O(log n_rpm + log n_thr)
 */
double engine_torque_lookup(const EngineModel *eng, double rpm, double throttle);

/**
 * Compute engine state derivative.
 * state[0]=omega_e[rad/s], state[1]=T_e[Nm]
 * T_load: load torque from transmission/converter [Nm]
 * dstate[0], dstate[1] output
 * Complexity: O(log n) for map lookup
 */
void engine_state_dx(const EngineModel *eng, const double *state,
                     double throttle, double T_load, double *dstate);

/* =========================================================================
 * L2: Idle Speed Controller
 * ========================================================================= */

/**
 * Engine idle speed controller using PID + feedforward.
 * Maintains target idle RPM against disturbances (A/C, alternator, power steering).
 * Includes anti-windup and bumpless transfer for drive-away.
 * Ref: Kiencke & Nielsen, Ch. 8, "Idle Speed Control"
 */
typedef struct {
    PIDState  pid;
    double    friction_feedforward;  /* [Nm] estimated friction torque */
    double    accessory_load;        /* [Nm] estimated accessory torque */
    double    target_rpm;
    int       is_idle;               /* flag: in idle mode? */
} IdleSpeedController;

/** Initialize idle speed controller. Complexity: O(1) */
void idle_controller_init(IdleSpeedController *isc, double target_rpm,
                          const PIDGains *gains);

/**
 * Compute idle speed control output (throttle command [0,1]).
 * Returns throttle position to maintain idle RPM.
 * Complexity: O(1)
 */
double idle_control_compute(IdleSpeedController *isc, double dt,
                            double current_rpm);

/* =========================================================================
 * L1: Transmission Model
 * ========================================================================= */

/**
 * Transmission model: gear ratios, shift logic, efficiency.
 * Ref: Kiencke & Nielsen, Ch. 9, "Transmission Control"
 */
typedef struct {
    double gear_ratios[8];   /* [0]=final drive, [1..N]=gear ratios */
    double shift_up_rpm[8];  /* upshift threshold per gear [rpm] */
    double shift_dn_rpm[8];  /* downshift threshold per gear [rpm] */
    double efficiency;       /* [-] transmission efficiency (0.85-0.95) */
    int    num_gears;        /* number of forward gears */
    int    current_gear;     /* current gear (1..num_gears, 0=neutral, -1=R) */
    double shift_delay;      /* [s] minimum time between shifts */
    double time_since_shift; /* [s] timer since last shift */
} TransmissionModel;

/** Initialize transmission from vehicle parameters. Complexity: O(1) */
void transmission_init(TransmissionModel *trans, const VehicleParams *vp);

/**
 * Compute output torque and speed after transmission.
 * T_out = T_in * gear_ratio * efficiency
 * omega_out = omega_in / gear_ratio
 * Complexity: O(1)
 */
void transmission_output(const TransmissionModel *trans, double T_in,
                         double omega_in, double *T_out, double *omega_out);

/**
 * Gear shift logic: determine target gear from RPM and throttle.
 * Returns new gear number (may equal current gear).
 * Complexity: O(1)
 */
int transmission_shift_decision(const TransmissionModel *trans, double rpm,
                                double throttle, double dt);

/* =========================================================================
 * L3: Torque Converter Model
 * ========================================================================= */

/**
 * Simplified torque converter model for automatic transmissions.
 * Based on K-factor and torque ratio curves vs. speed ratio.
 * Ref: Kiencke & Nielsen, Ch. 9.3
 */
typedef struct {
    double K_factor_nom;       /* nominal capacity factor */
    double torque_ratio_stall; /* torque multiplication at stall (~2.0) */
    double coupling_rpm;       /* [rpm] coupling point speed ratio */
    int    is_locked;          /* lock-up clutch engaged? */
} TorqueConverter;

/** Initialize torque converter. Complexity: O(1) */
void torque_converter_init(TorqueConverter *tc);

/**
 * Compute torque converter output.
 * speed_ratio = turbine_speed / pump_speed
 * torque_ratio = f(speed_ratio) piecewise function
 * T_turbine = torque_ratio * T_pump
 * Complexity: O(1)
 */
void torque_converter_output(const TorqueConverter *tc, double T_pump,
                             double omega_pump, double omega_turbine,
                             double *T_turbine);

/* =========================================================================
 * L5: Fuel Injection and Emission Models
 * ========================================================================= */

/**
 * Compute fuel mass flow rate from engine operating point.
 * m_dot_fuel = (P_e * BSFC) / 3600
 * where P_e = T_e * omega_e [W], BSFC [g/kWh]
 * Complexity: O(1)
 */
double fuel_flow_rate(double torque_Nm, double rpm, double bsfc_g_per_kWh);

/**
 * Air-fuel ratio controller output (lambda sensor-based).
 * Target: stoichiometric AFR = 14.7 for gasoline engines.
 * lambda = actual_AFR / stoichiometric_AFR
 * lambda < 1: rich mixture, lambda > 1: lean mixture
 * Returns fuel injector pulse width correction [-1, 1].
 * Complexity: O(1)
 */
double lambda_control(double target_lambda, double measured_lambda,
                      const PIDGains *gains, double *integral_state, double dt);

#ifdef __cplusplus
}
#endif

#endif /* POWERTRAIN_CONTROL_H */
