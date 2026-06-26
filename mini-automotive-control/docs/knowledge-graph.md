# Knowledge Graph ? mini-automotive-control

## L1: Definitions
| # | Item | C Type | Lean Type | Status |
|---|------|--------|-----------|--------|
| 1 | VehicleState | `typedef struct` (12 DOF) | `VehicleStateLean` | Complete |
| 2 | VehicleParams | `typedef struct` (22 fields) | ? | Complete |
| 3 | PIDGains / PIDState | `typedef struct` | `PIDStateLean` | Complete |
| 4 | BicycleModel | `typedef struct` + `StateSpace` | ? | Complete |
| 5 | FourWheelModel | `typedef struct` (12-state) | ? | Complete |
| 6 | PacejkaCoeffs | `typedef struct` | ? | Complete |
| 7 | TireContact | `typedef struct` | ? | Complete |
| 8 | EngineModel / EngineMap | `typedef struct` | ? | Complete |
| 9 | TransmissionModel | `typedef struct` | ? | Complete |
| 10 | ABSController / ABSWheel | `typedef struct` + enum | ? | Complete |
| 11 | ESCController | `typedef struct` | ? | Complete |
| 12 | SteeringModel | `typedef struct` | ? | Complete |
| 13 | QuarterCarModel | `typedef struct` | ? | Complete |
| 14 | CruiseController / ACCController | `typedef struct` + enum | ? | Complete |
| 15 | SensorData / ActuatorCmd | `typedef struct` | ? | Complete |

## L2: Core Concepts
| # | Concept | Implementation | Status |
|---|---------|---------------|--------|
| 1 | Hierarchical control (low/mid/high) | `control_level_t` enum | Complete |
| 2 | PID with anti-windup | `pid_compute()` | Complete |
| 3 | Feedforward + feedback | `cruise_compute()` | Complete |
| 4 | Sensor fusion (GPS/IMU complementary) | `comp_filter_update()` | Complete |
| 5 | Mode switching (ACC) | `acc_compute()` | Complete |
| 6 | Anti-lock braking principle | `abs_update()` state machine | Complete |
| 7 | Yaw moment control (ESC) | `esc_update()` | Complete |
| 8 | Ride comfort vs. handling trade-off | `active_suspension_lqr_init()` | Complete |
| 9 | Driver assist (EPS) | `eps_assist_torque()` | Complete |

## L3: Mathematical Structures
| # | Structure | File | Status |
|---|-----------|------|--------|
| 1 | State-space (A,B,C,D matrices) | `vehicle_dynamics.h` | Complete |
| 2 | Euler angles / rotation matrices | `global_to_body_velocity()` | Complete |
| 3 | 2D lookup table (engine map) | `table_interp_2d()` | Complete |
| 4 | Friction ellipse | `pacejka_combined()` | Complete |
| 5 | Complex frequency domain concepts | ? (inherited from mini-complex-analysis) | Partial |

## L4: Fundamental Laws
| # | Law/Theorem | C Implementation | Lean Theorem | Status |
|---|------------|------------------|--------------|--------|
| 1 | Newton-Euler (6-DOF) | `fourwheel_dx()` | ? | Complete |
| 2 | Pacejka Magic Formula | `pacejka_fx/fy()` | ? | Complete |
| 3 | Coulomb friction circle | `pacejka_combined()` | ? | Complete |
| 4 | Optimal slip ratio (ABS) | `abs_update()` | `optimal_slip_region` | Complete |
| 5 | BIBO stability | ? | `bibo_closed_loop_stable` | Complete |
| 6 | Lyapunov quadratic form | ? | `lyapunov_nonneg` | Complete |
| 7 | Constant time-gap string stability | `acc_string_stable()` | `string_stable_monotonic` | Complete |
| 8 | Ideal brake distribution | `ideal_brake_balance()` | ? | Complete |
| 9 | Understeer gradient formula | `understeer_gradient()` | `classify_understeer` | Complete |
| 10 | Ackermann steering geometry | ? | `ackermann_steer_angle` | Partial |
| 11 | PI steady-state error elimination | ? | `pi_eliminates_steady_error` | Complete |

## L5: Computational Methods
| # | Algorithm | Function | Complexity | Status |
|---|-----------|----------|------------|--------|
| 1 | PID with filtered derivative + anti-windup | `pid_compute()` | O(1) | Complete |
| 2 | Runge-Kutta 4th order | `rk4_step()`, `vehicle_rk4_step()` | O(1) | Complete |
| 3 | Bilinear interpolation (2D) | `table_interp_2d()` | O(log n) | Complete |
| 4 | Binary search + linear interp (1D) | `table_interp_1d()` | O(log n) | Complete |
| 5 | Bang-bang ABS state machine | `abs_update()` | O(1) | Complete |
| 6 | Rule-based ESC | `esc_update()` | O(1) | Complete |
| 7 | Gain-scheduled EPS | `eps_assist_torque()` | O(1) | Complete |
| 8 | Complementary filter (sensor fusion) | `comp_filter_update()` | O(1) | Complete |
| 9 | Analytical LQR (quarter-car) | `active_suspension_lqr_init()` | O(1) | Complete |
| 10 | Kalman gain (scalar steady-state) | `kalman_gain_scalar()` | O(1) | Complete |
| 11 | Moving average filter | `moving_average()` | O(w) | Complete |
| 12 | Rate limiter | `rate_limit()` | O(1) | Complete |

## L6: Canonical Systems
| # | System | Example | Status |
|---|--------|---------|--------|
| 1 | Highway cruise control | `ex1_cruise_control.c` | Complete |
| 2 | ABS emergency braking | `ex2_abs_braking.c` | Complete |
| 3 | ESC on highway curve | `ex3_esc_stability.c` | Complete |
| 4 | Active suspension ride comfort | `ex4_suspension_comfort.c` | Complete |
| 5 | Bicycle model (lateral dynamics) | `bicycle_model_*()` | Complete |
| 6 | Quarter-car model (vertical dynamics) | `quarter_car_*()` | Complete |
| 7 | Engine idle speed control | `idle_control_compute()` | Complete |

## L7: Applications
| # | Application | Evidence | Status |
|---|-------------|----------|--------|
| 1 | Toyota/Lexus production control | Vehicle parameters from Toyota Camry, Corolla | Complete |
| 2 | ISO 26262 functional safety | `throttle_sensor_diag()`, `compute_asil()` | Complete |
| 3 | Detroit automotive standards | SAE J1979 OBD-II diagnostic model | Complete |
| 4 | ISO 15622:2018 ACC | `acc_init/compute` follows ISO standard | Complete |

## L8: Advanced Topics
| # | Topic | Implementation | Status |
|---|-------|---------------|--------|
| 1 | Adaptive Cruise Control with mode switching | `acc_compute()` | Complete |
| 2 | Hybrid skyhook-groundhook damping | `hybrid_damping_coeff()` | Complete |
| 3 | Active suspension LQR | `active_suspension_lqr_init()` | Complete |
| 4 | Stop-and-Go for traffic jam assist | `stopgo_compute()` | Complete |
| 5 | Sensor fault detection | `wheel_speed_sensor_diag()` | Complete |
| 6 | String stability for platoons | `acc_string_stable()` + Lean proof | Complete |

## L9: Research Frontiers
| # | Topic | Status |
|---|-------|--------|
| 1 | Autonomous driving L4 concepts | Documented (MODE_AUTONOMOUS, sensor fusion) |
| 2 | V2X communication | Documented (data structures) |
| 3 | AI-based perception for control | Documented |
| 4 | Quantum control (N/A for automotive) | Not applicable |
