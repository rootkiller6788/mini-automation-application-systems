# Knowledge Graph — mini-power-grid-control

## L1: Definitions

| Entry | C Implementation | Header |
|-------|-----------------|--------|
| ComplexPower (P+jQ) | `typedef struct { double P, Q; }` | power_system_model.h |
| BusType (PQ, PV, Slack) | `typedef enum { BUS_PQ, BUS_PV, BUS_SLACK }` | power_system_model.h |
| Bus (voltage, load, generation) | `typedef struct { ... } Bus` | power_system_model.h |
| Branch (R, X, B, tap, phase) | `typedef struct { ... } Branch` | power_system_model.h |
| Generator (limits, costs, ramp) | `typedef struct { ... } Generator` | power_system_model.h |
| PowerSystem model | `typedef struct { ... } PowerSystem` | power_system_model.h |
| YbusMatrix (G+jB) | `typedef struct { ... } YbusMatrix` | power_system_model.h |
| PowerFlowResult | `typedef struct { ... } PowerFlowResult` | power_system_model.h |
| AGCArea, ACE | `typedef struct { ... } AGCArea` | agc_controller.h |
| AGCController (PI) | `typedef struct { ... } AGCController` | agc_controller.h |
| GovernorTurbine model | `typedef struct { ... } GovernorTurbine` | agc_controller.h |
| Measurement, MeasurementType | `typedef struct { ... } Measurement` | state_estimation.h |
| SEEstimator (WLS) | `typedef struct { ... } SEEstimator` | state_estimation.h |
| GeneratorEcon (cost function) | `typedef struct { ... } GeneratorEcon` | economic_dispatch.h |
| EDResult (dispatch solution) | `typedef struct { ... } EDResult` | economic_dispatch.h |
| BLossCoeff (Kron loss formula) | `typedef struct { ... } BLossCoeff` | economic_dispatch.h |
| SwingEq (rotor dynamics) | `typedef struct { ... } SwingEq` | stability_analysis.h |
| SMIB system | `typedef struct { ... } SMIB` | stability_analysis.h |
| Contingency | `typedef struct { ... } Contingency` | stability_analysis.h |
| DER, Microgrid | `typedef struct { ... } DER, Microgrid` | smart_grid.h |

## L2: Core Concepts

| Concept | Implementation |
|---------|---------------|
| Power balance | `ps_bus_net_injection()`, `ps_total_load()` |
| Frequency regulation (primary/secondary/tertiary) | `agc_primary_response()`, `agc_controller_step()` |
| Area Control Error | `agc_compute_ACE()` |
| Tie-line bias control | `agc_tie_line_power_step()` |
| Observability (state estimation) | `se_check_observability()` |
| Bad data detection | `se_detect_bad_data()`, `se_chi_squared_test()` |
| Equal incremental cost | `ed_incremental_cost()`, `ed_lambda_iteration()` |
| Merit order dispatch | `ed_merit_order()` |
| Rotor angle stability | `sa_swing_rk4_step()`, `sa_swing_simulate()` |
| Voltage stability | `sa_max_power_transfer()`, `sa_voltage_stability_L_index()` |
| Islanding detection | `sg_islanding_detect_rocof()` |
| Self-sufficiency (microgrid) | `sg_microgrid_self_sufficiency()` |

## L3: Mathematical Structures

| Structure | Implementation |
|-----------|---------------|
| Ybus = G + jB (complex linear system) | `ybus_allocate()`, `ybus_build()` |
| Power flow equations (nonlinear) | `ps_mismatch_P()`, `ps_mismatch_Q()` |
| Newton-Raphson residual | `ps_mismatch_P()`, `ps_mismatch_Q()` |
| WLS optimization | `se_wls_iteration()`, `se_build_gain_matrix()` |
| Jacobian matrix H | `se_build_jacobian()` |
| Gain matrix G = H^T*W*H | `se_build_gain_matrix()` |
| Lambda iteration (root-finding) | `ed_lambda_iteration()` |
| B-coefficient loss formula (quadratic) | `ed_compute_losses()` |
| Swing equation (nonlinear ODE) | `sa_swing_rk4_step()` |
| Eigenvalue problem (2x2) | `sa_eigenvalues_2x2()` |
| Solar irradiance model (physics) | `sg_solar_power()` |
| Wind power cubic law | `sg_wind_power()` |
| LCOE financial model | `sg_lcoe()` |

## L4: Fundamental Laws/Theorems

| Theorem/Law | Formula | Implementation |
|-------------|---------|---------------|
| Kirchhoff Current Law (Ybus) | I = Y*V | `ybus_build()` |
| Power flow equations | P+jQ = V * conj(I) | `ps_mismatch_P()`, `ps_mismatch_Q()` |
| Swing equation | 2H*d(omega)/dt = P_m - P_e - D*(omega-1) | `sa_swing_rk4_step()` |
| Equal area criterion | A_acc = A_dec for CCA | `sa_equal_area_cca()` |
| Equal incremental cost (lambda) | dC1/dP1 = dC2/dP2 = ... = lambda | `ed_lambda_iteration()` |
| Gauss-Markov (WLS optimal) | x_hat = (H^T*W*H)^{-1} * H^T*W*z | `se_solve_normal_equations()` |
| Chi-squared test | J(x_hat) ~ chi^2(m-n) | `se_chi_squared_test()` |
| Betz limit (wind) | Cp_max = 16/27 = 0.593 | `sg_wind_power()` |
| Frequency droop law | Delta_f = -R * Delta_P | `agc_steady_state_freq_deviation()` |

## L5: Computational Algorithms

| Algorithm | Complexity | Implementation |
|-----------|-----------|---------------|
| Ybus construction | O(nbr) | `ybus_build()` |
| Power mismatch (NR residual) | O(n) | `ps_mismatch_P()`, `ps_mismatch_Q()` |
| Lambda iteration (bisection) | O(n_gens * log(range/tol)) | `ed_lambda_iteration()` |
| WLS normal equations (Gaussian elim) | O(n_states^3) | `se_solve_normal_equations()` |
| Gain matrix H^T*W*H | O(n_meas * n_states^2) | `se_build_gain_matrix()` |
| Jacobian construction | O(n_meas * n_states) | `se_build_jacobian()` |
| RK4 integration (swing eq) | O(n_steps) | `sa_swing_rk4_step()` |
| Equal area CCA (Newton-Raphson) | O(log(1/eps)) | `sa_equal_area_cca()` |
| Battery SOC tracking | O(1) | `sg_battery_soc_update()` |
| Microgrid dispatch | O(n_ders) | `sg_microgrid_dispatch()` |
| LNR bad data detection | O(n_meas * n_states^2) | `se_detect_bad_data()` |
| Contingency screening | O(n_contingencies * n_br) | `sa_contingency_screening()` |

## L6: Canonical Systems

| System | Example |
|--------|---------|
| IEEE 9-bus system | `ex_ieee9bus_powerflow.c` |
| Kundur two-area AGC system | `ex_agc_twoarea.c` |
| 5-generator economic dispatch | `ex_economic_dispatch.c` |
| 3-bus state estimation | `ex_state_estimation.c` |
| SMIB transient stability | `ex_transient_stability.c` |

## L7: Applications

| Application | Implementation | Keywords |
|-------------|---------------|----------|
| Smart microgrid dispatch | `sg_microgrid_dispatch()` | smart grid, DER |
| Demand response | `sg_demand_response_curtailment()` | price elasticity |
| N-1 contingency screening | `sa_contingency_screening()` | grid reliability |
| LCOE for DER planning | `sg_lcoe()` | renewable economics |

## L8: Advanced Topics

| Topic | Implementation |
|-------|---------------|
| Largest Normalized Residual (LNR) test | `se_detect_bad_data()` |
| Anti-windup PI for AGC | `agc_controller_step()` |
| Participation factor analysis | `sa_participation_factors()` |
| Persistence forecasting | `sg_forecast_solar_persistence()` |

## L9: Research Frontiers

| Topic | Documentation | Status |
|-------|---------------|--------|
| 100% inverter-based grids | this doc | Documented |
| Autonomous energy systems | this doc | Documented |
| Cyber-physical security (SE) | `se_detect_bad_data()` | Partial impl |