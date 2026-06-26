# mini-power-grid-control

**Power Grid Control — Automation Application Systems**

Module in the mini-automation-theory framework. Implements power system analysis, Automatic Generation Control (AGC), state estimation, economic dispatch, stability analysis, and smart grid control. This is the 10th and final layer — applying all control theory to the electric power grid.

## Module Status: COMPLETE

- **L1 Definitions**: Complete (20+ struct/enum types across 6 headers)
- **L2 Core Concepts**: Complete (12 core concepts with dedicated implementations)
- **L3 Math Structures**: Complete (13 mathematical structures: Ybus, WLS, ODE, eigenvalue, etc.)
- **L4 Fundamental Laws**: Complete (9 laws with code validation: KCL, swing eq, equal area, Gauss-Markov, etc.)
- **L5 Algorithms**: Complete (12 algorithms: Ybus construction, lambda iteration, WLS, RK4, etc.)
- **L6 Canonical Problems**: Complete (5 end-to-end examples: IEEE 9-bus, AGC, ED, SE, SMIB)
- **L7 Applications**: Complete (4 applications: smart grid, demand response, contingency, LCOE)
- **L8 Advanced Topics**: Partial (4/8: LNR test, anti-windup PI, participation factors, persistence forecasting)
- **L9 Research Frontiers**: Partial (documented: 100% inverter grids, autonomous energy, cyber-physical)

**Score: 16/18** (COMPLETE threshold: >=16/18 with L1!=Missing, L4!=Missing)

**include/ + src/ lines (C/H): 3,178** (exceeds 3,000 minimum)

## Core Definitions

| Definition | Type | Header |
|------------|------|--------|
| Complex Power (P+jQ) | struct | power_system_model.h |
| Bus (PQ/PV/Slack) | struct | power_system_model.h |
| Transmission Branch | struct | power_system_model.h |
| Generator (economic) | struct | power_system_model.h |
| Ybus Matrix (G+jB) | struct | power_system_model.h |
| Power System Model | struct | power_system_model.h |
| AGC Area (ACE) | struct | agc_controller.h |
| PI AGC Controller | struct | agc_controller.h |
| Governor-Turbine Model | struct | agc_controller.h |
| Measurement (SE) | struct | state_estimation.h |
| WLS State Estimator | struct | state_estimation.h |
| Economic Dispatch Result | struct | economic_dispatch.h |
| B-Loss Coefficients | struct | economic_dispatch.h |
| Swing Equation State | struct | stability_analysis.h |
| SMIB System | struct | stability_analysis.h |
| Contingency | struct | stability_analysis.h |
| DER / Microgrid | struct | smart_grid.h |

## Core Theorems

| Theorem | Formula | Implementation |
|---------|---------|----------------|
| Kirchhoff Current Law | I = Ybus * V | ybus_build() |
| Power Flow Equations | P+jQ = V * conj(Y*V) | ps_mismatch_P(), ps_mismatch_Q() |
| Swing Equation | 2H*d(omega)/dt = Pm - Pe - D*(omega-1) | sa_swing_rk4_step() |
| Equal Area Criterion | A_acc(delta_cc) = A_dec(delta_cc) | sa_equal_area_cca() |
| Equal Lambda Criterion | dC1/dP1 = dC2/dP2 = ... = lambda | ed_lambda_iteration() |
| Gauss-Markov Theorem | x_hat = (H^T*W*H)^{-1} * H^T*W*z | se_solve_normal_equations() |
| Chi-Squared Test | J(x_hat) ~ chi^2(m-n) | se_chi_squared_test() |
| Betz Limit | Cp_max = 16/27 | sg_wind_power() |
| Frequency Droop Law | Delta_f = -R * Delta_P | agc_steady_state_freq_deviation() |

## Core Algorithms

1. **Ybus Construction** (O(nbr)): Convert branch data to nodal admittance matrix
2. **Power Mismatch** (O(n)): Newton-Raphson residual computation
3. **Lambda Iteration** (O(n_gens * log range/tol)): Economic dispatch via bisection
4. **WLS Normal Equations** (O(n_states^3)): Gaussian elimination with pivoting
5. **Gain Matrix** (O(n_meas * n_states^2)): H^T * W * H computation
6. **Jacobian Construction** (O(n_meas * n_states)): Measurement Jacobian H
7. **RK4 Integration** (O(n_steps)): Swing equation time-domain simulation
8. **Equal Area CCA** (O(log 1/eps)): Newton-Raphson for clearing angle
9. **Battery SOC Tracking** (O(1)): Coulomb counting with efficiency
10. **Microgrid Dispatch** (O(n_ders)): Priority-based DER allocation
11. **LNR Bad Data Detection** (O(n_meas * n_states^2)): Largest normalized residual
12. **Contingency Screening** (O(n_contingencies * n_br)): N-1 severity ranking

## Classic Problems Solved

1. **IEEE 9-Bus Power Flow** (ex_ieee9bus_powerflow.c): Complete Ybus construction
   and power mismatch computation for the WSCC 9-bus test system.
2. **Two-Area AGC Simulation** (ex_agc_twoarea.c): Primary and secondary frequency
   regulation with tie-line bias control (Kundur two-area system).
3. **Economic Dispatch** (ex_economic_dispatch.c): Optimal generation allocation
   for 5 generators meeting 500 MW demand, with and without transmission losses.
4. **State Estimation** (ex_state_estimation.c): WLS estimation with bad data
   detection for a 3-bus system with 11 measurements.
5. **Transient Stability** (ex_transient_stability.c): Equal area criterion,
   CCT computation, and swing curve simulation for SMIB fault scenario.

## Course Alignment

This module covers the common core of power system control from:

| School | Courses |
|--------|---------|
| **MIT** | 6.061 Power Systems, 6.302 Feedback Systems, 6.241 Dynamic Systems |
| **Stanford** | EE 251 Power Economics, EE 261 Power Dynamics, ENGR 105 Feedback |
| **Berkeley** | EE 137A Power Systems, ME 232 Advanced Control |
| **Caltech** | EE 160 Power Systems, CDS 212 Robust Control |
| **ETH Zurich** | 227-0526 Power System Analysis, 227-0530 Power Dynamics & Control |
| **Cambridge** | 3F2 Systems & Control, 4B6 Power Electronics |
| **Georgia Tech** | ECE 6320 Power Systems, ECE 6322 Power Stability |
| **Purdue** | ECE 602 Lumped Systems, ME 597 Advanced Control |
| **Tsinghua** | Power System Analysis, Power System Stability, Smart Grid |

## Build & Test

```bash
make          # Compile all source files
make test     # Run all 42 tests across 6 test suites
make examples # Build all 5 demonstration programs
make clean    # Remove build artifacts
```

## File Inventory

```
mini-power-grid-control/
  Makefile
  README.md                         # This file
  include/
    power_system_model.h            # Core data structures, Ybus, power mismatch
    agc_controller.h                # AGC, ACE, governor-turbine
    state_estimation.h              # WLS state estimation
    economic_dispatch.h             # Economic dispatch, loss formula
    stability_analysis.h            # Transient & small-signal stability
    smart_grid.h                    # DER, microgrid, demand response
  src/
    power_system_model.c            # 397 lines - system creation, Ybus, mismatch
    agc_controller.c                # 274 lines - ACE, PI control, governor
    state_estimation.c              # 556 lines - WLS, Jacobian, bad data
    economic_dispatch.c             # 296 lines - lambda iteration, B-loss
    stability_analysis.c            # 415 lines - swing eq, CCA, eigenvalues
    smart_grid.c                    # 375 lines - solar/wind, battery, dispatch
  tests/                            # 6 test suites, 42 tests total
  examples/                         # 5 end-to-end examples
  docs/                             # Knowledge graph, coverage, gap, alignment, tree
```