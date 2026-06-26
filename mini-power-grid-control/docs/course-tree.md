# Course Tree — mini-power-grid-control

## Prerequisites (what you should know before)

### Direct prerequisites
- Circuit theory (KCL, KVL, phasors) — fundamental
- Linear algebra (matrices, eigenvalues, Gaussian elimination) — for Ybus, power flow, state estimation
- Differential equations (ODEs) — for swing equation, governor dynamics
- Feedback control (PID, stability margins) — for AGC, droop control
- Optimization (quadratic programming, KKT) — for economic dispatch

### Via mini-automation-theory
- `mini-control-mathematics`: Complex numbers for phasor analysis
- `mini-system-modeling`: Transfer functions for governor-turbine models
- `mini-time-domain-analysis`: Step response of AGC systems
- `mini-root-locus-method`: Stability analysis of power system controllers
- `mini-frequency-domain`: Nyquist/Bode for AGC tuning
- `mini-state-space-theory`: State estimation, observability
- `mini-pole-placement-observer`: Luenberger observer for state estimation
- `mini-kalman-estimation`: Dynamic state estimation (L8 gap)
- `mini-stochastic-control`: Stochastic optimization for dispatch under uncertainty

## What this module enables

### Downstream applications
- `mini-aerospace-gnc`: Power management in spacecraft
- `mini-building-energy-control`: Building microgrid optimization
- `mini-autonomous-vehicle`: EV charging coordination
- `mini-process-control-reactor`: Industrial load control

### Real-world systems
- ISO/RTO market operations (economic dispatch, LMP)
- Utility control centers (AGC, state estimation)
- Microgrid controllers (islanding, dispatch)
- Renewable plant controllers (forecasting, curtailment)