# Course Dependency Tree --- mini-building-energy-control

## Prerequisites
```
0. mini-control-mathematics
  +-- mini-complex-analysis (Laplace, Z-transform)
  +-- mini-linear-algebra-control (matrix ops, state-space)
  +-- mini-ode-fundamentals (thermal ODEs)
  +-- mini-optimization-basics (LP, QP, DP)
  +-- mini-probability-stochastic (Kalman basics)
  +-- mini-numerical-methods-control (simplex, gradient)

1. mini-system-modeling
  +-- mini-transfer-function (building transfer functions)
  +-- mini-block-diagram (HVAC control loops)
  +-- mini-fluid-thermal-modeling (heat transfer, RC)
  +-- mini-linearization (building model linearization)

6. mini-state-space-theory
  +-- (state-space building models, controllability)

7. mini-pole-placement-observer
  +-- (disturbance observer for offset-free control)

8. mini-kalman-estimation
  +-- (state estimation for building zones)

9. mini-stochastic-control
  +-- (stochastic MPC, chance constraints)
  +-- (LQG for building control)
```

## Downstream
- 3. mini-root-locus-method (HVAC loop stability)
- 10. Any building energy application
- Smart grid / DER integration applications
