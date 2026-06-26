# Course Tree: mini-process-control-reactor

## Prerequisites (must be completed before this module)

```
0. mini-control-mathematics/
   └── Linear algebra, ODEs, complex analysis, Laplace transform
1. mini-system-modeling/
   └── Transfer functions, state-space models, system identification
2. mini-time-domain-analysis/
   └── Stability, Lyapunov methods, transient response
4. mini-frequency-domain/
   └── Bode, Nyquist, stability margins
5. mini-classical-compensator/
   └── PID design, lead-lag, loop shaping
6. mini-state-space-theory/
   └── Controllability, observability, pole placement, LQR
7. mini-pole-placement-observer/
   └── Luenberger observer, separation principle
8. mini-kalman-estimation/
   └── Kalman filter, EKF, UKF
```

## Internal Dependencies

```
reactor_model.h/.c          [Foundation: kinetics, ODEs, stability]
    │
    ├──→ reactor_control.h/.c    [PID, cascade, MPC, advanced control]
    │       └── uses: process_utils.h, reactor_model.h
    │
    ├──→ reactor_observer.h/.c   [Luenberger, KF, EKF, UKF, MHE]
    │       └── uses: process_utils.h, reactor_model.h
    │
    ├──→ reactor_safety.h/.c     [Runaway, SIL, LOPA, HAZOP]
    │       └── uses: reactor_model.h
    │
    └──→ process_utils.h/.c      [Linear algebra, ODE, optimization, DSP]
            └── uses: (standalone numerical library)
```

## Knowledge Flow

```
Chemical Engineering Basics
    │
    ├─ Reaction Kinetics ──→ Arrhenius Law ──→ Rate Expressions (L2)
    │                                           │
    ├─ Conservation Laws ──→ Mass Balance ─────┤
    │                       Energy Balance ────┤
    │                                           ▼
    │                              Reactor ODE Systems (L3)
    │                                      │
    │                    ┌─────────────────┼─────────────────┐
    │                    ▼                 ▼                  ▼
    │             Steady-State       Dynamic Sim          Linearization
    │             (Newton, bifur)    (RK4, Euler)         (Jacobian)
    │                    │                 │                  │
    │                    ▼                 ▼                  ▼
    │             Stability Analysis   Control Design    Observer Design
    │             (Semenov, V.H.)     (PID, MPC, MRAC)  (EKF, UKF, MHE)
    │                                                       │
    └─ Safety Engineering ──────────────┘                   │
         (SIL, LOPA, HAZOP)                                  │
                                                             ▼
                                              Industrial Applications
                                              (Refinery, Pharma, Polymers)
```

## Learning Path

1. **Start**: `reactor_model.h` → understand reactor types and kinetics
2. **Core**: `reactor_model.c` → implement reactor simulation
3. **Control**: `reactor_control.c` → add PID, cascade, advanced control
4. **Estimation**: `reactor_observer.c` → state estimation for unmeasured variables
5. **Safety**: `reactor_safety.c` → runaway prevention and SIL assessment
6. **Numerics**: `process_utils.c` → underlying numerical backbone
