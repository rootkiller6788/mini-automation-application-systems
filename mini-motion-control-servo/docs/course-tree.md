# Course Tree — mini-motion-control-servo

## Prerequisite Dependencies

```
mini-motion-control-servo
├── 0. mini-control-mathematics        (Laplace/Z-transform, ODEs, linear algebra)
├── 1. mini-system-modeling            (state-space, transfer functions, DC motor model)
├── 2. mini-time-domain-analysis       (step response, stability analysis)
├── 3. mini-root-locus-method          (pole placement, controller design intuition)
├── 4. mini-frequency-domain           (Bode/Nyquist, gain/phase margin)
├── 5. mini-classical-compensator      (PID design principles, lead/lag)
├── 6. mini-state-space-theory         (controllability, observability, pole placement)
├── 7. mini-pole-placement-observer    (Luenberger observer, separation principle)
├── 8. mini-kalman-estimation          (Kalman filter theory)
└── 9. mini-stochastic-control         (LQG, stochastic optimal control)
```

## Internal Dependency Graph

```
servo_types.h ─────────────────────────────────────────────┐
    │                                                        │
    ├── servo_model.h ──► servo_model.c                      │
    │   (motor models, transforms, friction)                 │
    │                                                        │
    ├── servo_control.h ──► servo_control.c                  │
    │   (PID, cascade, LQR, notch, DOB, FF)                  │
    │   depends: servo_model.h                               │
    │                                                        │
    ├── servo_trajectory.h ──► servo_trajectory.c            │
    │   (trap, S-curve, poly, PVT, cycloidal)                │
    │                                                        │
    ├── servo_observer.h ──► servo_observer.c                │
    │   (Luenberger, Kalman, velocity observer)              │
    │                                                        │
    └── servo_advanced.h ──► servo_advanced.c                │
        (pendulum, ball-beam, CNC, robot, SMC, ILC)         │
        depends: servo_types.h, servo_model.h, servo_control.h
```

## Knowledge Dependency

```
Physics (Newton, Kirchhoff)
    │
    ├── Electromechanical Energy Conversion
    │   └── DC Motor / PMSM models
    │
    ├── Classical Mechanics
    │   ├── Inverted pendulum
    │   ├── Ball-beam system
    │   └── Robot joint dynamics
    │
    └── Tribology (Friction)
        └── Stribeck / Karnopp / Coulomb models

Control Theory
    │
    ├── Classical (PID, Lead-Lag, Loop Shaping)
    │   └── Cascade auto-tuning
    │
    ├── Modern (State-Space, LQR, Observers)
    │   ├── Luenberger → Separation Principle
    │   └── Kalman Filter
    │
    └── Advanced
        ├── Sliding Mode
        ├── Iterative Learning
        └── Adaptive / Gain Scheduling
```
