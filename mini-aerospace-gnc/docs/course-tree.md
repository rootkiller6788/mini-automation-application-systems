# Course Tree -- mini-aerospace-gnc

## Upstream Dependencies

This module depends on the following mini-automation-theory modules:

```
0. mini-control-mathematics
    +-> Linear algebra (matrices, vectors, norms, decompositions)
    +-> Differential equations (ODE solvers, numerical integration)
    +-> Probability and statistics (Gaussian distributions)

1. mini-system-modeling
    +-> State-space representation (A,B,C,D)
    +-> Rigid-body dynamics modeling
    +-> Sensor and actuator models

6. mini-state-space-theory
    +-> Controllability and observability
    +-> Canonical forms (for attitude representations)
    +-> State feedback design

7. mini-pole-placement-observer
    +-> Observer design methodology
    +-> Separation principle (estimation + control)

8. mini-kalman-estimation
    +-> Discrete/continuous Kalman filter
    +-> Extended Kalman Filter for nonlinear systems
    +-> Sensor fusion architecture

9. mini-stochastic-control
    +-> LQG control
    +-> Stochastic differential equations
```

## Aerospace-Specific Knowledge Tree

```
Aerospace GNC
|
+-- Orbital Mechanics
|   +-- Two-body problem (Kepler, universal variables)
|   +-- Orbital elements (Keplerian, equinoctial)
|   +-- Perturbations (J2, drag, third-body)
|   +-- Maneuvers (Hohmann, bi-elliptic, plane change)
|   +-- Lambert's problem (orbit determination from r1,r2,dt)
|   +-- Relative motion (Clohessy-Wiltshire equations)
|
+-- Attitude Dynamics and Control
|   +-- Representations (quaternion, DCM, Euler, MRP)
|   +-- Kinematics (dq/dt, dR/dt, dsigma/dt)
|   +-- Dynamics (Euler equations, disturbance torques)
|   +-- Control laws (PD, quaternion feedback, sliding mode)
|   +-- Actuator allocation (RW, CMG, thruster, magnetic)
|
+-- Guidance
|   +-- Intercept guidance (PN, APN, TPN, ZEM-based)
|   +-- Orbital guidance (Lambert iterative, PEG)
|   +-- Entry guidance (Apollo drag reference, bank modulation)
|   +-- Rendezvous guidance (glideslope, CW hopping)
|
+-- Navigation
|   +-- Attitude determination (TRIAD, QUEST, Wahba's problem)
|   +-- Inertial navigation (strapdown mechanization)
|   +-- GPS measurement models (pseudorange, carrier phase)
|   +-- Sensor fusion (EKF, UKF, tight/loose coupling)
|
+-- Reference Frames
    +-- ECI (J2000) <-> ECEF (WGS-84) via GMST
    +-- ECEF <-> Geodetic (Bowring iteration)
    +-- Local tangent planes (NED, ENU)
    +-- Orbital frames (LVLH, VNC, Perifocal)
    +-- Spacecraft body frame
```

## Research Frontiers (L9)

- **Autonomous Rendezvous L4**: Full autonomy without ground intervention
  for deep-space docking and on-orbit servicing
- **Hypersonic Entry Guidance**: Mars EDL, lunar return, aerocapture
- **CPS Security**: Resilient and secure GNC under GPS spoofing/jamming
- **Quantum Navigation**: Atom interferometry for drift-free inertial sensing
- **AI/ML for GNC**: Reinforcement learning for adaptive guidance policies
  in uncertain environments
