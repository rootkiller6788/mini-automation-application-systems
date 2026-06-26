# Mini Automation Application Systems

A collection of **from-scratch, zero-dependency C implementations** of automation and control theory applied to real-world engineering systems. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating physical system dynamics, control algorithms, and estimation techniques into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-aerospace-gnc](mini-aerospace-gnc/) | Spacecraft attitude kinematics/dynamics, attitude/orbit control, actuation allocation, reference frames | MIT 16.30, MIT 16.842, Stanford AA271A |
| [mini-automotive-control](mini-automotive-control/) | Automotive control systems, braking/steering control (ABS, ESC, EPS, AFS), cruise control | MIT 6.302, Stanford ME227 |
| [mini-autonomous-vehicle](mini-autonomous-vehicle/) | Collision checking, obstacle avoidance, path planning, path tracking | MIT 6.4200, Stanford CS330 |
| [mini-building-energy-control](mini-building-energy-control/) | Building thermal dynamics (RC network, zone models), MPC for thermal management, energy optimization | MIT 4.463, Stanford CEE241 |
| [mini-motion-control-servo](mini-motion-control-servo/) | Servo PID/cascade/feedforward/LQR, DC/BLDC/PMSM motor models, state/disturbance observers, trajectory planning | MIT 6.302, Stanford ENGR207B |
| [mini-power-grid-control](mini-power-grid-control/) | AGC/load frequency control, economic dispatch, power system modeling (Ybus), smart grid/DER, stability analysis, state estimation | MIT 6.061, Stanford EE261 |
| [mini-process-control-reactor](mini-process-control-reactor/) | Numerical utilities for process control, reactor control strategies (PID, MPC, cascade), reactor dynamic models | MIT 10.450, Stanford CEE261C |
| [mini-robotics-manipulation](mini-robotics-manipulation/) | DH kinematics (FK, IK, Jacobian), Newton-Euler/Lagrangian dynamics, computed torque/impedance/adaptive control, trajectory planning | MIT 6.302, Stanford ENGR207B |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and physical system derivations
- **Practical control systems** — GNC flight controllers, automotive ECUs, robot joint servos, power grid dispatchers, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-aerospace-gnc
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-automation-application-systems/
├── mini-aerospace-gnc/            # Spacecraft Guidance, Navigation & Control
├── mini-automotive-control/       # Automotive Control Systems
├── mini-autonomous-vehicle/       # Autonomous Vehicle Planning & Control
├── mini-building-energy-control/  # Building Energy Management & MPC
├── mini-motion-control-servo/     # Motion Control & Servo Systems
├── mini-power-grid-control/       # Power Grid Control & Stability
├── mini-process-control-reactor/  # Process Control & Reactor Systems
└── mini-robotics-manipulation/    # Robotics Manipulation & Control
```

## License

MIT
