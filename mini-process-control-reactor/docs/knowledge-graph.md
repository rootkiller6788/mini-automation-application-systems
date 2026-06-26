# Knowledge Graph: mini-process-control-reactor

## L1: Definitions (Complete)
- `reactor_type_t`: CSTR, PFR, Batch, Semi-Batch, PBR, CSTR Cascade
- `reaction_order_t`: Zero, First, Second, Michaelis-Menten, Langmuir-Hinshelwood
- `phase_type_t`: Liquid, Gas, Slurry, Gas-Liquid, Trickle Bed
- `species_t`: Chemical species with MW, density, Cp, heat of formation
- `reaction_t`: Stoichiometry + Arrhenius kinetics + enzyme/catalytic params
- `thermo_props_t`: Density, Cp, thermal conductivity, viscosity, diffusivity
- `cstr_state_t`: CSTR state vector (concentrations, temperature, flow)
- `pfr_state_t`: Plug flow reactor spatial discretization
- `batch_state_t`: Batch reactor state with elapsed time
- `pid_controller_t`: PID with anti-windup, derivative filtering
- `cascade_controller_t`: Primary+secondary PID cascade
- `feedforward_controller_t`: FF+FB combined control
- `ratio_controller_t`: Ratio control for blending
- `gain_scheduled_t`: Multi-region PID scheduling
- `split_range_controller_t`: Heating/cooling split-range
- `mpc_config_t`: MPC configuration and state
- `luenberger_observer_t`: Luenberger observer structure
- `kalman_bucy_t`: Continuous-time Kalman-Bucy filter
- `extended_kalman_filter_t`: EKF for nonlinear systems
- `unscented_kalman_filter_t`: UKF with sigma points
- `safety_limits_t`: Reactor safety operational limits
- `reactor_safety_state_t`: Runtime safety monitoring state

## L2: Core Concepts (Complete)
- Mass balance in CSTR/PFR/Batch reactors
- Energy balance with heat of reaction and jacket cooling
- Arrhenius temperature dependence
- Michaelis-Menten enzyme kinetics
- Langmuir-Hinshelwood heterogeneous catalysis
- Damkohler number (reaction vs transport)
- PID feedback control with anti-windup
- Cascade control structure (inner/outer loops)
- Feedforward+feedback for disturbance rejection
- Ratio control for stoichiometric blending
- Gain scheduling for nonlinear processes
- State estimation via observer
- Kalman filtering for noisy measurements
- Safety integrity levels (SIL per IEC 61511)
- Layer of Protection Analysis (LOPA)

## L3: Mathematical Structures (Complete)
- Coupled nonlinear ODE systems for reactor dynamics
- Arrhenius equation (exponential T-dependence)
- Residence time distribution (RTD) theory
- CSTR design equation (algebraic)
- PFR design equation (differential)
- Axial dispersion model for PFR
- Matrix operations (mul, transpose, LU, Cholesky, QR, SVD)
- Eigenvalue decomposition (2x2 closed form, 3x3 cubic)
- Matrix exponential via Pade approximation
- System discretization (ZOH)
- Lyapunov equation solvers (continuous + discrete)
- Algebraic Riccati equation solver

## L4: Fundamental Laws (Complete)
- Semenov thermal explosion theory (1928)
- Frank-Kamenetskii critical parameter
- Van Heerden CSTR stability criterion (1953)
- Arrhenius law (1889)
- Conservation of mass (stoichiometric balances)
- Conservation of energy (First Law for reactors)
- Newton's law of cooling (heat transfer)
- Damkohler similarity theory (1936)
- Thiele modulus and effectiveness factor (1939)
- Weisz-Prater criterion for diffusion limitation
- Critical Semenov number by geometry

## L5: Computational Methods (Complete)
- Forward Euler integration
- Runge-Kutta 4th order (RK4)
- Dormand-Prince RK45 (adaptive)
- Backward Euler (implicit, stiff)
- Rosenbrock W-method (semi-implicit)
- CSTR steady-state finding (Newton iteration)
- Bifurcation curve computation (hysteresis)
- Numerical linearization (central differences)
- Transfer function identification (FOPDT)
- PID tuning: Ziegler-Nichols (open/closed loop)
- PID tuning: Cohen-Coon, IMC/Lambda, AMIGO
- Golden section search optimization
- Newton-Raphson root finding
- Multivariate Newton's method
- Nelder-Mead simplex optimization
- Quadratic programming (box constrained + active set)
- Cubic spline interpolation
- Butterworth lowpass filtering
- EMA/SMA filters, deadband, rate limiter

## L6: Canonical Systems (Complete)
- Standard exothermic CSTR (A->B)
- Van de Vusse reaction scheme (non-minimum phase benchmark)
- pH neutralization reactor (Wiener nonlinearity)
- Free-radical polymerization CSTR
- Industrial ethylene cracking furnace (PFR)
- Cascade temperature control of CSTR
- Batch reactor with temperature programming

## L7: Applications (Complete)
- Refinery process control: ethylene cracker
- Pharmaceutical batch reactor optimization
- Polymerization reactor control (polyethylene)
- Petrochemical CSTR control (Saudi Aramco, ExxonMobil, BASF)
- Wastewater pH neutralization (FDA PAT initiative)
- Reactor safety analysis (IEC 61511 compliance)
- Relief valve sizing per API 520
- Dow Fire & Explosion Index
- HAZOP deviation analysis
- Emergency depressurization modeling

## L8: Advanced Topics (Complete)
- Smith predictor for dead-time compensation
- Model Reference Adaptive Control (MRAC)
- Fuzzy logic control for CSTR temperature
- Self-Tuning Regulator (RLS estimation + pole placement)
- Catalyst deactivation modeling
- Effectiveness factor for porous catalysts
- Extended Kalman Filter for concentration estimation
- Unscented Kalman Filter (UKF)
- Moving Horizon Estimation (MHE)
- MPC with constraints (box-constrained QP)
- Multi-input linearization (T_j + F as MVs)
- Bifurcation analysis (S-curve hysteresis)

## L9: Research Frontiers (Partial - documented)
- Digital twin for reactor monitoring
- AI/ML-enhanced process control
- Autonomous operation (ISA-106 continuous manufacturing)
- Real-time optimization (RTO) integration
- Cyber-physical security for process control systems
