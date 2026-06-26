# Knowledge Graph --- mini-building-energy-control

## L1: Definitions
- BuildingZone, WallAssembly, WindowElement, WeatherData, OccupancySchedule
- InternalGain, BuildingEnvelope, BuildingState
- PIDController, CascadeController, VAVBox, AHUSystem, ChillerPlant
- CoolingTower, SetpointSchedule, DeadbandController
- TariffStructure, DemandResponseEvent, BatteryStorage, ThermalStorage
- LoadProfile, BuildingEnergyProfile, EnergyCostResult
- MPCConfig, MPCState, DisturbanceModel, BuildingMPC
- PriceSignal, DemandResponseProgram, TransactiveNode
- VirtualPowerPlant, RegulationSignal, BuildingFlexibility
- PVArray, WindTurbine, GroundSourceHP, SolarThermalCollector

## L2: Core Concepts
- Thermal capacitance and resistance in buildings
- Heat balance: conduction, convection, radiation, infiltration
- Feedback control: PID, cascade, feedforward, anti-windup
- Demand response: load shedding, shifting, peak shaving
- Energy arbitrage: TOU optimization, battery/TES dispatch
- Model predictive control: receding horizon, constraints
- Solar geometry: declination, hour angle, sun position
- PV cell physics: single-diode model, temperature effects
- Grid-interactive efficient buildings (GEB)

## L3: Math Structures
- RC thermal network models (ODE systems)
- State-space building thermal dynamics
- Linear Programming (energy dispatch simplex)
- Quadratic Programming (MPC cost function)
- Dynamic Programming (Bellman optimality)
- Toeplitz prediction matrices (MPC)
- Solar radiation: HDKR, isotropic sky models
- Weibull wind speed distribution

## L4: Fundamental Theorems
- Fourier heat conduction law
- Newton cooling law
- Stefan-Boltzmann radiation
- Conservation of energy (building heat balance)
- Ziegler-Nichols tuning rules
- Cohen-Coon tuning rules
- Fanger PMV/PPD comfort model (ISO 7730)
- KKT optimality conditions
- Bellman optimality principle
- Lyapunov stability for constrained MPC

## L5: Computational Methods
- PID control with anti-windup
- Relay feedback auto-tuning
- Simplex method for LP
- Projected gradient descent for QP
- Dynamic programming for battery scheduling
- Greedy peak shaving
- Economizer control logic
- Chiller staging / SAT-SP reset
- MPC QP solver with iterative DARE

## L6: Canonical Systems
- Single-zone building (ASHRAE 140 Case 600)
- Multi-zone small office (DOE reference)
- VAV AHU system, chiller plant, cooling tower
- Battery energy storage system
- Thermal energy storage
- Solar PV array

## L7: Applications
- Demand Response: CAISO PDR, PJM EDR
- FERC Order 2222 DER aggregation
- California Title 24 / Rule 24
- Net-Zero Energy Buildings (NZEB)
- LEED energy optimization
- Smart grid: TOU tariff optimization
- Carbon-aware building control
- PV LCOE calculation

## L8: Advanced Topics
- Stochastic MPC with weather scenario tree
- Economic MPC (direct cost minimization)
- Adaptive MPC (online RLS parameter estimation)
- Transactive energy double auction clearing
- Distributed building optimization (ADMM)

## L9: Research Frontiers
- Grid-interactive Efficient Buildings (GEB) - DOE/BTO
- Digital twin for building operations
- Autonomous building operation (L4 autonomy)
- Quantum optimization for energy dispatch (documented)
- Federated learning for multi-building coordination (documented)
