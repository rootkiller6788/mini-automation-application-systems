# Knowledge Graph -- mini-aerospace-gnc

## L1: Definitions (Complete)
26 struct/enum/typedef definitions: vec3_t, quaternion_t, dcm_t, euler_angles_t,
orbital_state_cart_t, orbital_state_keplerian_t, rigid_body_state_t,
inertia_tensor_t, aero_data_t, propulsion_data_t, gps_time_t, eop_data_t,
sensor_measurement_t, actuator_spec_t, geodetic_coord_t, ground_station_view_t,
rodrigues_t, mrp_t, attitude_error_t, sc_geometry_t, guidance_law_t,
engagement_state_t, pn_params_t, entry_state_t, nav_state_t, ekf_params_t,
control_cmd_t, allocation_result_t, rw_state_t

## L2: Core Concepts (Complete)
- Attitude as SO(3) element with charts (quaternion, DCM, MRP, Euler)
- Reference frame transformation chains (ECI-ECEF-NED-LVLH-Body)
- Two-body orbital dynamics (energy, angular momentum conservation)
- Guidance as two-point boundary value problem
- Navigation as Bayesian state estimation with sensor fusion
- Feedback control with control allocation
- Separation principle (estimation + control = GNC)

## L3: Mathematical Structures (Complete)
- SO(3) Lie group: so(3) algebra, exponential (Rodrigues), logarithm maps
- SU(2) double cover: quaternion algebra on S^3, SLERP interpolation
- Conic sections: elliptic, parabolic, hyperbolic orbits
- Kepler's transcendental equation: M = E - e sin(E)
- Stumpff functions c0,c1,c2,c3 for universal formulation
- Gaussian probability theory: covariance propagation, Kalman gain
- Lyapunov stability theory: V > 0, dV/dt <= 0

## L4: Fundamental Laws (Complete)
1. Euler rotation theorem (1775): Any rotation = single axis + angle
2. Euler rigid-body equations (1758): I*dw/dt + w x Iw = tau
3. Kepler's three laws (1609-1619): elliptical orbits, equal areas, T^2 ~ a^3
4. Newton's law of gravitation: F = -GMm/r^2 * r_hat
5. Vis-viva equation: v^2 = mu*(2/r - 1/a)
6. Kalman filter optimality (1960): Minimum variance unbiased for linear Gaussian
7. Lyapunov's direct method (1892): dV/dt <= 0 => asymptotic stability
8. Gauss variational equations (1809): Perturbation effect on orbital elements
9. Clohessy-Wiltshire (1960): Linearized relative motion for circular orbits

## L5: Computational Methods (Complete)
- Quaternion/DCM/MRP/Euler kinematics integration
- so(3) exponential/logarithm maps
- Kepler solvers (Newton-Raphson elliptic/hyperbolic)
- Universal Kepler propagation (Stumpff + Newton on chi)
- Keplerian<->Cartesian conversion (Vallado Alg 9-10)
- Frame transforms: ECI-ECEF (GMST), ECEF-Geodetic (Bowring 1976)
- LVLH/VNC/Perifocal DCM construction
- J2 perturbation acceleration and secular rate computation
- Gauss variational equations evaluation
- Hohmann/bi-elliptic/plane-change maneuver dV and TOF
- Lambert solver (Battin unified method)
- HCW closed-form relative motion propagation
- TRIAD attitude determination (Black 1964)
- QUEST optimal attitude (Shuster & Oh 1981) via Davenport K-matrix
- INS strapdown mechanization (quaternion + sculling)
- EKF predict/update with Joseph-form covariance
- GPS pseudorange measurement model
- PD + quaternion feedback + sliding mode attitude control
- Reaction wheel / thruster / magnetic torque allocation
- TVC gimbal angle computation
- B-dot detumbling law
- PN/APN/TPN proportional navigation
- Lambert guidance (velocity-to-be-gained steering)
- Apollo entry guidance (drag reference + bank modulation)

## L6: Canonical Systems (Complete)
1. Launch vehicle ascent: gravity turn, IIP, Hohmann, TVC control
2. Satellite attitude: detumble, sun-acquisition, Earth-pointing, RW
3. Orbital rendezvous: LVLH relative motion, HCW propagation, glideslope
4. Atmospheric reentry: Apollo entry guidance, bank reversal logic

## L7: Applications (Complete — 6)
- Launch vehicle range safety (IIP computation)
- GPS navigation (satellite visibility, GDOP)
- Satellite detumbling and acquisition (B-dot law)
- Earth-observation pointing (nadir alignment)
- Orbital rendezvous and docking (Lambert + glideslope)
- Atmospheric entry guidance (Apollo heritage)

## L8: Advanced Topics (Partial — 2/5)
Implemented: MRP shadow switching for global attitude, sliding mode control
Deferred: H-infinity robust control, MPC, adaptive control

## L9: Research Frontiers (Partial)
Documented with partial implementation: Autonomous rendezvous L4,
hypersonic entry guidance, CPS security for spacecraft autonomy
