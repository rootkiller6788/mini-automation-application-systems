# Course Tree ? mini-automotive-control

## Prerequisites
```
mini-control-mathematics (complex analysis, Laplace)
  ?? mini-system-modeling (block diagrams, transfer functions)
      ?? mini-time-domain-analysis (step response, stability)
          ?? mini-root-locus-method (gain tuning)
              ?? mini-frequency-domain (Bode, Nyquist)
                  ?? mini-classical-compensator (PID, lead/lag)
                      ?? mini-state-space-theory (controllability, observability)
                          ?? mini-pole-placement-observer (Luenberger observer)
                              ?? mini-kalman-estimation (Kalman filter)
                                  ?? mini-stochastic-control (LQG)
                                      ?? ? mini-automotive-control ?
```

## Internal Dependency Tree
```
VehicleParams, PIDGains (automotive_control.h)
??? Vehicle Dynamics (vehicle_dynamics.h/c)
?   ??? BicycleModel (linear lateral)
?   ??? FourWheelModel (nonlinear 6-DOF)
?   ??? TireContact + Pacejka (force generation)
?   ??? Coordinate transforms
??? Powertrain (powertrain_control.h/c)
?   ??? EngineModel + EngineMap (torque production)
?   ??? IdleSpeedController (PID-based)
?   ??? TransmissionModel (gear shift)
?   ??? TorqueConverter
??? Brake/Steer (brake_steer_control.h/c)
?   ??? ABSController (state machine)
?   ??? ESCController (yaw moment)
?   ??? SteeringModel (EPS + AFS)
?   ??? BrakeDistribution (ECE R13)
??? Suspension (suspension_control.h/c)
?   ??? QuarterCarModel (2-DOF vertical)
?   ??? SkyhookController (semi-active)
?   ??? GroundhookController + Hybrid
?   ??? ActiveSuspensionLQR (optimal)
??? Cruise/ACC (cruise_control.h/c)
    ??? CruiseController (PID speed)
    ??? ACCController (mode-switching)
    ??? StopAndGo (traffic jam)
    ??? LongDynamics (simplified longitudinal)
```

## Knowledge Dependencies
| This Module Requires | From | Usage |
|---------------------|------|-------|
| Complex numbers / Laplace | mini-complex-analysis | Transfer function analysis of suspension |
| Block diagram reduction | mini-system-modeling | Control architecture design |
| Time-domain analysis | mini-time-domain-analysis | Step response, rise time |
| Root locus | mini-root-locus-method | Controller gain selection |
| Frequency domain | mini-frequency-domain | Bode-based stability margins |
| PID / compensators | mini-classical-compensator | All PID controllers |
| State-space | mini-state-space-theory | Bicycle model, suspension SS |
| Observer design | mini-pole-placement-observer | Vehicle state estimation |
| Kalman filter | mini-kalman-estimation | GPS/IMU sensor fusion |
| Stochastic control | mini-stochastic-control | Robustness to road disturbances |
