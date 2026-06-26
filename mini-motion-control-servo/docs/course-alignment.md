# Course Alignment — mini-motion-control-servo

## Nine-School Curriculum Mapping

### MIT — 6.302 Feedback Systems
| Topic | Our Coverage |
|-------|-------------|
| DC motor modeling | `servo_model.c` — state-space + TF |
| PID control | `servo_control.c` — 3 PID forms |
| Loop shaping | `compute_margins()`, notch filter |
| Inverted pendulum | `servo_advanced.c` — swing-up + LQR |

### Stanford — ENGR207B Linear Control Systems
| Topic | Our Coverage |
|-------|-------------|
| State-space design | LQR/LQI in `servo_control.c` |
| Observer design | Luenberger, Kalman in `servo_observer.c` |
| Separation principle | `verify_separation_principle()` |

### Berkeley — ME232 Advanced Control
| Topic | Our Coverage |
|-------|-------------|
| PMSM d-q model | `servo_model.c` — Park/Clarke transforms |
| Friction modeling | Stribeck, Karnopp models |
| Trajectory generation | 5 planning methods in `servo_trajectory.c` |

### Caltech — CDS 212 Robust Control
| Topic | Our Coverage |
|-------|-------------|
| Stability margins | `compute_margins()` |
| Sensitivity integral | `bode_sensitivity_integral()` |
| Notch filtering | Bi-quad design in `servo_control.c` |

### ETH — 151-0555 Linear Systems
| Topic | Our Coverage |
|-------|-------------|
| State-space analysis | DC motor SS, PMSM SS |
| Pole placement | Observer pole placement |
| Optimal control | LQR with ARE |

### Cambridge — 3F2 Systems & Control
| Topic | Our Coverage |
|-------|-------------|
| Frequency response | TF evaluation, Bode analysis |
| PID tuning | ZN, Cohen-Coon, IMC methods |
| Cascade control | Three-loop structure |

### Georgia Tech — ECE 6550 Nonlinear Control
| Topic | Our Coverage |
|-------|-------------|
| Sliding mode control | `smc_compute()` |
| Energy-based control | Pendulum swing-up |
| Computed torque | Robot joint control |

### Purdue — ME 575 Industrial Control
| Topic | Our Coverage |
|-------|-------------|
| Servo drive architecture | `cascade_controller_t` |
| Auto-tuning | `servo_autotune()` |
| Friction compensation | `friction_compensate()`, adaptive |

### Tsinghua — 自动控制原理
| Topic | Our Coverage |
|-------|-------------|
| 根轨迹法 (Root Locus) | (covered in parent module) |
| 频域法 (Frequency Domain) | TF evaluation + margins |
| 校正器设计 (Compensator) | PID + notch + FF |
| 现代控制 (Modern Control) | LQR + observer + Kalman |
