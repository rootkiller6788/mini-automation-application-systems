# Course Alignment: mini-process-control-reactor

## MIT
| Course | Topic | Implementation |
|--------|-------|---------------|
| 10.450 Process Dynamics | CSTR modeling, stability analysis | `reactor_model.c`: cstr_steady_state, semenov, bifurcation |
| 6.302 Feedback Systems | PID, cascade, feedforward design | `reactor_control.c`: pid_init, cascade_update, feedforward_update |
| 6.241 Dynamic Systems | Lyapunov stability, linearization | `reactor_model.c`: cstr_linearize, van_heerden_stability |
| 2.152 Nonlinear Control | Van de Vusse, gain scheduling | `reactor_model.c`: cstr_init_van_de_vusse |

## Stanford
| Course | Topic | Implementation |
|--------|-------|---------------|
| ENGR105 Feedback Control | PID tuning methods | `reactor_control.c`: pid_ziegler_nichols, pid_imc_tuning |
| ENGR207B Linear Systems | Observability, Kalman filter | `reactor_observer.c`: kalman_bucy_update, check_observability |
| ENGR209A Nonlinear | EKF, UKF for reactors | `reactor_observer.c`: ekf_step, ukf_step |
| CME 354 Transport | PFR dispersion model | `reactor_model.c`: pfr_dispersion_rtd |

## Berkeley
| Course | Topic | Implementation |
|--------|-------|---------------|
| ME132 Dynamic Systems | ODE integration methods | `process_utils.c`: ode_rk4_step, ode_rk45_step, ode_rosenbrock_step |
| CBE 162 Process Control | Cascade, ratio, split-range | `reactor_control.c`: cascade_update, ratio_update, split_range_update |
| ME234 Nonlinear Control | Fuzzy, adaptive control | `reactor_control.c`: fuzzy_controller_update, mrac_update |

## Purdue
| Course | Topic | Implementation |
|--------|-------|---------------|
| CHE 575 Industrial Control | FOPDT model, PID tuning | `reactor_model.c`: cstr_transfer_function |
| ME 675 Multivariable | MPC with constraints | `reactor_control.c`: mpc_compute, qp_box_constrained |

## Cambridge
| Course | Topic | Implementation |
|--------|-------|---------------|
| 3F2 Systems & Control | Smith predictor | `reactor_control.c`: smith_predictor_update |
| 4F3 Nonlinear Control | STR, adaptive control | `reactor_control.c`: str_estimate, str_control |

## ETH
| Course | Topic | Implementation |
|--------|-------|---------------|
| 151-0591 Control I | Feedback fundamentals | `reactor_control.c`: pid_update, pid_update_2dof |
| 151-0555 Linear Systems | Observer design | `reactor_observer.c`: luenberger_pole_placement |
| 151-0567 MPC | Model predictive control | `reactor_control.c`: mpc_config_init, mpc_compute |

## Georgia Tech
| Course | Topic | Implementation |
|--------|-------|---------------|
| ECE 6550 Nonlinear | Bifurcation theory | `reactor_model.c`: cstr_bifurcation_curve |
| AE 6530 Optimal Control | LQR, Riccati | `process_utils.c`: solve_are, lqr_gain |

## Tsinghua
| Course | Topic | Implementation |
|--------|-------|---------------|
| 自动控制原理 | PID design, root locus | `reactor_control.c`: pid_amigo_tuning, pid_cohen_coon |
| 现代控制理论 | State estimation | `reactor_observer.c`: luenberger_update, ekf_predict |
| 过程控制 | CSTR control | `reactor_control.c`: cstr_temp_control, cstr_cascade_update |
