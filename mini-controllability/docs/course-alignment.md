# Course Alignment - mini-controllability

## Nine-School Curriculum Mapping

### MIT - 6.241 Dynamic Systems & Control
| Topic | This Module |
|-------|-------------|
| State-space representation | `ctrl_system_t` |
| Controllability matrix and rank condition | `ctrl_matrix_build()`, `ctrl_rank_test()` |
| PBH tests | `ctrl_pbh_rank_test()`, `ctrl_pbh_eigenvector_test()` |
| Gramians | `ctrl_gramian_compute()`, `ctrl_gramian_test()` |
| Kalman decomposition | `ctrl_kalman_decomposition()` |
| Minimum energy control | `ctrl_minimum_energy()` |

### Stanford - ENGR207B Linear Control Systems
| Topic | This Module |
|-------|-------------|
| Controllability and reachability | Full L1-L2 coverage |
| Canonical forms | `ctrl_controller_canonical_form()`, `ctrl_staircase_form()` |
| Multi-input controllability indices | `ctrl_controllability_indices()` |
| Quadrotor application (L7) | `ctrl_quadrotor_hover_check()` |

### Berkeley - ME232 Advanced Control
| Topic | This Module |
|-------|-------------|
| DC motor dynamics (L6) | `ctrl_dc_motor_check()` |
| Lyapunov equation & Gramians | `ctrl_lyapunov_solve()`, `ctrl_gramian_compute()` |
| Output controllability | `ctrl_output_controllability()` |

### Caltech - CDS 212 Robust Control
| Topic | This Module |
|-------|-------------|
| Double integrator (Brunovsky form) | `ctrl_double_integrator_check()` |
| PBH tests for robust analysis | `ctrl_pbh_rank_test()` |
| Structured uncertainties & structural ctrl | `ctrl_structural_controllability()` |

### ETH Zurich - 151-0555 Linear System Theory
| Topic | This Module |
|-------|-------------|
| Kalman decomposition | `ctrl_kalman_decomposition()` |
| Controllability indices | `ctrl_controllability_indices()` |
| Wonham theorem | `ctrl_wonham_pole_placement_feasible()` |

### Cambridge - 3F2 Systems & Control
| Topic | This Module |
|-------|-------------|
| Controllability definition and tests | L1, L4 coverage |
| Inverted pendulum (L6) | `ctrl_inverted_pendulum_check()` |
| Two-tank process (L7) | `ctrl_two_tank_check()` |

### Georgia Tech - ECE 6550 Nonlinear Systems
| Topic | This Module |
|-------|-------------|
| Satellite attitude (L7) | `ctrl_satellite_attitude_check()` |
| Time-varying systems (L8) | `ctrl_gramian_time_varying()` |

### Purdue - ME 675 Multivariable Control
| Topic | This Module |
|-------|-------------|
| MIMO controllability analysis | `ctrl_staircase_form()`, indices |
| Structural controllability | `ctrl_structural_controllability()` |

### Tsinghua - 现代控制理论 (Modern Control Theory)
| Topic | This Module |
|-------|-------------|
| Controllability rank condition (能控性秩判据) | `ctrl_rank_test()` |
| PBH rank test (PBH秩判据) | `ctrl_pbh_rank_test()` |
| PBH eigenvector test (PBH特征向量判据) | `ctrl_pbh_eigenvector_test()` |
| Kalman decomposition (卡尔曼分解) | `ctrl_kalman_decomposition()` |
| Controller canonical form (能控标准型) | `ctrl_controller_canonical_form()` |
