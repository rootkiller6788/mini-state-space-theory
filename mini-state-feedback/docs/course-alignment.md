# Course Alignment — mini-state-feedback

## MIT 6.241 — Dynamic Systems & Control

| Chapter | Topic | Our Implementation |
|---------|-------|-------------------|
| Ch. 16 | State feedback & pole placement | `ackermann_siso()`, `bass_gura_siso()` |
| Ch. 17 | Controllability | `is_controllable()`, `build_controllability_matrix()` |
| Ch. 18 | LQR & Riccati equation | `lqr_solve_kleinman()`, `lyapunov_solve()` |
| Ch. 19 | Observer-based control | (See mini-pole-placement-observer) |

## Stanford ENGR 207B — Linear Control Systems

| Topic | Implementation |
|-------|---------------|
| Eigenvalue assignment | `ackermann_siso()`, `mimo_pole_placement()` |
| LQR design | `lqr_solve_kleinman()`, `dlqr_solve()` |
| Integral control | `integral_pole_placement()`, `integral_lqr()` |
| Robustness analysis | `lqr_verify_margins()`, `lqr_return_difference()` |

## Berkeley ME 232 — Advanced Control

| Topic | Implementation |
|-------|---------------|
| MIMO pole placement | `mimo_pole_placement()` |
| Deadbeat control | `deadbeat_siso()`, `deadbeat_mimo()` |
| Gain scheduling | `gs_interpolate()`, `gs_from_lqr_grid()` |

## Caltech CDS 240 — Optimal Control

| Topic | Implementation |
|-------|---------------|
| CARE solution methods | `lqr_solve_schur()`, `lqr_solve_kleinman()`, `lqr_solve_sign()` |
| DARE solution | `dlqr_solve()` |
| Optimal cost | `lqr_optimal_cost()` |

## ETH 151-0555 — Linear System Theory

| Topic | Implementation |
|-------|---------------|
| Controllability Gramian | `controllability_gramian()` |
| Canonical forms | Through `bass_gura_siso()` transformation |
| Lyapunov equation | `lyapunov_solve()`, `dlyapunov_solve()` |

## Cambridge 3F2 — Systems & Control

| Topic | Implementation |
|-------|---------------|
| Pole placement design | `desired_poles_from_second_order()`, `desired_poles_from_time_specs()` |
| Integral action | `integral_pole_placement()`, `integral_anti_windup()` |
| State feedback structures | `cl_system_form()`, `sf_feedforward_gain()` |

## Georgia Tech ECE 6550 / Purdue ECE 602

| Topic | Implementation |
|-------|---------------|
| LQR robustness (Kalman equality) | `lqr_kalman_equality()` |
| Robust pole placement | `robust_pole_placement()` |
| LPV stability | `gs_frozen_stability()`, `gs_common_lyapunov()` |

## 清华 — 现代控制理论

| Topic | Implementation |
|-------|---------------|
| 状态反馈极点配置 | `ackermann_siso()`, `bass_gura_siso()` |
| 线性二次型最优控制 | `lqr_solve_kleinman()`, `dlqr_solve()` |
| 积分型状态反馈 | `integral_lqr()`, `integral_pole_placement()` |
