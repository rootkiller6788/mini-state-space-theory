# Course Alignment: mini-state-space-models

## MIT — 6.241 Dynamic Systems & Control + 6.302 Feedback Systems

| Topic | This Module | 6.241/6.302 Section |
|-------|-------------|---------------------|
| State-space representation | `StateSpace` type | 6.241 Ch.1-2 |
| Matrix exponential | `matrix_exp` (Pade scaling/squaring) | 6.241 Ch.3 |
| State transition matrix | `ss_transition_matrix` | 6.241 Ch.3 |
| Controllability/Observability | `ss_controllability_matrix`, `ss_is_controllable` | 6.241 Ch.4-5 |
| Lyapunov stability | `ss_is_stable_ct`, `ss_lyapunov_ct` | 6.241 Ch.7 |
| Canonical realizations | `ss_controllable_canonical`, etc. | 6.241 Ch.4 |
| State feedback design | (in mini-state-feedback) | 6.302 Ch.7-8 |

## Stanford — ENGR 207B Linear Control Systems

| Topic | Implementation |
|-------|----------------|
| Linear algebra review | `matrix_*` operations, LU, QR, eigenvalues |
| State-space models | `ss_alloc`, `ss_simulate_rk4` |
| Controllability Gramian | `gram_controllability_ct` |
| Observability Gramian | `gram_observability_ct` |
| Balanced realization | `ss_balanced_truncation` |
| LQR design | (in downstream module) |

## Berkeley — ME 232 Advanced Control + EE 221A Linear Systems

| Topic | Implementation |
|-------|----------------|
| Canonical forms | Controllable, observable, modal, Jordan |
| Minimal realization | `ss_minimal_realization` (stub) |
| Kalman decomposition | Controllability/observability staircase forms |
| Transfer function matrices | `ss_to_tf_mimo` (stub) |
| Pole/zero analysis | `ss_poles`, `ss_transmission_zeros` |

## Caltech — CDS 110/210 Introduction to Control

| Topic | Implementation |
|-------|----------------|
| DC motor modeling | `ex_dc_motor.c` |
| Inverted pendulum | `ex_inverted_pendulum.c` |
| State feedback | (in mini-state-feedback) |
| Observer design | (in mini-pole-placement-observer) |

## ETH — 151-0555 Linear System Theory

| Topic | Implementation |
|-------|----------------|
| Numerical matrix exponential | `matrix_exp` (Higham 2005) |
| Matrix logarithm | `matrix_log` |
| Lyapunov equation solvers | `ss_lyapunov_ct`, `ss_lyapunov_dt` |
| Balanced truncation | `ss_balanced_truncation` |
| Hankel singular values | `ss_hankel_singular_values` |

## Cambridge — 3F2 Systems & Control + 4F2 Robust

| Topic | Implementation |
|-------|----------------|
| State-space fundamentals | Complete L1-L2 coverage |
| Controllability/Observability | Kalman rank + PBH tests |
| Pole placement | (in mini-pole-placement-observer) |
| H-infinity norm | `ss_hinf_norm` (basic) |

## Georgia Tech — ECE 6550 Nonlinear + AE 6530 Optimal

| Topic | Implementation |
|-------|----------------|
| Discretization methods | ZOH, Tustin, Forward/Backward Euler |
| System interconnections | Series, parallel, feedback |
| Simulation methods | RK4, Euler, discrete-time |

## Purdue — ECE 602 Lumped Systems + ME 675 Multivariable

| Topic | Implementation |
|-------|----------------|
| Transfer function from SS | `ss_to_tf` (Faddeev-Leverrier) |
| Frequency response | `ss_freq_response`, Bode |
| Gramians | `gram_controllability_ct`, `gram_observability_ct` |
| Model reduction | `ss_balanced_truncation` |

## Tsinghua — Modern Control Theory (现代控制理论)

| Topic | Implementation |
|-------|----------------|
| State-space fundamentals | Complete coverage |
| Controllability/Observability | Kalman rank condition |
| Lyapunov stability | Direct and indirect methods |
| Canonical forms | All four standard forms |
| State feedback/observer | (in downstream modules) |
