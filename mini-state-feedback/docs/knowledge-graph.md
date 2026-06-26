# Knowledge Graph — mini-state-feedback

## L1: Definitions (Complete ✅)

| Entry | Implementation | Location |
|-------|---------------|----------|
| State feedback gain K | `state_feedback_gain_t` | `include/state_feedback.h:46` |
| LTI system (A,B,C,D) | `lti_system_t` | `include/state_feedback.h:30` |
| Closed-loop dynamics A-BK | `closed_loop_system_t` | `include/state_feedback.h:56` |
| LQR cost function J | `lqr_cost_t` | `include/state_feedback.h:74` |
| Desired pole specification | `desired_poles_t` | `include/pole_placement.h:36` |
| Augmented system (integral) | `augmented_system_t` | `include/integral_action.h:38` |
| Integral gain [K Ki] | `integral_gain_t` | `include/integral_action.h:54` |
| Gain schedule design point | `gs_design_point_t` | `include/gain_scheduling.h:30` |
| Deadbeat result | `deadbeat_result_t` | `include/deadbeat.h:35` |
| LQR result (P, K, residuals) | `lqr_result_t` | `include/lqr.h:39` |

## L2: Core Concepts (Complete ✅)

| Concept | Implementation | Location |
|---------|---------------|----------|
| Feedback modifies dynamics | `cl_system_form()` | `src/state_feedback.c` |
| Pole placement: eigenvalue assignment | `ackermann_siso()`, `bass_gura_siso()` | `src/pole_placement.c` |
| Optimal control: LQR | `lqr_solve_kleinman()` | `src/lqr.c` |
| Augmented controllability | `augmented_controllability_check()` | `src/integral_action.c` |
| Gain scheduling principle | `gs_interpolate()` | `src/gain_scheduling.c` |
| Deadbeat: finite-time settling | `deadbeat_siso()` | `src/deadbeat.c` |
| Lyapunov stability of feedback | `lyapunov_solve()` | `src/lqr.c` |

## L3: Mathematical Structures (Complete ✅)

| Structure | Implementation | Location |
|-----------|---------------|----------|
| Matrix multiplication | `mat_mul()` | `src/state_feedback.c` |
| Gaussian elimination | `mat_solve_gauss()` | `src/state_feedback.c` |
| QR decomposition (Householder) | inline in multiple functions | `src/state_feedback.c` |
| Hessenberg reduction | `hessenberg_reduce()` | `src/state_feedback.c` |
| QR eigenvalue algorithm | `compute_eigenvalues()` | `src/state_feedback.c` |
| Controllability matrix | `build_controllability_matrix()` | `src/state_feedback.c` |
| Controllability Gramian | `controllability_gramian()` | `src/state_feedback.c` |
| Characteristic polynomial | `build_char_poly_from_poles()` | `src/pole_placement.c` |
| Matrix polynomial evaluation | `mat_poly_eval()` | `src/pole_placement.c` |
| Hankel/Toeplitz structure | In `bass_gura_siso()` | `src/pole_placement.c` |
| Hamiltonian matrix (CARE) | In `lqr_solve_schur()` | `src/lqr.c` |
| Tridiagonal system (spline) | In `gs_interpolate_spline()` | `src/gain_scheduling.c` |

## L4: Fundamental Laws (Complete ✅)

| Theorem/Law | Verification | Location |
|-------------|-------------|----------|
| Kalman controllability (rank=n) | `is_controllable()` | `src/state_feedback.c` |
| Ackermann's formula (1972) | `ackermann_siso()` | `src/pole_placement.c` |
| Wonham pole placement theorem | Implied by controllability check | Header docs |
| Riccati equation → optimal control | `lqr_solve_kleinman()` | `src/lqr.c` |
| Kalman frequency-domain equality | `lqr_kalman_equality()` | `src/lqr.c` |
| Internal Model Principle | `augmented_controllability_check()` | `src/integral_action.c` |
| Deadbeat nilpotency: (A-BK)^n=0 | `deadbeat_verify()` | `src/deadbeat.c` |

## L5: Computational Methods (Complete ✅)

| Method | Implementation | Complexity |
|--------|---------------|------------|
| Ackermann pole placement (SISO) | `ackermann_siso()` | O(n³) |
| Bass-Gura pole placement (SISO) | `bass_gura_siso()` | O(n³) |
| MIMO pole placement (Sylvester) | `mimo_pole_placement()` | O(n⁶) |
| CARE via Kleinman iteration | `lqr_solve_kleinman()` | O(n³) per iter |
| CARE via Schur method | `lqr_solve_schur()` | O(8n³) |
| CARE via matrix sign | `lqr_solve_sign()` | O(n³ log κ) |
| DARE solver | `dlqr_solve()` | O(n³) per iter |
| Lyapunov (Bartels-Stewart) | `lyapunov_solve()` | O(n³) |
| Discrete Lyapunov (Smith) | `dlyapunov_solve()` | O(n³ log₂(1/ε)) |
| Deadbeat SISO design | `deadbeat_siso()` | O(n³) |
| Deadbeat MIMO design | `deadbeat_mimo()` | O(n³) |
| Cubic spline interpolation | `gs_interpolate_spline()` | O(N) |
| Integral pole placement | `integral_pole_placement()` | O(n³) |
| Integral LQR design | `integral_lqr()` | O(n³) |
| Anti-windup (conditional int.) | `integral_anti_windup()` | O(n·m) |

## L6: Canonical Systems (Complete ✅)

| System | Example/Demo | Location |
|--------|-------------|----------|
| Inverted pendulum stabilization | `examples/pole_placement_demo.c` | Pole placement |
| Satellite attitude control | `examples/lqr_design_demo.c` | LQR design |
| DC motor position control | `examples/integral_control_demo.c` | Integral action |
| Digital positioning system | `examples/deadbeat_demo.c` | Deadbeat control |

## L7: Applications (Partial+ ✅)

| Application | Feature | Location |
|-------------|---------|----------|
| Aerospace GNC | LQR with output weighting | `lqr_output_weighted()` in `src/lqr.c` |
| Aircraft flight control (F-16) | Gain scheduling | `src/gain_scheduling.c` |
| Process control (DC motor) | Integral + anti-windup | `src/integral_action.c` |

## L8: Advanced Topics (Partial ✅)

| Topic | Implementation | Location |
|-------|---------------|----------|
| Robust pole placement | `robust_pole_placement()` | `src/pole_placement.c` |
| LQR robustness (return diff.) | `lqr_return_difference()` | `src/lqr.c` |
| LPV bounded-rate stability | `gs_bounded_rate_stability()` | `src/gain_scheduling.c` |
| Constrained deadbeat | `deadbeat_constrained()` | `src/deadbeat.c` |

## L9: Research Frontiers (Partial)

- Learning-based LQR (documented, not implemented)
- Distributed LQR for multi-agent systems (documented)
- Safe RL with LQR baseline (reference only)
