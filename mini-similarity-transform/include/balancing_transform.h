/**
 * @file balancing_transform.h
 * @brief Balanced Realization via Similarity Transformation
 *
 * L1 — Definitions: Controllability Gramian W_c, Observability Gramian W_o,
 *      Hankel singular values (HSVs), balanced realization
 * L2 — Core Concepts: Balanced coordinates where controllability and
 *      observability ellipsoids are aligned and equal (W_c = W_o = Σ)
 * L3 — Mathematical Structures: Lyapunov equations, Cholesky factorization,
 *      singular value decomposition (SVD)
 * L4 — Fundamental Laws: Moore's balancing theorem, balanced truncation
 *      preserves stability and provides H∞ error bound
 * L5 — Computational Methods: Lyapunov equation solvers, balancing
 *      transformation computation, model reduction via truncation
 * L6 — Canonical Systems: DC motor, flexible structure, heat equation
 *      balanced reduction
 * L7 — Applications: Model order reduction for large-scale systems,
 *      controller reduction
 *
 * Course alignment:
 *   MIT 6.245 — Multivariable Control (balanced truncation, model reduction)
 *   Stanford ENGR207B — Linear Dynamical Systems (Gramians, balanced realizations)
 *   ETH 151-0563 — Robust Control (Hankel norm, balanced reduction)
 *   Berkeley ME232 — Advanced Control (model reduction)
 *   Tsinghua — 鲁棒控制 (平衡截断)
 *
 * Text: Zhou, Doyle, Glover "Robust and Optimal Control" (1996) §7
 *       Antoulas "Approximation of Large-Scale Dynamical Systems" (2005)
 *       Moore "Principal Component Analysis in Linear Systems" (1981)
 */

#ifndef BALANCING_TRANSFORM_H
#define BALANCING_TRANSFORM_H

#include "similarity_transform.h"

/* =========================================================================
 * L1: Gramian Computation
 * ========================================================================= */

/** Compute the controllability Gramian W_c by solving the Lyapunov equation:
 *    A W_c + W_c A^T + B B^T = 0
 *  This requires A to be stable (all eigenvalues in open left half-plane).
 *  Uses direct method: vec(W_c) = -(I⊗A + A⊗I)^{-1} vec(B B^T).
 *  O(n^6) — for small to medium systems.
 *
 *  @param sys  Stable LTI system
 *  @return     n×n controllability Gramian, or NULL on failure */
Matrix* gramian_controllability(const SSModel *sys);

/** Compute the observability Gramian W_o by solving the Lyapunov equation:
 *    A^T W_o + W_o A + C^T C = 0
 *  @param sys  Stable LTI system
 *  @return     n×n observability Gramian */
Matrix* gramian_observability(const SSModel *sys);

/* =========================================================================
 * L2: Hankel Singular Values
 * ========================================================================= */

/** Compute Hankel singular values: σ_i = sqrt(λ_i(W_c W_o)).
 *  These are system invariants (independent of coordinate choice) that
 *  quantify the joint controllability and observability of each state.
 *  Sorted in descending order.
 *
 *  @param sys  Stable LTI system
 *  @return     Array of n Hankel singular values (caller frees) */
double* hankel_singular_values(const SSModel *sys);

/** Print Hankel singular values with energy interpretation.
 *  The sum of HSVs equals the Hankel norm of the system.
 *  The i-th HSV indicates the energy transfer through the i-th state. */
void hankel_singular_values_print(const SSModel *sys);

/* =========================================================================
 * L2/L5: Balanced Realization
 * ========================================================================= */

/** Compute the balancing transformation T_b such that:
 *    W_c_tilde = T_b W_c T_b^T = Σ
 *    W_o_tilde = T_b^{-T} W_o T_b^{-1} = Σ
 *  where Σ = diag(σ_1, σ_2, ..., σ_n) with σ_1 ≥ σ_2 ≥ ... ≥ σ_n > 0.
 *
 *  Algorithm (Laub et al., 1987):
 *    1. Compute Cholesky factors: W_c = L_c L_c^T, W_o = L_o L_o^T
 *    2. Compute SVD: L_o^T L_c = U Σ V^T
 *    3. Balancing transformation: T = Σ^{1/2} U^T L_o^{-1}
 *       (or equivalently T^{-1} = L_c V Σ^{-1/2})
 *
 *  @param sys  Stable, minimal LTI system
 *  @return     n×n balancing transformation matrix, or NULL */
Matrix* balancing_transformation(const SSModel *sys);

/** Apply balancing transformation to get the balanced realization.
 *  @param sys  Stable, minimal LTI system
 *  @return     SSModel in balanced coordinates */
SSModel* balanced_realization(const SSModel *sys);

/* =========================================================================
 * L4/L5: Balanced Truncation (Model Order Reduction)
 * ========================================================================= */

/** Reduce system order by balanced truncation.
 *
 *  Given HSV σ_1 ≥ ... ≥ σ_r ≫ σ_{r+1} ≥ ... ≥ σ_n,
 *  truncate states corresponding to σ_{r+1}...σ_n.
 *  The reduced system of order r:
 *    - Preserves stability (if original is stable)
 *    - Satisfies H∞ error bound: ||G - G_r||_∞ ≤ 2 Σ_{i=r+1}^n σ_i
 *
 *  Theorem (Enns, 1984; Glover, 1984): Balanced truncation of a stable,
 *  minimal system yields a stable, minimal reduced-order system with
 *  guaranteed H∞ error bound.
 *
 *  @param sys       Stable, minimal LTI system
 *  @param reduced_n Desired reduced order (1 ≤ reduced_n < sys->n)
 *  @return          Reduced-order SSModel in balanced coordinates */
SSModel* balanced_truncation(const SSModel *sys, int reduced_n);

/** Compute the H∞ error bound for balanced truncation from order n to r.
 *  error_bound = 2 * Σ_{i=r}^{n-1} σ_i
 *  @param sys       Original system
 *  @param reduced_n Reduced order
 *  @return          H∞ error bound (upper bound on ||G - G_r||_∞) */
double balanced_truncation_error_bound(const SSModel *sys, int reduced_n);

/* =========================================================================
 * L4: Hankel Norm
 * ========================================================================= */

/** Compute the Hankel norm of the system: ||G||_H = σ_1 (largest HSV).
 *  The Hankel norm equals the largest Hankel singular value and
 *  bounds the energy transfer from past inputs to future outputs. */
double hankel_norm(const SSModel *sys);

/* =========================================================================
 * L5: Lyapunov Equation Solver (Bartels-Stewart)
 * ========================================================================= */

/** Solve the continuous-time Lyapunov equation:
 *    A X + X A^T + Q = 0
 *  using Bartels-Stewart algorithm for moderate-sized systems (n ≤ 100).
 *  Requires A to be stable.
 *
 *  @param A  n×n system matrix
 *  @param Q  n×n symmetric right-hand side
 *  @return   n×n solution X, or NULL on failure */
Matrix* lyapunov_solve(const Matrix *A, const Matrix *Q);

/* =========================================================================
 * L5: Minimality Check
 * ========================================================================= */

/** Check if the system is minimal (both controllable and observable).
 *  A minimal system has n Hankel singular values all > 0.
 *  @return 1 if minimal, 0 otherwise */
int is_minimal(const SSModel *sys, double tol);

#endif /* BALANCING_TRANSFORM_H */
