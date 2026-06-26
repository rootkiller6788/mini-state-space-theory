/**
 * @file gramian.h
 * @brief Gramian Computation and Analysis for Minimal Realization
 *
 * Gramians quantify the controllability and observability of state-space
 * systems. They are fundamental to minimal realization, balanced truncation,
 * and model order reduction.
 *
 * Key relationships:
 * - Controllability Gramian W_c: quantifies minimum energy to reach states
 * - Observability Gramian W_o: quantifies output energy from initial states
 * - Hankel singular values: σ_i = sqrt(λ_i(W_c · W_o))
 *
 * References:
 *   Moore, "Principal component analysis in linear systems", IEEE TAC, 1981
 *   Antoulas, "Approximation of Large-Scale Dynamical Systems", 2005
 *   Datta, "Numerical Methods for Linear Control Systems", 2004
 *
 * Course mapping:
 *   MIT 6.241 — Lyapunov equations and Gramians
 *   Stanford ENGR207B — Controllability/observability Gramians
 *   ETH 151-0555 — Balanced realization
 *
 * @knowledge L3: Gramian matrices as quadratic forms
 * @knowledge L4: Lyapunov equation → positive definiteness of Gramians
 * @knowledge L5: Numerical solution of Lyapunov equations
 */

#ifndef MINI_GRAMIAN_H
#define MINI_GRAMIAN_H

#include "matrix_ops.h"
#include "minimal_realization.h"

/*──────────────────────────────────────────────────────────────────────
 * Empirical Gramian Computation (L5: Computational Methods)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute empirical controllability Gramian via simulation.
 *
 * For nonlinear systems or large systems where solving the Lyapunov
 * equation is impractical, the empirical Gramian is computed by
 * simulating impulse responses:
 *
 * W_c ≈ Σ_{k=1}^K x_k x_k^T  where x_k are states reached from
 * unit impulses in each input direction.
 *
 * For linear systems, this converges to the true Gramian as K → ∞.
 *
 * Complexity: O(K · n² · m) where K is number of time steps
 */
Matrix* empirical_controllability_gramian(const SSSystem *sys,
                                           double dt, size_t K);

/**
 * @brief Compute empirical observability Gramian.
 *
 * W_o ≈ Σ_{k=1}^K y_k^T y_k collected from state responses
 * to initial conditions spanning the state space.
 *
 * Complexity: O(K · n² · p)
 */
Matrix* empirical_observability_gramian(const SSSystem *sys,
                                         double dt, size_t K);

/*──────────────────────────────────────────────────────────────────────
 * Gramian Analysis (L4: Fundamental Laws)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Verify that a Gramian is positive definite (indicating
 *        controllability/observability).
 *
 * Theorem: W_c > 0 iff (A,B) is controllable.
 *
 * Returns the minimum eigenvalue (positive → controllable).
 * Complexity: O(n³)
 */
double gramian_min_eigenvalue(const Matrix *W);

/**
 * @brief Compute the condition number of the Gramian.
 *
 * Large condition number indicates near-uncontrollability or
 * near-unobservability — a warning for numerical algorithms.
 *
 * Complexity: O(n³)
 */
double gramian_condition_number(const Matrix *W);

/**
 * @brief Compute energy-to-reach for a target state x_target.
 *
 * The minimum control energy to reach x_target from x(0)=0 is:
 *   E = x_target^T · W_c^{-1} · x_target
 *
 * Theorem (Kalman 1960): This energy is finite iff x_target
 * lies in the controllable subspace.
 *
 * Complexity: O(n³)
 */
double controllability_energy(const Matrix *Wc, const double *x_target,
                               size_t n);

/**
 * @brief Compute output energy from initial state x_0.
 *
 * The total output energy with zero input is:
 *   E = x_0^T · W_o · x_0
 *
 * Theorem: This is the H₂ norm of the system's observability operator.
 *
 * Complexity: O(n²)
 */
double observability_energy(const Matrix *Wo, const double *x0, size_t n);

/*──────────────────────────────────────────────────────────────────────
 * Cholesky Factorization for Gramians
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute Cholesky factorization: W = L L^T.
 *
 * W must be symmetric positive definite.
 * Used in balanced realization algorithm.
 *
 * Theorem: Every symmetric positive definite matrix has a unique
 * Cholesky factorization with positive diagonal entries in L.
 *
 * Complexity: O(n³)
 */
Matrix* cholesky_lower(const Matrix *W);

/**
 * @brief Compute the Cholesky factor times a vector (matrix-free).
 *
 * Avoids forming the full Cholesky factor for large problems.
 * Complexity: O(n²)
 */
void cholesky_apply_lower(const Matrix *W, const double *v,
                          double *result, size_t n);

/*──────────────────────────────────────────────────────────────────────
 * Cross-Gramian (SISO systems)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute the cross-Gramian for SISO systems.
 *
 * The cross-Gramian W_x satisfies:
 *   A W_x + W_x A + B C = 0
 *
 * For SISO symmetric systems, W_x² = W_c · W_o, so the Hankel
 * singular values are |λ_i(W_x)|.
 *
 * This allows computing HSV without separately computing both Gramians.
 *
 * Complexity: O(n³)
 */
Matrix* cross_gramian(const SSSystem *sys);

/**
 * @brief Hankel singular values from cross-Gramian (SISO only).
 *
 * σ_i = |λ_i(W_x)|
 *
 * Complexity: O(n³)
 */
double* hsv_from_cross_gramian(const Matrix *Wx, size_t *n);

/*──────────────────────────────────────────────────────────────────────
 * Time-Limited Gramians
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute time-limited controllability Gramian.
 *
 * W_c(T) = ∫_0^T e^{Aτ} B B^T e^{A^T τ} dτ
 *
 * Quantifies controllability over finite horizon [0, T].
 *
 * Complexity: O(K·n³) via numerical integration with K steps
 */
Matrix* time_limited_controllability_gramian(const SSSystem *sys,
                                              double T, size_t K);

/**
 * @brief Compute time-limited observability Gramian.
 *
 * W_o(T) = ∫_0^T e^{A^T τ} C^T C e^{A τ} dτ
 *
 * Complexity: O(K·n³)
 */
Matrix* time_limited_observability_gramian(const SSSystem *sys,
                                            double T, size_t K);

/*──────────────────────────────────────────────────────────────────────
 * Frequency-Limited Gramians
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute frequency-limited controllability Gramian over [ω₁, ω₂].
 *
 * W_c(ω₁,ω₂) = 1/(2π) ∫_{ω₁}^{ω₂} (jωI - A)^{-1} B B^T (-jωI - A^T)^{-1} dω
 *
 * Used for model reduction within specific frequency bands.
 *
 * Complexity: O(K·n³) via numerical quadrature
 */
Matrix* freq_limited_controllability_gramian(const SSSystem *sys,
                                              double w1, double w2, size_t K);

/**
 * @brief Compute frequency-limited observability Gramian.
 *
 * Complexity: O(K·n³)
 */
Matrix* freq_limited_observability_gramian(const SSSystem *sys,
                                            double w1, double w2, size_t K);

/*──────────────────────────────────────────────────────────────────────
 * Discrete-Time Gramians
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute discrete-time controllability Gramian.
 *
 * W_c^d = Σ_{k=0}^∞ A^k B B^T (A^T)^k
 *
 * Solution of A W_c^d A^T - W_c^d + B B^T = 0.
 *
 * Complexity: O(n³)
 */
Matrix* discrete_controllability_gramian(const SSSystem *sys);

/**
 * @brief Compute discrete-time observability Gramian.
 *
 * W_o^d = Σ_{k=0}^∞ (A^T)^k C^T C A^k
 *
 * Solution of A^T W_o^d A - W_o^d + C^T C = 0.
 *
 * Complexity: O(n³)
 */
Matrix* discrete_observability_gramian(const SSSystem *sys);

#endif /* MINI_GRAMIAN_H */
