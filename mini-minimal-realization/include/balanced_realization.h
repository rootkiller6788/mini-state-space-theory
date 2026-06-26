/**
 * @file balanced_realization.h
 * @brief Balanced Realization and Truncation for Model Order Reduction
 *
 * A balanced realization is one where the controllability and observability
 * Gramians are equal and diagonal. The diagonal entries are the Hankel
 * singular values, which quantify the contribution of each state to the
 * input-output behavior.
 *
 * Balanced truncation (Moore, 1981) removes states with small Hankel
 * singular values while preserving stability and providing an H-infinity
 * error bound.
 *
 * Key theorems:
 * - Moore's Balanced Realization Theorem (1981)
 * - Pernebo-Silverman error bound (1982): ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k
 * - Stability preservation: If G(s) is stable, G_r(s) is stable.
 *
 * References:
 *   Moore, "Principal component analysis in linear systems:
 *     controllability, observability, and model reduction", IEEE TAC, 1981
 *   Glover, "All optimal Hankel-norm approximations of linear multivariable
 *     systems and their L∞ error bounds", IJC, 1984
 *   Antoulas, "Approximation of Large-Scale Dynamical Systems", 2005
 *
 * Course mapping:
 *   Stanford ENGR210B — Robust and Optimal Control (model reduction)
 *   MIT 6.245 — Multivariable Control (balanced truncation)
 *   ETH 151-0563 — Robust Control (H-infinity model reduction)
 *
 * @knowledge L5: Balanced realization algorithm
 * @knowledge L4: Hankel singular value decomposition theorem
 * @knowledge L8: H-infinity balanced truncation
 */

#ifndef MINI_BALANCED_REALIZATION_H
#define MINI_BALANCED_REALIZATION_H

#include "matrix_ops.h"
#include "minimal_realization.h"

/*──────────────────────────────────────────────────────────────────────
 * Data Structures
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Controllability and observability Gramians.
 *
 * Controllability Gramian W_c: A W_c + W_c A^T + B B^T = 0
 * Observability Gramian W_o: A^T W_o + W_o A + C^T C = 0
 *
 * These are the unique positive semidefinite solutions of the
 * continuous-time Lyapunov equations for stable A.
 *
 * Theorem 4.4 (Kailath): W_c > 0 iff (A,B) is controllable.
 * W_o > 0 iff (A,C) is observable.
 */
typedef struct {
    Matrix *Wc;  /**< controllability Gramian (n×n) */
    Matrix *Wo;  /**< observability Gramian (n×n) */
} Gramians;

/**
 * @brief Balanced realization result.
 */
typedef struct {
    SSSystem *system;            /**< balanced state-space realization */
    Matrix   *T;                 /**< balancing transformation */
    Matrix   *T_inv;             /**< inverse transformation */
    double   *hankel_sv;         /**< Hankel singular values (n entries) */
    size_t    order;             /**< system order */
    int       is_balanced;       /**< verification: Gramians are equal/diagonal */
    double    balance_error;     /**< max deviation from perfect balance */
} BalancedRealization;

/**
 * @brief Reduced-order model from balanced truncation.
 */
typedef struct {
    SSSystem *reduced_system;    /**< reduced-order state-space system */
    size_t    original_order;    /**< n (original order) */
    size_t    reduced_order;     /**< r (reduced order) */
    double   *truncated_hsv;     /**< the truncated Hankel singular values */
    size_t    num_truncated;     /**< count of truncated states */
    double    hinf_error_bound;  /**< H-infinity error bound: 2*sum(σ_{r+1}^n) */
    double    h2_error_estimate; /**< estimate of H2 norm error */
} ReducedModel;

/*──────────────────────────────────────────────────────────────────────
 * Lyapunov Equation Solvers
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Solve the continuous Lyapunov equation: A X + X A^T + Q = 0.
 *
 * Uses the Bartels-Stewart algorithm:
 * 1. Compute real Schur form of A: A = U T U^T
 * 2. Transform Q̂ = U^T Q U
 * 3. Solve T Y + Y T^T + Q̂ = 0 (back-substitution on quasi-triangular T)
 * 4. Recover X = U Y U^T
 *
 * Theorem 2.1 (Bartels-Stewart 1972): The solution X exists and is
 * unique iff λ_i(A) + λ_j(A) ≠ 0 for all i,j.
 *
 * For stable A, this is always satisfied (Re(λ_i) < 0).
 *
 * Complexity: O(n³)
 */
Matrix* solve_lyapunov_continuous(const Matrix *A, const Matrix *Q);

/**
 * @brief Solve the discrete Lyapunov equation: A X A^T - X + Q = 0.
 *
 * Uses the same Bartels-Stewart approach adapted to discrete time.
 *
 * Theorem: Solution exists and is unique iff λ_i(A)·λ_j(A) ≠ 1 for all i,j.
 *
 * Complexity: O(n³)
 */
Matrix* solve_lyapunov_discrete(const Matrix *A, const Matrix *Q);

/*──────────────────────────────────────────────────────────────────────
 * Gramian Computations
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute controllability Gramian W_c by solving
 *        A W_c + W_c A^T + B B^T = 0.
 *
 * Complexity: O(n³)
 */
Matrix* controllability_gramian(const SSSystem *sys);

/**
 * @brief Compute observability Gramian W_o by solving
 *        A^T W_o + W_o A + C^T C = 0.
 *
 * Complexity: O(n³)
 */
Matrix* observability_gramian(const SSSystem *sys);

/**
 * @brief Compute both Gramians simultaneously.
 *
 * Complexity: O(n³)
 */
Gramians* compute_gramians(const SSSystem *sys);

/**
 * @brief Free Gramian pair.
 */
void gramians_free(Gramians *g);

/*──────────────────────────────────────────────────────────────────────
 * Balanced Realization (Moore, 1981)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute a balanced realization.
 *
 * Algorithm:
 * 1. Compute controllability Gramian W_c and observability Gramian W_o
 * 2. Compute Cholesky factors: W_c = L_c L_c^T, W_o = L_o L_o^T
 * 3. Compute SVD: L_o^T L_c = U Σ V^T  (Σ contains Hankel singular values)
 * 4. Form balancing transformation: T = L_c V Σ^{-1/2}, T^{-1} = Σ^{-1/2} U^T L_o^T
 * 5. Transform: A_b = T^{-1} A T, B_b = T^{-1} B, C_b = C T
 *
 * Theorem (Moore 1981): In the balanced coordinates,
 * W_c^bal = W_o^bal = Σ = diag(σ_1, ..., σ_n).
 *
 * Complexity: O(n³)
 */
BalancedRealization* balanced_realization(const SSSystem *sys);

/**
 * @brief Compute Hankel singular values without full balancing.
 *
 * σ_i = sqrt(λ_i(W_c · W_o)) — the eigenvalues of the product
 * of controllability and observability Gramians.
 *
 * Theorem: Hankel singular values are similarity-invariant.
 *
 * Complexity: O(n³)
 */
double* hankel_singular_values(const SSSystem *sys, size_t *n);

/*──────────────────────────────────────────────────────────────────────
 * Balanced Truncation (Model Reduction)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Perform balanced truncation to reduce system order.
 *
 * Algorithm:
 * 1. Compute balanced realization
 * 2. Reorder states so Hankel singular values are in descending order
 * 3. Partition: keep first r states, truncate the rest
 * 4. Extract reduced-order A_r, B_r, C_r, D_r matrices
 *
 * Theorem (Pernebo-Silverman 1982): If the original system is
 * stable and minimal, the reduced system is also stable and
 * the H∞ error satisfies ||G - G_r||_∞ ≤ 2 Σ_{k=r+1}^n σ_k.
 *
 * Complexity: O(n³)
 */
ReducedModel* balanced_truncation(const SSSystem *sys,
                                   size_t reduced_order);

/**
 * @brief Automatically select reduced order from a threshold on
 *        the normalized Hankel singular values.
 *
 * Keeps states with σ_k / σ_1 > threshold.
 *
 * Complexity: O(n³) (dominated by balanced realization)
 */
ReducedModel* balanced_truncation_auto(const SSSystem *sys,
                                        double threshold);

/**
 * @brief Compute the H∞ error bound for balanced truncation.
 *
 * bound = 2 · Σ_{k=r+1}^n σ_k
 *
 * This is the Glover-Enns bound — a guaranteed upper bound
 * on ||G(s) - G_r(s)||_∞.
 */
double balanced_truncation_hinf_bound(const double *hsv,
                                       size_t n, size_t r);

/*──────────────────────────────────────────────────────────────────────
 * Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

void balanced_realization_free(BalancedRealization *br);
void reduced_model_free(ReducedModel *rm);
void balanced_print(const BalancedRealization *br, const char *name);
void reduced_model_print(const ReducedModel *rm, const char *name);

#endif /* MINI_BALANCED_REALIZATION_H */
