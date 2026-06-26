/**
 * @file canonical_forms.h
 * @brief Canonical Forms for State-Space Realizations
 *
 * Every state-space realization can be transformed via similarity
 * transformation into various canonical forms. These forms reveal
 * structural properties and simplify analysis and design.
 *
 * Key canonical forms:
 * - Controllable canonical form (Controller form)
 * - Observable canonical form (Observer form)
 * - Jordan canonical form
 * - Modal (diagonal) canonical form
 * - Reachability canonical form (Wonham, 1979)
 *
 * Theorem (Luenberger 1967): Every controllable pair (A,B) has a
 * unique controllable canonical form up to reordering of blocks.
 *
 * References:
 *   Kailath, "Linear Systems", 1980, §2.4, §6.3
 *   Chen, "Linear System Theory and Design", 2012, §4.3
 *   Luenberger, "Canonical forms for linear multivariable systems", IEEE TAC, 1967
 *
 * Course mapping:
 *   MIT 6.241 — Canonical forms
 *   Berkeley EE221A — Linear system canonical decompositions
 *   Cambridge 3F2 — State-space realizations
 *
 * @knowledge L1: Controllable/observable canonical forms
 * @knowledge L3: Linear transformations, companion matrices
 */

#ifndef MINI_CANONICAL_FORMS_H
#define MINI_CANONICAL_FORMS_H

#include "matrix_ops.h"
#include "minimal_realization.h"

/*──────────────────────────────────────────────────────────────────────
 * Companion Matrix (L3: Mathematical Structure)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Build the companion matrix for polynomial
 *        p(s) = s^n + a_1 s^{n-1} + ... + a_{n-1} s + a_n.
 *
 * The companion matrix C has characteristic polynomial p(λ):
 *
 * C = [ -a_1  -a_2  ...  -a_{n-1}  -a_n ]
 *     [   1     0   ...     0        0   ]
 *     [   0     1   ...     0        0   ]
 *     [   .     .   ...     .        .   ]
 *     [   0     0   ...     1        0   ]
 *
 * Theorem: det(λI - C) = s^n + a_1 s^{n-1} + ... + a_n = p(λ).
 *
 * Complexity: O(n²)
 */
Matrix* companion_matrix(const double *den_coeffs, size_t n);

/*──────────────────────────────────────────────────────────────────────
 * SISO Canonical Forms
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Convert a state-space system to controllable canonical form
 *        (controller form).
 *
 * For SISO systems, returns {Ā, B̄, C̄, D} where Ā is in companion
 * form. The transformation T maps original states to canonical form:
 *   Ā = T A T^{-1}, B̄ = T B, C̄ = C T^{-1}
 *
 * Algorithm: Build T from the controllability matrix:
 *   T = C_c · H   where C_c = [B, AB, ..., A^{n-1}B]
 *   and H is the Hankel matrix of denominator coefficients.
 *
 * Theorem 4.3.1 (Chen): The pair (Ā, B̄) is always in controllable
 * canonical form and is always controllable.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_controllable_canonical(const SSSystem *sys, Matrix **T_out);

/**
 * @brief Convert a state-space system to observable canonical form
 *        (observer form).
 *
 * For SISO systems, returns {Ā, B̄, C̄, D} where Ā^T is in companion
 * form. The transformation is based on the observability matrix.
 *
 * Theorem 4.3.2 (Chen): The pair (Ā, C̄) is always in observable
 * canonical form and is always observable.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_observable_canonical(const SSSystem *sys, Matrix **T_out);

/*──────────────────────────────────────────────────────────────────────
 * Jordan Canonical Form
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Jordan block of size k for eigenvalue λ.
 *
 * J_k(λ) = [ λ  1  0  ...  0 ]
 *          [ 0  λ  1  ...  0 ]
 *          [ 0  0  λ  ...  0 ]
 *          [ .  .  .  ...  1 ]
 *          [ 0  0  0  ...  λ ]
 *
 * Complexity: O(k²)
 */
Matrix* jordan_block(double lambda, size_t k);

/**
 * @brief Compute the real Jordan canonical form of a matrix.
 *
 * The Jordan form reveals the eigenstructure:
 * - Distinct real eigenvalues → diagonal
 * - Repeated eigenvalues → Jordan blocks
 * - Complex eigenvalues → real block form with 2×2 blocks
 *
 * Theorem (Jordan Decomposition): Every real n×n matrix is similar
 * to a matrix in real Jordan canonical form.
 *
 * This implementation handles the case of distinct eigenvalues
 * (diagonalizable case). For repeated eigenvalues, it detects
 * the structure but may not fully compute generalized eigenvectors
 * (noted in documentation).
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_jordan_form(const SSSystem *sys, Matrix **T_out,
                             Complex **eigenvalues_out, size_t *num_blocks);

/**
 * @brief Convert to modal (diagonal) canonical form for systems
 *        with distinct eigenvalues.
 *
 * A = diag(λ_1, λ_2, ..., λ_n) where λ_i are the eigenvalues.
 * Each state is decoupled: ẋ_i = λ_i x_i + b_i u.
 *
 * Theorem: A system with distinct eigenvalues can be diagonalized
 * by the eigenvector matrix: A_diag = V^{-1} A V.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_modal_form(const SSSystem *sys, Matrix **T_out);

/**
 * @brief Gilbert's realization: from partial fraction expansion
 *        to diagonal state-space form.
 *
 * Given G(s) = Σ_{i=1}^n r_i / (s - λ_i) (distinct poles):
 *   A = diag(λ_1, ..., λ_n)
 *   B = [1, ..., 1]^T
 *   C = [r_1, ..., r_n]
 *
 * The residue r_i at pole λ_i determines the coupling from
 * input to output through mode i.
 *
 * Complexity: O(n)
 */
SSSystem* gilbert_realization_from_residues(const Complex *poles,
                                              const Complex *residues,
                                              size_t n);

/*──────────────────────────────────────────────────────────────────────
 * MIMO Canonical Forms
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute the controllability indices (Kronecker invariants)
 *        of a MIMO system.
 *
 * The controllability indices κ_1, ..., κ_m satisfy:
 *   Σ κ_i = n  (for controllable systems)
 * and determine the block structure of the MIMO controllable form.
 *
 * Algorithm (Luenberger 1967): Select linearly independent columns
 * from the controllability matrix in order.
 *
 * Complexity: O(n²·m)
 */
size_t* controllability_indices(const SSSystem *sys, size_t *num_indices,
                                 double tol);

/**
 * @brief Compute the observability indices of a MIMO system.
 *
 * Analogous to controllability indices but using the observability matrix.
 *
 * Complexity: O(n²·p)
 */
size_t* observability_indices(const SSSystem *sys, size_t *num_indices,
                               double tol);

/*──────────────────────────────────────────────────────────────────────
 * Generalized Canonical Forms
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Convert to the controller-Hessenberg form via orthogonal
 *        transformation.
 *
 * This is a numerically stable alternative to the controllable
 * canonical form that uses only orthogonal (unitary) transformations.
 *
 * A is reduced to upper Hessenberg form, revealing the controllable
 * subspace in a stable manner.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_controller_hessenberg(const SSSystem *sys, Matrix **T_out);

/**
 * @brief Convert to observer-Hessenberg form.
 *
 * Dual of controller-Hessenberg, using orthogonal transformations
 * to reveal the observable subspace.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_observer_hessenberg(const SSSystem *sys, Matrix **T_out);

/**
 * @brief Convert to the staircase form — reveals the Kronecker
 *        structure of the system pencil.
 *
 * Used for analyzing descriptor systems and systems that are
 * not strictly proper.
 *
 * Complexity: O(n³)
 */
SSSystem* ss_to_staircase_form(const SSSystem *sys, Matrix **T_out,
                                size_t *staircase_sizes, size_t *num_steps);

#endif /* MINI_CANONICAL_FORMS_H */
