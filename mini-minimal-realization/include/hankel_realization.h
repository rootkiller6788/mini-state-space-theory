/**
 * @file hankel_realization.h
 * @brief Ho-Kalman Algorithm — Realization from Hankel Matrix
 *
 * The Ho-Kalman algorithm (1966) is the fundamental method for constructing
 * a minimal state-space realization from a sequence of Markov parameters
 * (impulse response samples). It operates on the block Hankel matrix.
 *
 * Key theorem (Ho & Kalman, 1966):
 *   Let {h_k}_{k=1}^∞ be the Markov parameters of an LTI system.
 *   Form the block Hankel matrix H_{r,c} (with r block-rows, c block-cols).
 *   If r and c are sufficiently large, then:
 *     rank(H_{r,c}) = n  (the McMillan degree)
 *   and a minimal realization can be extracted from any rank factorization
 *   H = O_r · C_c where O_r is the extended observability matrix
 *   and C_c is the extended controllability matrix.
 *
 * References:
 *   Ho & Kalman, "Effective construction of linear state-variable models
 *     from input/output functions", Regelungstechnik, 1966
 *   Zeiger & McEwen, "Approximate linear realizations of given dimension
 *     via Ho's algorithm", IEEE TAC, 1974
 *   Kung, "A new identification and model reduction algorithm via singular
 *     value decompositions", Asilomar, 1978
 *
 * Course mapping:
 *   Stanford ENGR207B — Realization theory
 *   Cambridge 3F2 — Minimal realization
 *   ETH 151-0555 — Linear System Theory
 *
 * @knowledge L5: Ho-Kalman algorithm
 * @knowledge L4: Realization from Hankel matrix
 */

#ifndef MINI_HANKEL_REALIZATION_H
#define MINI_HANKEL_REALIZATION_H

#include "matrix_ops.h"
#include "minimal_realization.h"

/*──────────────────────────────────────────────────────────────────────
 * Block Hankel Matrix
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Block Hankel matrix formed from Markov parameters.
 *
 * For MIMO systems with p outputs and m inputs, each Markov parameter
 * h_k is a p×m matrix. The block Hankel matrix H_{r,c} has dimensions
 * (p·r) × (m·c) with block (i,j) = h_{i+j-1}.
 *
 * H = [ h_1   h_2   h_3  ...  h_c    ]
 *     [ h_2   h_3   h_4  ...  h_{c+1}]
 *     [ ...   ...   ...  ...  ...     ]
 *     [ h_r   h_{r+1} ...  h_{r+c-1} ]
 */
typedef struct {
    Matrix   *H;            /**< the full Hankel matrix */
    size_t    block_rows;   /**< r = number of block rows */
    size_t    block_cols;   /**< c = number of block columns */
    size_t    p;            /**< output dimension */
    size_t    m;            /**< input dimension */
    size_t    num_markov;   /**< total Markov parameters used = r+c-1 */
} BlockHankel;

/**
 * @brief Hankel singular values and associated information.
 */
typedef struct {
    double   *singular_values;  /**< length = min(p·r, m·c) */
    size_t    num_values;       /**< number of singular values */
    double   *energy_cumsum;    /**< cumulative energy fraction */
    size_t    suggested_order;  /**< order suggestion via gap criterion */
} HankelSingularInfo;

/*──────────────────────────────────────────────────────────────────────
 * Ho-Kalman Algorithm Variants
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Build a block Hankel matrix from Markov parameters.
 *
 * Given Markov parameters h_1, ..., h_{r+c-1} (each p×m),
 * constructs the (p·r)×(m·c) block Hankel matrix.
 *
 * Theorem: The Hankel matrix rank equals the system order
 * for sufficiently large r, c (≥ n).
 *
 * Complexity: O(p·r·m·c)
 */
BlockHankel* build_block_hankel(const double *markov_params,
                                 size_t num_params,
                                 size_t p, size_t m,
                                 size_t block_rows, size_t block_cols);

/**
 * @brief Extract a minimal realization from a block Hankel matrix
 *        using the SVD-based Ho-Kalman algorithm.
 *
 * Algorithm:
 * 1. Compute SVD: H = U Σ V^T
 * 2. Determine order n from singular value decay
 * 3. Form extended observability matrix O_r = U_n · Σ_n^{1/2}
 * 4. Form extended controllability matrix C_c = Σ_n^{1/2} · V_n^T
 * 5. Extract C = first block-row of O_r
 * 6. Extract B = first block-column of C_c
 * 7. Extract A from the shift structure: A = O_r↓^+ · O_r↑
 *    where O_r↓ is O_r without last block-row,
 *    O_r↑ is O_r without first block-row, and ^+ denotes pseudoinverse.
 *
 * Theorem (Zeiger-McEwen 1974): This yields a minimal realization.
 *
 * Complexity: O((p·r)·(m·c)·min(p·r, m·c)) for SVD
 */
RealizationResult* ho_kalman_svd(const BlockHankel *hankel, double tol);

/**
 * @brief Ho-Kalman using a simpler rank-revealing approach.
 *
 * Uses partial Hankel factorization with column pivoting
 * rather than full SVD. Suitable for larger problems.
 *
 * Complexity: O(n·(p·r)·(m·c))
 */
RealizationResult* ho_kalman_pivoted(const BlockHankel *hankel, double tol);

/**
 * @brief Estimate the system order from Hankel singular values.
 *
 * Uses the singular value drop criterion:
 *   n = argmax_k (σ_k / σ_{k+1})
 *
 * Also computes the cumulative energy:
 *   E(k) = Σ_{i=1}^k σ_i² / Σ_{i=1}^{N} σ_i²
 *
 * Theorem (Kung 1978): The Hankel singular values decay in
 * steps that reveal the true system order.
 *
 * Complexity: O(N log N) for sorting
 */
size_t estimate_order_from_hsv(const double *singular_values,
                                size_t num_values,
                                double tol,
                                HankelSingularInfo *info);

/**
 * @brief Reconstruct Markov parameters from a state-space system.
 *
 * Computes h_k = C A^{k-1} B for k = 1, ..., N.
 *
 * Complexity: O(N·n³) naive, O(n³ + N·n²) optimized
 */
MarkovSequence* ss_to_markov(const SSSystem *sys, size_t N);

/**
 * @brief Verify that reconstructed Markov parameters match the original
 *        system's impulse response.
 *
 * Computes the relative error in Frobenius norm.
 *
 * Complexity: O(N·p·m)
 */
double verify_markov_match(const double *original, const double *reconstructed,
                           size_t N, size_t p, size_t m);

/*──────────────────────────────────────────────────────────────────────
 * Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Free a block Hankel matrix.
 */
void block_hankel_free(BlockHankel *bh);

/**
 * @brief Free Hankel singular value info.
 */
void hankel_singular_info_free(HankelSingularInfo *info);

/**
 * @brief Print Hankel singular values.
 */
void hankel_singular_print(const HankelSingularInfo *info);

#endif /* MINI_HANKEL_REALIZATION_H */
