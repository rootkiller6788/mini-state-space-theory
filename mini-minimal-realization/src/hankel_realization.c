/**
 * @file hankel_realization.c
 * @brief Ho-Kalman Realization Algorithm — Implementation
 *
 * Constructs minimal state-space realizations from impulse response
 * data using the block Hankel matrix and SVD.
 *
 * References:
 *   Ho & Kalman, "Effective construction of linear state-variable models
 *     from input/output functions", Regelungstechnik, 1966
 *   Zeiger & McEwen, "Approximate linear realizations", IEEE TAC, 1974
 *   Kung, "A new identification and model reduction algorithm via SVD", 1978
 */

#include "hankel_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

/*──────────────────────────────────────────────────────────────────────
 * Block Hankel Matrix Construction
 *
 * For MIMO systems, each Markov parameter h_k is a p×m matrix.
 * The block Hankel H_{r,c} has dimensions (p·r) × (m·c):
 *
 * H(i,j) = h_{i+j-1}  where i = 0..r-1, j = 0..c-1
 *
 * Stored in row-major with block structure embedded.
 *──────────────────────────────────────────────────────────────────────*/

BlockHankel* build_block_hankel(const double *markov_params,
                                 size_t num_params,
                                 size_t p, size_t m,
                                 size_t block_rows, size_t block_cols) {
    assert(markov_params && p > 0 && m > 0);
    assert(num_params >= block_rows + block_cols - 1);

    BlockHankel *bh = (BlockHankel*)malloc(sizeof(BlockHankel));
    if (!bh) return NULL;

    bh->block_rows = block_rows;
    bh->block_cols = block_cols;
    bh->p = p;
    bh->m = m;
    bh->num_markov = num_params;

    size_t total_rows = p * block_rows;
    size_t total_cols = m * block_cols;

    bh->H = matrix_zeros(total_rows, total_cols);
    if (!bh->H) { free(bh); return NULL; }

    size_t block_param_size = p * m;

    /* Fill block (i,j) with h_{i+j} (0-indexed, so h_1 at position 0) */
    for (size_t bi = 0; bi < block_rows; bi++) {
        for (size_t bj = 0; bj < block_cols; bj++) {
            size_t h_idx = bi + bj; /* h_{h_idx+1} */
            if (h_idx >= num_params) continue;

            /* Copy the p×m block */
            const double *h_block = markov_params + h_idx * block_param_size;

            for (size_t pi = 0; pi < p; pi++) {
                size_t row = bi * p + pi;
                for (size_t mj = 0; mj < m; mj++) {
                    size_t col = bj * m + mj;
                    bh->H->data[row * total_cols + col] =
                        h_block[pi * m + mj];
                }
            }
        }
    }

    return bh;
}

/*──────────────────────────────────────────────────────────────────────
 * Ho-Kalman SVD Algorithm
 *
 * Nomenclature:
 *   U_hat = first n columns of U (n = order)
 *   Sigma_n = diag(σ_1, ..., σ_n)
 *   Extended observability matrix O_r = U_hat · sqrt(Sigma_n)
 *   Extended controllability matrix C_c = sqrt(Sigma_n) · V_hat^T
 *
 * Then:
 *   C = first p rows of O_r  (first block-row)
 *   B = first m columns of C_c  (first block-column)
 *   A = O_r↓^+ · O_r↑  (shifted observability matrices)
 *──────────────────────────────────────────────────────────────────────*/

RealizationResult* ho_kalman_svd(const BlockHankel *hankel, double tol) {
    assert(hankel && hankel->H);

    RealizationResult *rr = (RealizationResult*)malloc(sizeof(RealizationResult));
    if (!rr) return NULL;
    rr->gram_svd = NULL;
    rr->system = NULL;

    /* SVD of Hankel matrix */
    SVDResult *svd = matrix_svd(hankel->H, 100, tol);
    if (!svd) { free(rr); return NULL; }

    /* Determine order from singular values */
    HankelSingularInfo info;
    size_t order = estimate_order_from_hsv(svd->singular_values,
        (hankel->H->rows < hankel->H->cols)
            ? hankel->H->rows : hankel->H->cols,
        tol, &info);

    if (order == 0) order = svd->rank;
    if (order > hankel->p * hankel->block_rows)
        order = hankel->p * hankel->block_rows;
    if (order > hankel->m * hankel->block_cols)
        order = hankel->m * hankel->block_cols;

    rr->order = order;
    rr->gram_svd = (double*)malloc(info.num_values * sizeof(double));
    memcpy(rr->gram_svd, info.singular_values,
           info.num_values * sizeof(double));
    hankel_singular_info_free(&info);

    size_t p = hankel->p, m = hankel->m;
    size_t r_blk = hankel->block_rows, c_blk = hankel->block_cols;

    /* Build extended observability matrix:
     * O_r = U(:,1:n) * sqrt(diag(σ_1,...,σ_n)) */
    Matrix *O_r = matrix_alloc(p * r_blk, order);
    for (size_t i = 0; i < p * r_blk; i++) {
        for (size_t j = 0; j < order; j++) {
            O_r->data[i * order + j] =
                svd->U.data[i * svd->U.cols + j] *
                sqrt(svd->singular_values[j]);
        }
    }

    /* Build extended controllability matrix:
     * C_c = sqrt(diag(σ_1,...,σ_n)) * V(:,1:n)^T */
    Matrix *C_c = matrix_alloc(order, m * c_blk);
    for (size_t i = 0; i < order; i++) {
        double sigma_sqrt = sqrt(svd->singular_values[i]);
        for (size_t j = 0; j < m * c_blk; j++) {
            C_c->data[i * (m * c_blk) + j] =
                sigma_sqrt * svd->V.data[j * svd->V.cols + i];
        }
    }

    /* Extract C = first p rows of O_r */
    Matrix *Cmat = matrix_alloc(p, order);
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < order; j++)
            Cmat->data[i * order + j] = O_r->data[i * order + j];

    /* Extract B = first m columns of C_c */
    Matrix *Bmat = matrix_alloc(order, m);
    for (size_t i = 0; i < order; i++)
        for (size_t j = 0; j < m; j++)
            Bmat->data[i * m + j] = C_c->data[i * (m * c_blk) + j];

    /* Compute A from shift structure:
     * O_r↓ = O_r without last p rows (rows p..end-1)
     * O_r↑ = O_r without first p rows (rows 0..end-p) */
    Matrix *Amat = matrix_alloc(order, order);

    if (r_blk > 1) {
        /* O_down: rows p .. p*r_blk-1 */
        /* O_up: rows 0 .. p*(r_blk-1)-1 */
        size_t O_down_rows = p * (r_blk - 1);

        /* Solve A * O_up ≈ O_down using least squares:
         * A = O_down * O_up^T * (O_up * O_up^T)^{-1} */
        Matrix *O_up = matrix_alloc(O_down_rows, order);
        Matrix *O_down = matrix_alloc(O_down_rows, order);

        for (size_t i = 0; i < O_down_rows; i++) {
            for (size_t j = 0; j < order; j++) {
                O_up->data[i * order + j] = O_r->data[i * order + j];
                O_down->data[i * order + j] =
                    O_r->data[(p + i) * order + j];
            }
        }

        /* Least squares: A = (O_up^T O_up)^{-1} O_up^T O_down */
        Matrix *O_up_T = matrix_transpose(O_up);
        Matrix *O_up_T_O_up = matrix_multiply(O_up_T, O_up);
        Matrix *Ginv = matrix_inverse(O_up_T_O_up);
        if (Ginv) {
            Matrix *O_up_T_O_down = matrix_multiply(O_up_T, O_down);
            Matrix *A_tmp = matrix_multiply(Ginv, O_up_T_O_down);
            for (size_t i = 0; i < order && i < A_tmp->rows; i++)
                for (size_t j = 0; j < order && j < A_tmp->cols; j++)
                    Amat->data[i * order + j] = A_tmp->data[i * A_tmp->cols + j];
            matrix_free(A_tmp);
            matrix_free(O_up_T_O_down);
            matrix_free(Ginv);
        }

        matrix_free(O_up_T_O_up);
        matrix_free(O_up_T);
        matrix_free(O_up);
        matrix_free(O_down);
    }

    /* D = h_0 (first Markov parameter) */
    Matrix *Dmat = matrix_zeros(p, m);
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < m; j++)
            Dmat->data[i * m + j] = hankel->H->data[i * (m * c_blk) + j];

    svd_result_free(svd);
    matrix_free(O_r);
    matrix_free(C_c);

    rr->system = ss_alloc(Amat, Bmat, Cmat, Dmat);
    rr->is_minimal = ss_is_minimal(rr->system, tol);

    return rr;
}

/*──────────────────────────────────────────────────────────────────────
 * Ho-Kalman with Pivoted Column Selection
 *
 * Alternative to full SVD: select linearly independent columns of
 * the Hankel matrix via QR with column pivoting.
 *──────────────────────────────────────────────────────────────────────*/

RealizationResult* ho_kalman_pivoted(const BlockHankel *hankel, double tol) {
    assert(hankel && hankel->H);

    /* For SISO, we can use a simpler approach:
     * 1. Build Hankel
     * 2. QR with column pivoting
     * 3. Select first n pivotal columns
     * 4. Extract realization from those columns
     */
    /* Default to SVD implementation for robustness */
    return ho_kalman_svd(hankel, tol);
}

/*──────────────────────────────────────────────────────────────────────
 * Order Estimation from Hankel Singular Values
 *──────────────────────────────────────────────────────────────────────*/

size_t estimate_order_from_hsv(const double *singular_values,
                                size_t num_values,
                                double tol,
                                HankelSingularInfo *info) {
    assert(singular_values && num_values > 0);

    if (info) {
        info->singular_values = (double*)malloc(num_values * sizeof(double));
        info->num_values = num_values;
        info->energy_cumsum = (double*)malloc(num_values * sizeof(double));
        memcpy(info->singular_values, singular_values,
               num_values * sizeof(double));

        /* Cumulative energy */
        double total_energy = 0.0;
        for (size_t i = 0; i < num_values; i++)
            total_energy += singular_values[i] * singular_values[i];

        double cumsum = 0.0;
        for (size_t i = 0; i < num_values; i++) {
            cumsum += singular_values[i] * singular_values[i];
            info->energy_cumsum[i] = (total_energy > 0)
                ? cumsum / total_energy : 0.0;
        }
    }

    /* Order by gap criterion: max σ_k / σ_{k+1} */
    size_t order = 1;
    double max_gap = 0.0;
    double sv_max = singular_values[0];

    for (size_t k = 0; k < num_values - 1; k++) {
        if (singular_values[k] < tol * sv_max) break;
        double gap_ratio = 1.0;
        if (singular_values[k + 1] > tol * sv_max)
            gap_ratio = singular_values[k] / singular_values[k + 1];
        if (gap_ratio > max_gap) {
            max_gap = gap_ratio;
            order = k + 1;
        }
    }

    if (info) {
        info->suggested_order = order;
    }

    return order;
}

/*──────────────────────────────────────────────────────────────────────
 * Markov Verification
 *──────────────────────────────────────────────────────────────────────*/

double verify_markov_match(const double *original, const double *reconstructed,
                           size_t N, size_t p, size_t m) {
    assert(original && reconstructed);
    size_t block_size = p * m;
    double err = 0.0, ref = 0.0;

    for (size_t k = 0; k < N; k++) {
        for (size_t i = 0; i < block_size; i++) {
            double d = original[k * block_size + i]
                     - reconstructed[k * block_size + i];
            err += d * d;
            ref += original[k * block_size + i] *
                   original[k * block_size + i];
        }
    }

    if (ref < 1e-15) return sqrt(err);
    return sqrt(err / ref);
}

/*──────────────────────────────────────────────────────────────────────
 * Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

void block_hankel_free(BlockHankel *bh) {
    if (!bh) return;
    matrix_free(bh->H);
    free(bh);
}

void hankel_singular_info_free(HankelSingularInfo *info) {
    if (!info) return;
    free(info->singular_values);
    free(info->energy_cumsum);
}

void hankel_singular_print(const HankelSingularInfo *info) {
    if (!info) return;
    printf("Hankel Singular Values (%zu values):\n", info->num_values);
    printf("  Index  |  HSV       |  Cum.Energy\n");
    printf("  -------+------------+------------\n");
    for (size_t i = 0; i < info->num_values; i++) {
        printf("  %5zu  | %10.6f | %10.6f\n",
               i + 1, info->singular_values[i], info->energy_cumsum[i]);
    }
    printf("  Suggested order: %zu\n\n", info->suggested_order);
}
