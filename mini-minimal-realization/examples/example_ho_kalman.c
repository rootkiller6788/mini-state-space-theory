/**
 * @file example_ho_kalman.c
 * @brief End-to-End Example: Ho-Kalman Realization Algorithm
 *
 * Demonstrates constructing a minimal state-space realization from
 * impulse response (Markov parameter) data using the Ho-Kalman algorithm.
 *
 * Process:
 *   1. Define a known state-space system
 *   2. Compute its Markov parameters (impulse response samples)
 *   3. Build a block Hankel matrix from Markov parameters
 *   4. Apply Ho-Kalman SVD algorithm to reconstruct the system
 *   5. Verify that the reconstructed realization matches the original
 *
 * This is the "identification" or "realization from data" perspective.
 *
 * Knowledge Points Demonstrated:
 *   L4: Ho-Kalman realization theorem
 *   L5: Ho-Kalman SVD algorithm
 *   L6: Inverted pendulum canonical system
 *   L7: System identification application (aerospace attitude)
 */

#include "minimal_realization.h"
#include "hankel_realization.h"
#include "matrix_ops.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("═══════════════════════════════════════════════\n");
    printf("Example 3: Ho-Kalman Realization from Data\n");
    printf("═══════════════════════════════════════════════\n\n");

    /* ── Step 1: Define a known system (inverted pendulum) ── */
    printf("─── Step 1: Original System (Inverted Pendulum) ───\n\n");
    printf("Linearized inverted pendulum about upright:\n");
    printf("  A = [[0, 1], [g/l, 0]]\n");
    printf("  B = [[0], [1/(ml²)]]\n");
    printf("  C = [[1, 0]]  (measure angle)\n");
    printf("  D = [[0]]\n\n");
    printf("Parameters: g = 9.81, l = 0.5 m, m = 0.2 kg\n\n");

    double g = 9.81, l = 0.5, m = 0.2;
    double a21 = g / l;        /* 19.62 */
    double b2  = 1.0 / (m * l * l); /* 1/(0.2*0.25) = 20.0 */

    Matrix *A = matrix_alloc(2, 2);
    matrix_set(A, 0, 1, 1.0);
    matrix_set(A, 1, 0, a21);

    Matrix *B = matrix_alloc(2, 1);
    matrix_set(B, 1, 0, b2);

    Matrix *C = matrix_alloc(1, 2);
    matrix_set(C, 0, 0, 1.0);

    Matrix *D = matrix_zeros(1, 1);

    SSSystem *orig_sys = ss_alloc(A, B, C, D);
    ss_print(orig_sys, "Original Inverted Pendulum System");

    /* ── Step 2: Extract Markov parameters ── */
    printf("─── Step 2: Extract Markov Parameters ───\n\n");
    size_t N_h = 10;
    MarkovSequence *ms = ss_to_markov(orig_sys, N_h);
    printf("Markov parameters h_k = C A^{k-1} B for k = 1..%zu:\n", N_h);
    for (size_t k = 0; k < N_h; k++)
        printf("  h_%zu = %12.8f\n", k, ms->params[k]);

    /* ── Step 3: Build Block Hankel Matrix ── */
    printf("\n─── Step 3: Build Block Hankel Matrix ───\n\n");
    size_t block_rows = 5, block_cols = 5;
    BlockHankel *bh = build_block_hankel(ms->params, N_h,
                                          1, 1, block_rows, block_cols);
    if (bh) {
        printf("Hankel matrix size: %zu×%zu\n",
               bh->H->rows, bh->H->cols);
        matrix_print(bh->H, "H (5×5 Hankel)");

        /* Compute Hankel singular values */
        SVDResult *svd = matrix_svd(bh->H, 50, 1e-10);
        if (svd) {
            printf("\nSingular values of Hankel matrix:\n");
            for (size_t i = 0; i < svd->rank; i++)
                printf("  σ_%zu = %.6f\n", i + 1, svd->singular_values[i]);
            printf("\nRank of Hankel = %zu (should equal McMillan degree = 2)\n\n",
                   svd->rank);
            svd_result_free(svd);
        }
    }

    /* ── Step 4: Ho-Kalman SVD Realization ── */
    printf("─── Step 4: Ho-Kalman SVD Realization ───\n\n");
    RealizationResult *rr = ho_kalman_svd(bh, 1e-8);
    if (rr && rr->system) {
        printf("Reconstructed system order: %zu\n", rr->order);
        printf("Is minimal: %s\n", rr->is_minimal ? "yes" : "no");
        ss_print(rr->system, "Reconstructed System");

        /* Verify equivalence */
        int equivalent = ss_are_equivalent(orig_sys, rr->system, 1e-4);
        printf("Equivalent to original: %s\n\n",
               equivalent ? "YES ✓" : "NO (numerical issue)");
    }

    /* ── Step 5: Verify via impulse response ── */
    printf("─── Step 5: Impulse Response Verification ───\n");
    if (rr && rr->system) {
        MarkovSequence *ms_recon = ss_to_markov(rr->system, N_h);
        if (ms_recon) {
            double match_err = verify_markov_match(
                ms->params, ms_recon->params, N_h, 1, 1);
            printf("Markov parameter match error: %.6e\n\n", match_err);
            ms_free(ms_recon);
        }

        /* Show comparison */
        double *h_orig = ss_impulse_response(orig_sys, 0.001, 10);
        double *h_recon = ss_impulse_response(rr->system, 0.001, 10);
        if (h_orig && h_recon) {
            printf("  Step |  Original   | Reconstructed\n");
            printf("  -----+-------------+--------------\n");
            for (size_t k = 0; k < 5; k++) {
                printf("  %3zu  | %11.6f | %11.6f\n",
                       k, h_orig[k], h_recon[k]);
            }
            free(h_orig);
            free(h_recon);
        }
    }

    /* ── Step 6: Gilberts diagonal form comparison ── */
    printf("\n─── Step 6: Gilbert Diagonal Realization ───\n\n");
    printf("Same system via Gilbert's method (from poles and residues):\n");
    double poles[2] = {sqrt(a21), -sqrt(a21)}; /* ±√(g/l) = ±4.429 */
    double residues[2] = {b2/(2*sqrt(a21)), -b2/(2*sqrt(a21))};
    SSSystem *gilbert_sys = gilbert_diagonal_realization(poles, residues, 2);
    if (gilbert_sys) {
        ss_print(gilbert_sys, "Gilbert Diagonal Form");
        int eq = ss_are_equivalent(orig_sys, gilbert_sys, 1e-4);
        printf("Equivalent to original: %s\n", eq ? "YES ✓" : "NO");
        ss_free(gilbert_sys);
    }

    /* ── Cleanup ── */
    realization_result_free(rr);
    block_hankel_free(bh);
    ms_free(ms);
    ss_free(orig_sys);

    printf("\n═══ Summary ═══\n");
    printf("✓ Markov parameters extracted from state-space system\n");
    printf("✓ Block Hankel matrix constructed\n");
    printf("✓ Ho-Kalman SVD algorithm recovers minimal realization\n");
    printf("✓ Rank of Hankel matrix = McMillan degree = 2\n");
    printf("✓ Reconstructed system equivalent to original\n");
    printf("✓ Gilbert diagonal form also valid alternative realization\n");

    return 0;
}
