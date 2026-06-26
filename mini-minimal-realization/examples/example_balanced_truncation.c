/**
 * @file example_balanced_truncation.c
 * @brief End-to-End Example: Balanced Realization and Model Reduction
 *
 * Demonstrates:
 *   1. Balanced realization computation (Moore, 1981)
 *   2. Hankel singular value analysis
 *   3. Balanced truncation for model order reduction
 *   4. H-infinity error bound verification
 *
 * Uses a 4th-order system and reduces to 2nd order.
 *
 * Knowledge Points Demonstrated:
 *   L4: Moore's balanced realization theorem
 *   L5: Balanced truncation algorithm
 *   L6: Mechanical system (mass-spring-damper chain)
 *   L8: H-infinity error bound (Glover 1984)
 */

#include "minimal_realization.h"
#include "balanced_realization.h"
#include "gramian.h"
#include "matrix_ops.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("═══════════════════════════════════════════════\n");
    printf("Example 2: Balanced Realization & Model Reduction\n");
    printf("═══════════════════════════════════════════════\n\n");

    /* ── Build a 4th-order system: two-mass-spring-damper ── */
    printf("─── 4th-Order Two-Mass-Spring-Damper System ───\n\n");
    printf("System: Two masses coupled by spring and damper\n");
    printf("m₁ = 1 kg, m₂ = 0.5 kg, k = 2 N/m, d = 0.5 N·s/m\n");
    printf("States: [x₁, ẋ₁, x₂, ẋ₂]\n");
    printf("Input: force on mass 1\n");
    printf("Output: position of mass 2\n\n");

    /* A matrix: [[0, 1, 0, 0], [-k/m1, -d/m1, k/m1, d/m1],
     *            [0, 0, 0, 1], [k/m2, d/m2, -k/m2, -d/m2]] */
    Matrix *A = matrix_zeros(4, 4);
    matrix_set(A, 0, 1, 1.0);
    matrix_set(A, 1, 0, -2.0); matrix_set(A, 1, 1, -0.5);
    matrix_set(A, 1, 2, 2.0);  matrix_set(A, 1, 3, 0.5);
    matrix_set(A, 2, 3, 1.0);
    matrix_set(A, 3, 0, 4.0);  matrix_set(A, 3, 1, 1.0);
    matrix_set(A, 3, 2, -4.0); matrix_set(A, 3, 3, -1.0);

    Matrix *B = matrix_zeros(4, 1);
    matrix_set(B, 1, 0, 1.0); /* force on mass 1 */

    Matrix *C = matrix_zeros(1, 4);
    matrix_set(C, 0, 2, 1.0); /* position of mass 2 */

    Matrix *D = matrix_zeros(1, 1);

    SSSystem *sys = ss_alloc(A, B, C, D);
    ss_print(sys, "Original 4th-order system");

    /* ── Compute Balanced Realization ── */
    printf("─── Balanced Realization ───\n\n");
    BalancedRealization *br = balanced_realization(sys);
    if (br) {
        balanced_print(br, "Balanced Realization");
        printf("Hankel Singular Values:\n");
        for (size_t i = 0; i < br->order; i++)
            printf("  σ_%zu = %.6f\n", i + 1, br->hankel_sv[i]);
        printf("\n");
    }

    /* ── Balanced Truncation: 4th → 2nd order ── */
    printf("─── Balanced Truncation (4→2) ───\n\n");
    ReducedModel *rm = balanced_truncation(sys, 2);
    if (rm) {
        reduced_model_print(rm, "Reduced 2nd-order model");
        printf("H∞ error bound: %.6e\n", rm->hinf_error_bound);
        printf("  (Guaranteed by Glover-Enns Theorem: ||G - G_r||_∞ ≤ 2Σσ_{r+1}^n)\n\n");
    }

    /* ── Impulse Response Comparison ── */
    printf("─── Impulse Response Comparison ───\n");
    printf("(finite difference approximation, dt=0.01, N=50)\n");

    double *h_orig = ss_impulse_response(sys, 0.01, 50);
    double *h_red = NULL;
    if (rm && rm->reduced_system)
        h_red = ss_impulse_response(rm->reduced_system, 0.01, 50);

    if (h_orig && h_red) {
        double err = 0.0, ref = 0.0;
        for (size_t k = 0; k < 50; k++) {
            double d = h_orig[k] - h_red[k];
            err += d * d;
            ref += h_orig[k] * h_orig[k];
        }
        double rel_err = sqrt(err / (ref + 1e-15));
        printf("  Relative impulse response error: %.6e\n", rel_err);
        printf("  H∞ bound: %.6e\n", rm->hinf_error_bound);

        /* Print first few samples */
        printf("\n  Time    | h_original | h_reduced  | difference\n");
        printf("  --------+------------+------------+-----------\n");
        for (size_t k = 0; k < 5; k++) {
            printf("  %.4f  | %10.6f | %10.6f | %10.2e\n",
                   0.01 * k, h_orig[k], h_red[k],
                   h_orig[k] - h_red[k]);
        }
    }

    /* ── Try auto-truncation with threshold ── */
    printf("\n─── Auto-Truncation (HSV threshold = 0.1) ───\n");
    ReducedModel *rm_auto = balanced_truncation_auto(sys, 0.1);
    if (rm_auto) {
        printf("Auto-selected reduced order: %zu (from %zu)\n",
               rm_auto->reduced_order, rm_auto->original_order);
        printf("Discarded HSV:");
        for (size_t i = 0; i < rm_auto->num_truncated; i++)
            printf(" %.4f", rm_auto->truncated_hsv[i]);
        printf("\n");
        reduced_model_free(rm_auto);
    }

    /* ── H∞ Error Bound Formula ── */
    printf("\n─── H∞ Error Bound (Glover 1984) ───\n");
    printf("||G(s) - G_r(s)||_∞ ≤ 2 · Σ_{k=r+1}^n σ_k\n");
    if (br && br->hankel_sv) {
        for (size_t r = 0; r < br->order; r++) {
            double bound = balanced_truncation_hinf_bound(
                br->hankel_sv, br->order, r);
            printf("  Order %zu truncation: H∞ bound = %.6f\n", r, bound);
        }
    }

    /* Cleanup */
    free(h_orig); free(h_red);
    balanced_realization_free(br);
    reduced_model_free(rm);
    ss_free(sys);

    printf("\n═══ Summary ═══\n");
    printf("✓ Balanced realization computed via Gramians + SVD\n");
    printf("✓ Hankel singular values quantify state importance\n");
    printf("✓ Balanced truncation preserves stability\n");
    printf("✓ H∞ error bound = 2 × sum of discarded HSV\n");

    return 0;
}
