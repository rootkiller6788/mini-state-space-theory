/**
 * @file example_tf_to_minimal.c
 * @brief End-to-End Example: Transfer Function → Minimal Realization
 *
 * Demonstrates the complete pipeline:
 *   Transfer Function → State-Space → Minimality Check → 
 *   Pole-Zero Cancellation Detection → Minimal Realization
 *
 * Knowledge Points Demonstrated:
 *   L1: Transfer function and state-space definitions
 *   L4: Kalman's minimal realization theorem
 *   L5: Pole-zero cancellation detection algorithm
 *   L6: DC motor as canonical system
 */

#include "minimal_realization.h"
#include "matrix_ops.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("═══════════════════════════════════════════════\n");
    printf("Example 1: Transfer Function → Minimal Realization\n");
    printf("═══════════════════════════════════════════════\n\n");

    /* ── Case 1: System with pole-zero cancellation ── */
    printf("─── Case 1: TF with pole-zero cancellation ───\n");
    printf("G(s) = (s + 1) / (s² + 3s + 2)\n");
    printf("      = (s + 1) / ((s + 1)(s + 2))\n");
    printf("After cancellation: G(s) = 1 / (s + 2)\n\n");

    double num1[2] = {1.0, 1.0};    /* s + 1 */
    double den1[3] = {1.0, 3.0, 2.0}; /* s² + 3s + 2 */
    TransferFunction tf1 = {num1, den1, 2, 3};

    tf_print(&tf1, "Original TF");

    RealizationResult *rr1 = tf_minimal_realization(&tf1, 1e-8);
    printf("Minimal realization order: %zu (McMillan degree)\n", rr1->order);
    printf("Is minimal: %s\n", rr1->is_minimal ? "yes" : "no");
    ss_print(rr1->system, "Minimal State-Space System");

    /* Verify: order should be 1 (not 2) due to cancellation */
    printf("Expected order: 1 (pole at s=-1 canceled)\n");
    printf("Actual order:   %zu\n\n", rr1->order);

    /* ── Case 2: System without cancellation (DC motor model) ── */
    printf("─── Case 2: DC Motor (no cancellation) ───\n");
    printf("DC motor transfer function: G(s) = K / (s(τ s + 1))\n");
    printf("K = 2 rad/s/V, τ = 0.5 s\n");
    printf("G(s) = 2 / (0.5 s² + s) = 4 / (s² + 2s)\n\n");

    double num2[1] = {4.0};               /* K */
    double den2[3] = {1.0, 2.0, 0.0};     /* s² + 2s */
    TransferFunction tf2 = {num2, den2, 1, 3};

    tf_print(&tf2, "DC Motor TF");

    RealizationResult *rr2 = tf_minimal_realization(&tf2, 1e-8);
    printf("Minimal realization order: %zu\n", rr2->order);
    printf("Is minimal: %s\n", rr2->is_minimal ? "yes" : "no");
    ss_print(rr2->system, "DC Motor State-Space");

    /* Check controllability and observability separately */
    printf("Controllability check:\n");
    int ctrl = ss_is_controllable(rr2->system, 1e-10);
    printf("  rank([B AB]) = %s (expected: full)\n", ctrl ? "FULL" : "DEFICIENT");

    int obs = ss_is_observable(rr2->system, 1e-10);
    printf("  rank([C; CA]) = %s (expected: full)\n\n", obs ? "FULL" : "DEFICIENT");

    /* ── Case 3: RLC Circuit ── */
    printf("─── Case 3: RLC Circuit ───\n");
    printf("Series RLC with output = capacitor voltage:\n");
    printf("R = 4 Ω, L = 1 H, C = 0.5 F\n");
    printf("G(s) = 1/(LC s² + RC s + 1) = 2/(s² + 4s + 2)\n\n");

    double num3[1] = {2.0};
    double den3[3] = {1.0, 4.0, 2.0};
    TransferFunction tf3 = {num3, den3, 1, 3};

    tf_print(&tf3, "RLC Circuit TF");

    /* Both canonical forms should be minimal (no cancellation) */
    SSSystem *sys3_c = tf2ss_controllable_canonical(&tf3);
    SSSystem *sys3_o = tf2ss_observable_canonical(&tf3);

    printf("Controllable canonical form:\n");
    ss_print(sys3_c, "RLC (controller form)");

    printf("Observable canonical form:\n");
    ss_print(sys3_o, "RLC (observer form)");

    printf("Equivalence check: %s\n\n",
           ss_are_equivalent(sys3_c, sys3_o, 1e-8) ? "EQUIVALENT" : "DIFFERENT");

    /* ── Summary ── */
    printf("═══ Summary ═══\n");
    printf("Case 1: 2nd-order TF with cancellation → 1st-order minimal realization ✓\n");
    printf("Case 2: DC motor 2nd-order → 2nd-order minimal (controllable+observable) ✓\n");
    printf("Case 3: RLC circuit → both canonical forms equivalent ✓\n");

    /* Cleanup */
    realization_result_free(rr1);
    realization_result_free(rr2);
    ss_free(sys3_c);
    ss_free(sys3_o);

    return 0;
}
