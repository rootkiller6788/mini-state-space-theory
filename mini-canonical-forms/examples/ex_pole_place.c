/**
 * @file ex_pole_place.c
 * @brief Pole Placement Design using Canonical Forms
 *
 * Demonstrates how the CCF enables simple pole placement.
 * System: G(s) = 1/(s^2 + 3s + 2)
 * Desired closed-loop poles: s = -2, -4 (charpoly: s^2 + 6s + 8)
 *
 * In CCF, state feedback gains are simply:
 *   K = [a0_desired - a0, a1_desired - a1]
 *     = [8-2, 6-3] = [6, 3]
 */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "canonical_forms.h"

int main(void) {
    printf("=== Pole Placement via CCF ===\n\n");

    /* Build open-loop system */
    transfer_function_t *tf = tf_alloc(0, 2);
    tf->num[0] = 1.0;
    tf->den[0] = 2.0; tf->den[1] = 3.0; tf->den[2] = 1.0;
    printf("Open-loop TF:\n");
    tf_print(tf, "G(s)");

    state_space_t *ss_ol = tf_to_controllable_canonical(tf);
    printf("\nOpen-loop CCF:\n");
    ss_print(ss_ol, "OpenLoop");

    /* Compute open-loop eigenvalues */
    double ol_er[2], ol_ei[2];
    matrix_eigenvalues(ss_ol->A, ol_er, ol_ei, 500);
    printf("Open-loop poles:");
    for (int i = 0; i < 2; i++)
        printf(" %.3f%+.3fj", ol_er[i], ol_ei[i]);
    printf("\n");

    /* Desired characteristic polynomial: s^2 + 6s + 8 */
    double a0_des = 8.0, a1_des = 6.0;
    double a0_ol = tf->den[0], a1_ol = tf->den[1];
    double K[2] = {a0_des - a0_ol, a1_des - a1_ol};
    printf("\nState feedback gains: K = [%.2f, %.2f]\n", K[0], K[1]);

    /* Closed-loop A matrix: A_cl = A - B*K */
    state_space_t *ss_cl = ss_alloc(2, 1, 1);
    for (size_t i = 0; i < 2; i++)
        for (size_t j = 0; j < 2; j++)
            matrix_set(ss_cl->A, i, j, matrix_get(ss_ol->A, i, j));
    for (size_t j = 0; j < 2; j++)
        matrix_set(ss_cl->A, 1, j,
                   matrix_get(ss_cl->A, 1, j) - K[j]);
    matrix_set(ss_cl->B, 1, 0, 1.0);
    matrix_set(ss_cl->C, 0, 0, 1.0);

    printf("\nClosed-loop system:\n");
    ss_print(ss_cl, "ClosedLoop");

    /* Verify closed-loop poles */
    double cl_er[2], cl_ei[2];
    matrix_eigenvalues(ss_cl->A, cl_er, cl_ei, 500);
    printf("Closed-loop poles:");
    for (int i = 0; i < 2; i++)
        printf(" %.3f%+.3fj", cl_er[i], cl_ei[i]);
    printf("\n");

    printf("Closed-loop stable: %s\n",
           ss_is_stable_ct(ss_cl) ? "YES" : "NO");

    /* Comparison: step response */
    double y_ol[5], y_cl[5];
    ss_step_response(ss_ol, 5.0, y_ol, 5);
    ss_step_response(ss_cl, 5.0, y_cl, 5);
    printf("\nStep response comparison (dt=1s):\n");
    printf("  t     OpenLoop   ClosedLoop\n");
    for (int i = 0; i < 5; i++)
        printf("  %.1f   %.4f     %.4f\n", (i+1)*1.0, y_ol[i], y_cl[i]);

    /* Cleanup */
    tf_free(tf); ss_free(ss_ol); ss_free(ss_cl);
    printf("\nDone.\n");
    return 0;
}
