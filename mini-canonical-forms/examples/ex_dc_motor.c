/**
 * @file ex_dc_motor.c
 * @brief DC Motor in Controllable Canonical Form
 *
 * Demonstrates canonical form analysis of a DC motor model.
 * Transfer function: G(s) = K / (s(Ls+R)(Js+b) + K^2)
 * Simplified: G(s) = 1 / (s^2 + 5s + 6)
 */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "canonical_forms.h"

int main(void) {
    printf("=== DC Motor Canonical Form Analysis ===\n\n");

    /* Build transfer function: G(s) = 1 / (s^2 + 5s + 6) */
    transfer_function_t *tf = tf_alloc(0, 2);
    tf->num[0] = 1.0;
    tf->den[0] = 6.0; tf->den[1] = 5.0; tf->den[2] = 1.0;
    printf("Transfer function:\n");
    tf_print(tf, "DC Motor");

    /* Convert to CCF */
    state_space_t *ss_ccf = tf_to_controllable_canonical(tf);
    printf("\nControllable Canonical Form:\n");
    ss_print(ss_ccf, "CCF");

    /* Check stability */
    printf("\nStability: %s\n", ss_is_stable_ct(ss_ccf) ? "STABLE" : "UNSTABLE");

    /* Compute eigenvalues */
    size_t n = ss_ccf->n;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    matrix_eigenvalues(ss_ccf->A, er, ei, 500);
    printf("Poles:");
    for (size_t i = 0; i < n; i++)
        printf(" %.3f%+.3fj", er[i], ei[i]);
    printf("\n");

    /* DC gain */
    printf("DC Gain: %.4f\n", ss_dc_gain(ss_ccf));

    /* Convert to OCF */
    state_space_t *ss_ocf = tf_to_observable_canonical(tf);
    printf("\nObservable Canonical Form:\n");
    ss_print(ss_ocf, "OCF");

    /* Cleanup */
    free(er); free(ei);
    tf_free(tf);
    ss_free(ss_ccf);
    ss_free(ss_ocf);
    printf("\nDone.\n");
    return 0;
}
