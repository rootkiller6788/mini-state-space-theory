/**
 * @file ex_inv_pendulum.c
 * @brief Inverted Pendulum Canonical Forms
 *
 * Linearized inverted pendulum on a cart:
 *   dx/dt = Ax + Bu, where A = [0 1 0 0; 0 0 -mg/M 0; 0 0 0 1; 0 0 g(M+m)/(Ml) 0]
 * This example demonstrates controllability analysis and CCF/OCF transformations.
 */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "canonical_forms.h"

int main(void) {
    printf("=== Inverted Pendulum Canonical Form Analysis ===\n\n");
    double M = 1.0, m = 0.1, l = 0.5, g = 9.81;
    state_space_t *pend = ss_alloc(4, 1, 1);
    /* A matrix (linearized about upright position) */
    matrix_set(pend->A, 0, 1, 1.0);
    matrix_set(pend->A, 1, 2, -m*g/M);
    matrix_set(pend->A, 2, 3, 1.0);
    matrix_set(pend->A, 3, 2, g*(M+m)/(M*l));
    /* B = [0; 1/M; 0; -1/(M*l)] */
    matrix_set(pend->B, 1, 0, 1.0/M);
    matrix_set(pend->B, 3, 0, -1.0/(M*l));
    /* C = [1 0 0 0] (cart position) */
    matrix_set(pend->C, 0, 0, 1.0);

    printf("Inverted Pendulum State-Space [n=%zu]:\n", pend->n);
    ss_print(pend, "Pendulum");

    /* Controllability analysis */
    controllability_result_t *cr = ss_test_controllability(pend);
    printf("Controllable: %s (rank=%zu, need=%zu)\n",
           cr->is_controllable ? "YES" : "NO", cr->rank, pend->n);
    controllability_result_free(cr);

    /* Compute eigenvalues */
    double er[4], ei[4];
    matrix_eigenvalues(pend->A, er, ei, 500);
    printf("Open-loop poles:");
    for (size_t i = 0; i < 4; i++)
        printf(" %.3f%+.3fj", er[i], ei[i]);
    printf("\n");

    /* Stability check */
    printf("Open-loop stable: %s\n",
           ss_is_stable_ct(pend) ? "YES" : "NO (unstable — needs control)");

    /* Try CCF (only if controllable) */
    matrix_t *T = NULL;
    state_space_t *ccf = ss_to_controllable_canonical(pend, &T);
    if (ccf) {
        printf("\nCCF Transformation Matrix T (4x4) computed.\n");
        printf("CCF A-matrix bottom row contains charpoly coefficients.\n");
        matrix_free(T);
        ss_free(ccf);
    }

    /* Cleanup */
    ss_free(pend);
    printf("\nDone.\n");
    return 0;
}
