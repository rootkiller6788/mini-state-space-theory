/**
 * example_balancing.c
 * L6: Balanced Realization and Model Reduction
 *
 * Demonstrates balancing transformation and balanced truncation
 * for a flexible structure with two modes.
 *
 * Consider a lightly-damped structure:
 *   Mode 1: wn1=1, zeta1=0.05  (dominant)
 *   Mode 2: wn2=10, zeta2=0.02 (weakly controllable/observable)
 *
 * Balanced truncation reduces from order 4 to order 2.
 *
 * Course mapping:
 *   MIT 6.245 — Multivariable Control (model reduction)
 *   ETH 151-0563 — Robust Control (balanced truncation)
 *   Stanford ENGR210B — Robust (Hankel norm reduction)
 *
 * L7 Application: Flexible structure control (Boeing 747 flutter
 * suppression, NASA flexible spacecraft modeling)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "similarity_transform.h"
#include "balancing_transform.h"

int main(void) {
    printf("\n========================================\n");
    printf("  Balanced Truncation Example\n");
    printf("  Flexible Structure Model Reduction\n");
    printf("========================================\n\n");

    /* 4th-order system: two oscillatory modes */
    SSModel *flex = ss_model_create(4, 1, 1);
    if (!flex) { printf("Memory error\n"); return 1; }

    /* Mode 1: wn1=1, zeta1=0.05 (dominant, well-coupled) */
    /* Mode 2: wn2=10, zeta2=0.02 (weak coupling, small HSV) */

    /* A in block-diagonal form (modal coordinates):
     * Mode 1: [ -0.05   0.9987; -0.9987  -0.05  ]
     * Mode 2: [ -0.2    9.998;  -9.998   -0.2   ] */
    double w1 = 1.0, z1 = 0.05;
    double w2 = 10.0, z2 = 0.02;

    flex->A.data[0][0] = -z1*w1;  flex->A.data[0][1] = w1*sqrt(1-z1*z1);
    flex->A.data[1][0] = -w1*sqrt(1-z1*z1); flex->A.data[1][1] = -z1*w1;

    flex->A.data[2][2] = -z2*w2;  flex->A.data[2][3] = w2*sqrt(1-z2*z2);
    flex->A.data[3][2] = -w2*sqrt(1-z2*z2); flex->A.data[3][3] = -z2*w2;

    /* B: mode 1 well-excited, mode 2 weakly excited */
    flex->B.data[0][0] = 1.0;  /* strong coupling to mode 1 */
    flex->B.data[1][0] = 0.0;
    flex->B.data[2][0] = 0.1;  /* weak coupling to mode 2 */
    flex->B.data[3][0] = 0.0;

    /* C: mode 1 well-observed, mode 2 weakly observed */
    flex->C.data[0][0] = 1.0;
    flex->C.data[0][1] = 0.0;
    flex->C.data[0][2] = 0.05; /* weak output from mode 2 */
    flex->C.data[0][3] = 0.0;

    printf("Flexible structure (4th order, 2 modes):\n");
    ss_model_print(flex);

    /* Compute Hankel singular values */
    printf("\nHankel Singular Values:\n");
    hankel_singular_values_print(flex);

    printf("\nHankel norm (largest HSV): % .6e\n", hankel_norm(flex));

    /* Check minimality */
    if (is_minimal(flex, 1e-10)) {
        printf("System is MINIMAL (all states reachable and observable).\n");
    }

    /* Balanced truncation: reduce to 2nd order */
    SSModel *reduced = balanced_truncation(flex, 2);
    if (reduced) {
        printf("\nReduced system (2nd order after balanced truncation):\n");
        ss_model_print(reduced);

        double error_bound = balanced_truncation_error_bound(flex, 2);
        printf("H-infinity error bound: % .6e\n", error_bound);
        printf("(Guaranteed: ||G - G_r||_inf <= %.6e)\n", error_bound);

        ss_model_destroy(reduced);
    } else {
        printf("Balanced truncation failed.\n");
    }

    ss_model_destroy(flex);

    printf("\n========================================\n");
    printf("  Example complete.\n");
    printf("========================================\n\n");
    return 0;
}
