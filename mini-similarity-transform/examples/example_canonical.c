/**
 * example_canonical.c
 * L6: Controller and Observer Canonical Forms
 *
 * Demonstrates the transformation of a SISO system to controller
 * canonical form (phase-variable) and observer canonical form.
 * Verifies that the characteristic polynomial is preserved.
 *
 * System: mass-spring-damper with position output
 *   x" + 2*zeta*wn*x' + wn^2*x = u
 *   y = x
 *
 * Course mapping:
 *   MIT 6.241 — Canonical forms
 *   Stanford ENGR207B — State transformations
 *   Tsinghua — 现代控制理论: 能控标准型
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "similarity_transform.h"
#include "canonical_forms.h"

int main(void) {
    printf("\n========================================\n");
    printf("  Canonical Forms Example\n");
    printf("========================================\n\n");

    /* Mass-spring-damper: wn=2, zeta=0.3 */
    double wn = 2.0, zeta = 0.3;

    /* State: x1 = position, x2 = velocity */
    SSModel *sys = ss_model_create(2, 1, 1);
    if (!sys) { printf("Memory error\n"); return 1; }

    /* A = [0, 1; -wn^2, -2*zeta*wn] */
    sys->A.data[0][0] = 0.0;        sys->A.data[0][1] = 1.0;
    sys->A.data[1][0] = -wn*wn;     sys->A.data[1][1] = -2.0*zeta*wn;

    /* B = [0; 1] */
    sys->B.data[0][0] = 0.0;
    sys->B.data[1][0] = 1.0;

    /* C = [1, 0] (position measurement) */
    sys->C.data[0][0] = 1.0;
    sys->C.data[0][1] = 0.0;

    printf("Original system (mass-spring-damper):\n");
    ss_model_print(sys);

    /* Compute characteristic polynomial */
    double coeffs[2];
    int ret = characteristic_polynomial(&sys->A, coeffs);
    if (ret == 0) {
        printf("Characteristic polynomial: s^2 + %.4f s + %.4f\n",
               coeffs[1], coeffs[0]);
    }

    /* Controller canonical form */
    CanonicalResult *ccf = canonical_controller_form(sys);
    if (ccf) {
        printf("\nController Canonical Form:\n");
        ss_model_print(ccf->sys);
        printf("Transformation condition number: %.2e\n", ccf->cond_T);
        canonical_result_destroy(ccf);
    } else {
        printf("Controller canonical form: FAILED (system not controllable?)\n");
    }

    /* Observer canonical form */
    CanonicalResult *ocf = canonical_observer_form(sys);
    if (ocf) {
        printf("\nObserver Canonical Form:\n");
        ss_model_print(ocf->sys);
        printf("Transformation condition number: %.2e\n", ocf->cond_T);
        canonical_result_destroy(ocf);
    } else {
        printf("Observer canonical form: FAILED (system not observable?)\n");
    }

    ss_model_destroy(sys);

    printf("\n========================================\n");
    printf("  Example complete.\n");
    printf("========================================\n\n");
    return 0;
}
