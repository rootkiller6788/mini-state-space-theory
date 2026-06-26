/**
 * @file ex_mass_spring.c
 * @brief Mass-Spring-Damper in Multiple Canonical Forms
 *
 * System: m*x'' + c*x' + k*x = F
 * G(s) = 1 / (m*s^2 + c*s + k) = 1 / (s^2 + 2*zeta*wn*s + wn^2)
 * Parameters: m=1, c=0.4, k=1 (zeta=0.2, wn=1)
 *
 * Demonstrates CCF, OCF, diagonal, and modal canonical forms.
 */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "canonical_forms.h"

int main(void) {
    printf("=== Mass-Spring-Damper Canonical Forms ===\n\n");
    double m = 1.0, c = 0.4, k = 1.0;
    double wn = sqrt(k/m), zeta = c/(2.0*sqrt(k*m));
    printf("Parameters: m=%.2f, c=%.2f, k=%.2f\n", m, c, k);
    printf("wn=%.3f rad/s, zeta=%.3f\n\n", wn, zeta);

    /* Build TF: G(s) = 1 / (s^2 + 0.4*s + 1) */
    transfer_function_t *tf = tf_alloc(0, 2);
    tf->num[0] = 1.0;
    tf->den[0] = k; tf->den[1] = c; tf->den[2] = m;
    tf_print(tf, "MSD");

    /* CCF realization */
    state_space_t *ccf = tf_to_controllable_canonical(tf);
    printf("\n--- CCF ---\n");
    ss_print(ccf, "CCF");

    /* OCF realization */
    state_space_t *ocf = tf_to_observable_canonical(tf);
    printf("\n--- OCF ---\n");
    ss_print(ocf, "OCF");

    /* Controllability/Observability check */
    printf("CCF minimal: %s\n", ss_is_minimal(ccf) ? "YES" : "NO");
    printf("OCF minimal: %s\n", ss_is_minimal(ocf) ? "YES" : "NO");

    /* Damping and natural frequency */
    printf("Damping ratio: %.4f\n", ss_min_damping_ratio(ccf));
    printf("Natural freq:  %.4f rad/s\n", ss_max_natural_frequency(ccf));

    /* Step response snapshot */
    double y[10];
    ss_step_response(ccf, 20.0, y, 10);
    printf("Step response (first 10 points, dt=2s):\n");
    for (int i = 0; i < 10; i++)
        printf("  t=%.1f: y=%.4f\n", (i+1)*2.0, y[i]);

    /* H2 norm */
    printf("H2 norm: %.6f\n", ss_h2_norm(ccf));

    /* Cleanup */
    tf_free(tf); ss_free(ccf); ss_free(ocf);
    printf("\nDone.\n");
    return 0;
}
