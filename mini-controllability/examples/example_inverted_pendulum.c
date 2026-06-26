/**
 * example_inverted_pendulum.c - Inverted pendulum controllability analysis
 *
 * Demonstrates controllability for the classic inverted pendulum on a cart
 * - a canonical unstable system requiring feedback for stabilisation.
 * Analyses controllability for a range of physical parameters.
 *
 * L6: Inverted pendulum - canonical benchmark
 */

#include "mini-controllability.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    printf("=== Inverted Pendulum Controllability Analysis ===\n");
    printf("Canonical L6 system: MIT 6.302, Stanford ENGR207B, Caltech CDS 212\n\n");

    /* Scenario 1: Light cart, light pendulum */
    printf("Scenario 1: Light cart (M=0.5 kg), light bob (m=0.1 kg), l=0.3 m\n");
    {
        bool ctrl = false;
        ctrl_result_t res = ctrl_inverted_pendulum_check(0.5, 0.1, 0.3, 9.81, &ctrl);
        ctrl_result_print(res, "Light cart");
        printf("  Controllable: %s\n\n", ctrl ? "YES" : "NO");
    }

    /* Scenario 2: Heavy cart, light pendulum */
    printf("Scenario 2: Heavy cart (M=5.0 kg), light bob (m=0.1 kg), l=0.5 m\n");
    {
        bool ctrl = false;
        ctrl_result_t res = ctrl_inverted_pendulum_check(5.0, 0.1, 0.5, 9.81, &ctrl);
        ctrl_result_print(res, "Heavy cart");
        printf("  Controllable: %s\n\n", ctrl ? "YES" : "NO");
    }

    /* Scenario 3: Build full system and analyse */
    printf("Scenario 3: Detailed analysis (M=1.0, m=0.2, l=0.5, g=9.81)\n");
    {
        ctrl_system_t sys;
        memset(&sys, 0, sizeof(sys));
        if (ctrl_system_alloc(&sys, 4, 1, 0) != 0) {
            printf("  Memory error\n");
            return 1;
        }
        double M=1.0, m=0.2, l=0.5, g=9.81;
        sys.A[0*4+2] = 1.0;
        sys.A[1*4+3] = 1.0;
        sys.A[2*4+1] = m*g/M;
        sys.A[3*4+1] = (M+m)*g/(M*l);
        sys.B[2] = 1.0/M;
        sys.B[3] = 1.0/(M*l);

        printf("  A matrix (4x4):\n");
        for (int i = 0; i < 4; i++) {
            printf("    [");
            for (int j = 0; j < 4; j++) printf(" %8.4f", sys.A[i*4+j]);
            printf(" ]\n");
        }
        printf("  B matrix (4x1):\n");
        for (int i = 0; i < 4; i++) printf("    [ %8.4f ]\n", sys.B[i]);

        /* Rank test */
        ctrl_matrix_t ctrb;
        memset(&ctrb, 0, sizeof(ctrb));
        ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
        ctrl_result_print(res, "Kalman rank");
        printf("  Rank = %d/%d, Nullity = %d\n", ctrb.rank, 4, ctrb.nullity);

        /* Kalman decomposition */
        ctrl_decomp_t decomp;
        memset(&decomp, 0, sizeof(decomp));
        ctrl_result_t res2 = ctrl_kalman_decomposition(&sys, &decomp);
        ctrl_result_print(res2, "Kalman decomposition");
        printf("  Controllable subspace dim: %d\n", decomp.n_co);
        printf("  Uncontrollable subspace dim: %d\n", decomp.n_cbo);

        /* PBH eigenvalue test */
        ctrl_pbh_result_t pbh;
        memset(&pbh, 0, sizeof(pbh));
        ctrl_result_t res3 = ctrl_pbh_eigenvector_test(&sys, &pbh);
        ctrl_result_print(res3, "PBH eigenvector");
        if (res3 == CTRL_RESULT_NOT_CONTROLLABLE)
            printf("  Failing eigenvalue: %.4f + j%.4f\n",
                   pbh.failing_value_real, pbh.failing_value_imag);

        ctrl_matrix_free(&ctrb);
        ctrl_decomp_free(&decomp);
        ctrl_system_free(&sys);
    }

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
