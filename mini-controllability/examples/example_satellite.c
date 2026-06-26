/**
 * example_satellite.c - Satellite attitude controllability analysis (L7)
 *
 * Demonstrates controllability analysis for a 3-axis stabilised satellite
 * using reaction wheels.  This is an L7 application example covering
 * rigid-body attitude dynamics with gyroscopic coupling.
 *
 * L7: Satellite GNC - application level
 * Reference: NASA GNC design practices, Wie (2008)
 */

#include "mini-controllability.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    printf("=== Satellite Attitude Controllability Analysis ===\n");
    printf("L7 Application: Rigid-body satellite with 3-axis reaction wheels\n");
    printf("Reference: Wie (2008), MIT 6.241, Stanford ENGR207B\n\n");

    /* ISS-like inertia (approximate) */
    double Jx = 100e6;  /* kg*m^2 */
    double Jy = 40e6;
    double Jz = 80e6;

    printf("Satellite Parameters (ISS-like):\n");
    printf("  Jx = %.1e kg*m^2\n", Jx);
    printf("  Jy = %.1e kg*m^2\n", Jy);
    printf("  Jz = %.1e kg*m^2\n\n", Jz);

    /* Quick check */
    bool ctrl = false;
    ctrl_result_t res = ctrl_satellite_attitude_check(Jx, Jy, Jz, &ctrl);
    ctrl_result_print(res, "Satellite attitude");
    printf("  Controllable: %s\n\n", ctrl ? "YES" : "NO");

    /* Build detailed 6-state model */
    printf("Detailed 6-DOF Analysis (zero nominal spin):\n");
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, 6, 3, 0) == 0) {
        /* A = [0 I; 0 0] */
        for (int i = 0; i < 3; i++) sys.A[i*6 + i+3] = 1.0;
        /* Gyroscopic coupling at nominal angular rate omega0 */
        double w0 = 0.001;  /* rad/s (small spin for momentum bias) */
        if (w0 > 0) {
            /* A22 = [0, -(Jz-Jy)w0/Jx, 0; (Jz-Jx)w0/Jy, 0, 0; 0, 0, 0] */
            sys.A[3*6 + 4] = -(Jz-Jy)*w0/Jx;
            sys.A[4*6 + 3] = (Jz-Jx)*w0/Jy;
        }
        /* B = [0; diag(1/J)] */
        sys.B[3*3 + 0] = 1.0/Jx;
        sys.B[4*3 + 1] = 1.0/Jy;
        sys.B[5*3 + 2] = 1.0/Jz;

        printf("  A matrix (6x6) - first 3 rows show kinematics:\n");
        for (int i = 0; i < 6; i++) {
            printf("    [");
            for (int j = 0; j < 6; j++) printf(" %8.1e", sys.A[i*6+j]);
            printf(" ]\n");
        }

        /* Kalman rank test */
        ctrl_matrix_t ctrb;
        memset(&ctrb, 0, sizeof(ctrb));
        ctrl_result_t res2 = ctrl_rank_test(&sys, &ctrb);
        ctrl_result_print(res2, "Kalman rank (6-state)");
        printf("  Controllability matrix rank = %d/%d\n", ctrb.rank, 6);
        printf("  Nullity = %d (uncontrollable modes)\n\n", ctrb.nullity);

        /* Controllability indices */
        ctrl_indices_t indices;
        memset(&indices, 0, sizeof(indices));
        ctrl_result_t res3 = ctrl_controllability_indices(&sys, &indices);
        ctrl_result_print(res3, "Controllability indices");
        if (indices.indices) {
            printf("  Indices: mu = [%d, %d, %d]\n",
                   indices.indices[0], indices.indices[1], indices.indices[2]);
            printf("  Sum(mu_i) = %d, Max index = %d\n",
                   indices.sum_indices, indices.max_index);
        }

        /* PBH test */
        printf("\n  PBH Rank Test:\n");
        ctrl_pbh_result_t pbh;
        memset(&pbh, 0, sizeof(pbh));
        ctrl_result_t res4 = ctrl_pbh_rank_test(&sys, &pbh);
        ctrl_result_print(res4, "PBH rank");
        if (res4 == CTRL_RESULT_NOT_CONTROLLABLE)
            printf("  Failing at eigenvalue: %.4f + j%.4f\n",
                   pbh.failing_value_real, pbh.failing_value_imag);

        ctrl_matrix_free(&ctrb);
        ctrl_indices_free(&indices);
        ctrl_system_free(&sys);
    }

    /* Compare with quadrotor */
    printf("\n=== Bonus: Quadrotor Hover Controllability ===\n");
    {
        bool qc = false;
        ctrl_result_t qr = ctrl_quadrotor_hover_check(1.0, 0.01, 0.01, 0.02, 0.25, &qc);
        ctrl_result_print(qr, "Quadrotor hover");
        printf("  Controllable (despite underactuation): %s\n", qc ? "YES" : "NO");
    }

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
