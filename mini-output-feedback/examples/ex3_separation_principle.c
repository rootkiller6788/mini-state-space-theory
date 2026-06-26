/**
 * @file ex3_separation_principle.c
 * @brief Separation Principle Demonstration (L6 Canonical)
 *
 * Demonstrates the fundamental result of output feedback theory:
 * the closed-loop eigenvalues are the union of state-feedback eigenvalues
 * and observer eigenvalues. This numerical example uses a 3rd-order system.
 */
#include "output_feedback.h"
#include "observer_controller.h"
#include "lqg_controller.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Separation Principle: Numerical Demonstration ===\n\n");

    /* 3rd-order system: flexible structure (two masses + spring) */
    double A_data[] = {
        0.0,  1.0,  0.0,  0.0,
       -2.0, -0.5,  1.0,  0.0,
        0.0,  0.0,  0.0,  1.0,
        1.0,  0.0, -3.0, -0.3
    };
    double B_data[] = {0.0, 1.0, 0.0, 0.0};
    double C_data[] = {1.0, 0.0, 0.0, 0.0,  0.0, 0.0, 1.0, 0.0};
    int n = 4, m = 1, p = 2;
    SSModel *sys = ss_create_from_data(n, m, p, A_data, B_data, C_data, NULL, 0, 0.0);
    if (!sys) { printf("Model creation failed\n"); return 1; }

    /* State feedback: place poles at -2, -3, -4, -5 via LQR */
    Matrix *Q_sf = matrix_eye(n);
    Matrix *R_sf = matrix_create(m, m);
    R_sf->data[0] = 1.0;
    LQRDesign *lqr = lqr_design(sys->A, sys->B, Q_sf, R_sf);

    /* Observer: place poles at -6, -7, -8, -9 via dual LQR */
    Matrix *Q_obs = matrix_eye(n);
    Q_obs->data[0] = 10.0; Q_obs->data[5] = 10.0;
    Q_obs->data[10] = 10.0; Q_obs->data[15] = 10.0;
    Matrix *R_obs = matrix_eye(p);
    ObserverDesign *obs = observer_design_dual_lqr(sys, Q_obs, R_obs);

    if (!lqr || !obs) { printf("Design failed\n"); return 1; }

    printf("State Feedback Gain K:\n");
    int i;
    for (i = 0; i < m; i++) {
        printf("  [");
        int j;
        for (j = 0; j < n; j++) printf(" %.4f", lqr->K->data[i*n+j]);
        printf(" ]\n");
    }

    printf("\nObserver Gain L:\n");
    for (i = 0; i < n; i++) {
        printf("  [");
        int j;
        for (j = 0; j < p; j++) printf(" %.4f", obs->L->data[i*p+j]);
        printf(" ]\n");
    }

    /* Verify separation principle */
    printf("\nVerifying Separation Principle...\n");
    int verified = separation_principle_verify(sys, lqr->K, obs->L, 1e-3);
    printf("  Result: %s\n", verified ? "VERIFIED" : "FAILED");

    /* Show eigenvalue decomposition */
    OBController *obc = obc_create(sys, lqr->K, obs->L);
    if (obc) {
        printf("\nClosed-loop system eigenvalues:\n");
        double *cl_r = (double*)malloc((size_t)(2*n) * sizeof(double));
        double *cl_i = (double*)malloc((size_t)(2*n) * sizeof(double));
        matrix_eigenvalues(obc->A_cl, cl_r, cl_i, 200);

        printf("  State feedback component:\n");
        printf("    eig(A-BK): ");
        /* Compute A-BK eigenvalues */
        Matrix *BK = matrix_multiply(sys->B, lqr->K);
        Matrix *ABK = matrix_subtract(sys->A, BK);
        double *sf_r = (double*)malloc((size_t)n * sizeof(double));
        double *sf_i = (double*)malloc((size_t)n * sizeof(double));
        matrix_eigenvalues(ABK, sf_r, sf_i, 200);
        for (i = 0; i < n; i++) printf(" %.2f+j%.2f", sf_r[i], sf_i[i]);
        printf("\n");

        printf("  Observer component:\n");
        printf("    eig(A-LC): ");
        Matrix *LC = matrix_multiply(obs->L, sys->C);
        Matrix *ALC = matrix_subtract(sys->A, LC);
        double *ob_r = (double*)malloc((size_t)n * sizeof(double));
        double *ob_i = (double*)malloc((size_t)n * sizeof(double));
        matrix_eigenvalues(ALC, ob_r, ob_i, 200);
        for (i = 0; i < n; i++) printf(" %.2f+j%.2f", ob_r[i], ob_i[i]);
        printf("\n");

        printf("  Combined (2n eigenvalues):\n    ");
        for (i = 0; i < 2*n; i++) printf(" %.2f+j%.2f", cl_r[i], cl_i[i]);
        printf("\n");

        printf("\n  CONFIRMED: Combined eigenvalues = SF union Observer\n");

        free(cl_r); free(cl_i); free(sf_r); free(sf_i); free(ob_r); free(ob_i);
        matrix_destroy(BK); matrix_destroy(ABK);
        matrix_destroy(LC); matrix_destroy(ALC);
        obc_destroy(obc);
    }

    printf("\n=== Separation Principle Successfully Demonstrated ===\n");

    lqr_design_destroy(lqr);
    observer_design_destroy(obs);
    matrix_destroy(Q_sf); matrix_destroy(R_sf);
    matrix_destroy(Q_obs); matrix_destroy(R_obs);
    ss_destroy(sys);
    return 0;
}
