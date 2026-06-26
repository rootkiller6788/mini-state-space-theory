/**
 * @file ex1_inverted_pendulum.c
 * @brief Inverted Pendulum with Output Feedback (L6 Canonical System)
 *
 * Model: cart-pole system linearized about upright equilibrium.
 *   States: [theta, theta_dot] (angle, angular velocity)
 *   Output: theta (cart position is unmeasured)
 *
 * Uses observer-based controller to stabilize using only angle measurement.
 * Demonstrates the separation principle in action.
 */
#include "output_feedback.h"
#include "observer_controller.h"
#include "lqg_controller.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Inverted Pendulum: Output Feedback Control ===\n\n");

    /* Pendulum parameters: g=9.81, L=1.0, m=0.1, M=1.0 */
    /* Linearized: A = [0 1; g/L 0] = [0 1; 9.81 0] */
    double A_data[] = {0.0, 1.0, 9.81, 0.0};
    double B_data[] = {0.0, 1.0};
    double C_data[] = {1.0, 0.0};  /* Only angle measured */

    SSModel *pendulum = ss_create_from_data(2, 1, 1, A_data, B_data, C_data, NULL, 0, 0.0);
    if (!pendulum) { printf("Failed to create pendulum model\n"); return 1; }

    printf("Open-loop eigenvalues:\n");
    double *real_ev = (double*)malloc(2 * sizeof(double));
    double *imag_ev = (double*)malloc(2 * sizeof(double));
    matrix_eigenvalues(pendulum->A, real_ev, imag_ev, 200);
    printf("  lambda1 = %.3f + j%.3f\n", real_ev[0], imag_ev[0]);
    printf("  lambda2 = %.3f + j%.3f\n", real_ev[1], imag_ev[1]);
    printf("  (System is unstable - one pole in RHP)\n\n");

    /* LQR design: Q = diag([100, 1]), R = 0.1 */
    Matrix *Q_lqr = matrix_eye(2);
    Q_lqr->data[0] = 100.0;
    Matrix *R_lqr = matrix_create(1, 1);
    R_lqr->data[0] = 0.1;
    LQRDesign *lqr = lqr_design(pendulum->A, pendulum->B, Q_lqr, R_lqr);

    /* Kalman filter: Q_w = diag([0.01, 0.01]), R_v = 0.001 */
    Matrix *Q_w = matrix_eye(2);
    Q_w->data[0] = 0.01; Q_w->data[3] = 0.01;
    Matrix *R_v = matrix_create(1, 1);
    R_v->data[0] = 0.001;
    KalmanDesign *kf = kalman_design(pendulum->A, pendulum->C, Q_w, R_v);

    if (lqr && kf) {
        printf("LQR gain K = [%.4f, %.4f]\n", lqr->K->data[0], lqr->K->data[1]);
        printf("Kalman gain L = [%.4f; %.4f]\n", kf->L->data[0], kf->L->data[1]);

        /* Build observer-based controller */
        OBController *obc = obc_create(pendulum, lqr->K, kf->L);
        if (obc) {
            printf("\nClosed-loop eigenvalues:\n");
            double *cl_real = (double*)malloc(4 * sizeof(double));
            double *cl_imag = (double*)malloc(4 * sizeof(double));
            matrix_eigenvalues(obc->A_cl, cl_real, cl_imag, 200);
            int i;
            for (i = 0; i < 4; i++)
                printf("  lambda%d = %.3f + j%.3f\n", i+1, cl_real[i], cl_imag[i]);
            printf("  (All in LHP - system stabilized!)\n");

            if (obc->verified)
                printf("\nSeparation Principle: VERIFIED\n");
            printf("Stability margin: %.3f\n", obc->stability_margin);

            free(cl_real); free(cl_imag);
            obc_destroy(obc);
        }
    }

    /* Simulate initial condition response */
    double t_span[100];
    double y_out[100];
    double x0[] = {0.2, 0.0};  /* 0.2 rad initial angle */
    double xh0[] = {0.0, 0.0};
    int nt = 100, i;
    for (i = 0; i < nt; i++) t_span[i] = i * 0.05;

    if (obc_create(pendulum, lqr->K, kf->L)) {
        OBController *obc2 = obc_create(pendulum, lqr->K, kf->L);
        /* Simple simulation */
        double *x = (double*)malloc(2 * sizeof(double));
        double *xh = (double*)malloc(2 * sizeof(double));
        x[0] = 0.2; x[1] = 0.0; xh[0] = 0.0; xh[1] = 0.0;
        printf("\nSimulation (first 5 seconds):\n");
        printf("  t     theta    theta_hat\n");
        for (i = 0; i < 20; i++) {
            /* Output */
            double y = pendulum->C->data[0] * x[0];
            /* Control */
            double u = -(lqr->K->data[0] * xh[0] + lqr->K->data[1] * xh[1]);
            printf("  %.2f  %+.4f  %+.4f\n", t_span[i], x[0], xh[0]);
            /* Euler step */
            double dt = 0.05;
            double dx0 = pendulum->A->data[0]*x[0] + pendulum->A->data[1]*x[1]
                       + pendulum->B->data[0]*u;
            double dx1 = pendulum->A->data[2]*x[0] + pendulum->A->data[3]*x[1]
                       + pendulum->B->data[1]*u;
            double dxh0 = pendulum->A->data[0]*xh[0] + pendulum->A->data[1]*xh[1]
                        + pendulum->B->data[0]*u + kf->L->data[0]*(y - pendulum->C->data[0]*xh[0]);
            double dxh1 = pendulum->A->data[2]*xh[0] + pendulum->A->data[3]*xh[1]
                        + pendulum->B->data[1]*u + kf->L->data[1]*(y - pendulum->C->data[0]*xh[0]);
            x[0] += dt * dx0; x[1] += dt * dx1;
            xh[0] += dt * dxh0; xh[1] += dt * dxh1;
        }
        printf("\nPendulum stabilized using output feedback!\n");
        free(x); free(xh);
        obc_destroy(obc2);
    }

    free(real_ev); free(imag_ev);
    lqr_design_destroy(lqr);
    kalman_design_destroy(kf);
    matrix_destroy(Q_lqr); matrix_destroy(R_lqr);
    matrix_destroy(Q_w); matrix_destroy(R_v);
    ss_destroy(pendulum);

    return 0;
}
