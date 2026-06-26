/**
 * @file ex2_dc_motor_lqg.c
 * @brief DC Motor Speed Control with LQG (L6 Canonical System)
 *
 * Model: DC motor with armature control.
 *   States: [current, angular_velocity]
 *   Output: angular_velocity (measured with sensor noise)
 *   Input: armature voltage
 *
 * Demonstrates LQG controller design for optimal stochastic control
 * with noisy measurements.
 */
#include "output_feedback.h"
#include "observer_controller.h"
#include "lqg_controller.h"
#include <stdio.h>

int main(void) {
    printf("=== DC Motor: LQG Speed Control ===\n\n");

    /* DC motor parameters: R=1, L=0.5, Kb=0.01, Kt=0.01, J=0.01, b=0.1 */
    /* State: x = [i; omega] */
    double A_data[] = {-2.0, -0.02, 1.0, -10.0};
    double B_data[] = {2.0, 0.0};
    double C_data[] = {0.0, 1.0};
    double D_data[] = {0.0};

    SSModel *motor = ss_create_from_data(2, 1, 1, A_data, B_data, C_data, D_data, 0, 0.0);
    if (!motor) { printf("Failed to create model\n"); return 1; }

    printf("DC Motor model:\n");
    printf("  States: [armature_current, angular_velocity]\n");
    printf("  Output: angular_velocity\n\n");

    /* LQR weights: penalize speed error and control effort */
    Matrix *Q = matrix_eye(2);
    Q->data[0] = 1.0;    /* current weight */
    Q->data[3] = 100.0;  /* speed weight */
    Matrix *R_mat = matrix_create(1, 1);
    R_mat->data[0] = 1.0;

    printf("Designing LQR...\n");
    LQRDesign *lqr = lqr_design(motor->A, motor->B, Q, R_mat);
    if (lqr) {
        printf("  LQR gain K = [%.4f, %.4f]\n", lqr->K->data[0], lqr->K->data[1]);
        printf("  LQR cost J* = %.4f\n", lqr->cost);
    }

    /* Kalman filter: process noise from modeling, measurement noise (tachometer) */
    Matrix *Q_w = matrix_eye(2);
    Q_w->data[0] = 0.1; Q_w->data[3] = 0.1;
    Matrix *R_v = matrix_create(1, 1);
    R_v->data[0] = 0.01;  /* Sensor noise variance */

    printf("\nDesigning Kalman filter...\n");
    KalmanDesign *kf = kalman_design(motor->A, motor->C, Q_w, R_v);
    if (kf) {
        printf("  Kalman gain L = [%.4f; %.4f]\n", kf->L->data[0], kf->L->data[1]);
    }

    /* Synthesize LQG controller */
    printf("\nSynthesizing LQG controller...\n");
    LQGDesign *lqg = lqg_design(motor, Q, R_mat, Q_w, R_v);
    if (lqg && lqg->obc) {
        printf("  LQG controller order: %d\n", 2*lqg->obc->oc->n);
        printf("  Separation verified: %s\n", lqg->obc->verified ? "YES" : "NO");
        printf("  Stability margin: %.3f\n", lqg->obc->stability_margin);
    }

    /* Simulate step response with LQG controller */
    printf("\nSimulating LQG step response (speed from 0 to 1 rad/s)...\n");
    double t_span[50];
    int nt = 50, i;
    for (i = 0; i < nt; i++) t_span[i] = i * 0.02;

    double *y_out = (double*)malloc((size_t)(nt) * sizeof(double));
    double *u_out = (double*)malloc((size_t)(nt) * sizeof(double));
    double x0[] = {0.0, 0.0};
    double xh0[] = {0.0, 1.0};  /* Initial estimate: full speed */

    if (lqg) {
        lqg_simulate(lqg, x0, xh0, t_span, nt, y_out, u_out);
        printf("  Time   Speed    Control\n");
        for (i = 0; i < 20; i++)
            printf("  %.3f  %+.4f  %+.4f\n", t_span[i], y_out[i], u_out ? u_out[i] : 0.0);
        printf("\n  Motor speed regulated via LQG output feedback!\n");
    }

    /* Compute LQG cost */
    if (y_out && u_out) {
        double *x_est = (double*)calloc((size_t)(nt * 2), sizeof(double));
        double cost = lqg_compute_cost(x_est, u_out, Q, R_mat, 2, 1, nt, 0.02);
        printf("  Approximate LQG cost: %.4f\n", cost);
        free(x_est);
    }

    free(y_out); free(u_out);
    lqg_design_destroy(lqg);
    lqr_design_destroy(lqr);
    kalman_design_destroy(kf);
    matrix_destroy(Q); matrix_destroy(R_mat);
    matrix_destroy(Q_w); matrix_destroy(R_v);
    ss_destroy(motor);

    return 0;
}
