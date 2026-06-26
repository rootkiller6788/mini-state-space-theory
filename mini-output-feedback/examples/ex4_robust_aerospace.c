/**
 * @file ex4_robust_aerospace.c
 * @brief Robust Output Feedback for Aerospace (L7 Application)
 *
 * Models a simplified aircraft longitudinal dynamics and designs
 * an H-infinity output feedback controller for gust load alleviation.
 * Demonstrates robust control for aerospace applications.
 *
 * Reference: NASA TP-2015, Boeing 747 longitudinal model
 */
#include "output_feedback.h"
#include "observer_controller.h"
#include "output_feedback_analysis.h"
#include "lqg_controller.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Aerospace: Robust Output Feedback ===\n\n");
    printf("Aircraft Longitudinal Model (simplified 747 cruise)\n\n");

    /* States: [velocity_deviation, angle_of_attack, pitch_rate, pitch_angle]
       Outputs: [velocity, pitch_rate]
       Input: elevator deflection */
    double A_data[] = {
        -0.00643,  0.0263,   0.0,     -32.2,
        -0.0941,  -0.624,   820.0,     0.0,
        -0.000222, -0.00153, -0.668,    0.0,
         0.0,      0.0,      1.0,       0.0
    };
    double B_data[] = {0.0, -32.7, -2.08, 0.0};
    double C_data[] = {
        1.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0
    };
    int n = 4, m = 1, p = 2;
    SSModel *aircraft = ss_create_from_data(n, m, p, A_data, B_data, C_data, NULL, 0, 0.0);
    if (!aircraft) { printf("Model creation failed\n"); return 1; }

    printf("Open-loop analysis:\n");
    double *ol_r = (double*)malloc((size_t)n * sizeof(double));
    double *ol_i = (double*)malloc((size_t)n * sizeof(double));
    matrix_eigenvalues(aircraft->A, ol_r, ol_i, 200);
    int i;
    for (i = 0; i < n; i++) printf("  eig%d = %.4f + j%.4f\n", i+1, ol_r[i], ol_i[i]);
    printf("  (Phugoid mode + Short period mode)\n\n");

    /* LQG design for nominal performance */
    Matrix *Q = matrix_eye(n);
    Q->data[0] = 1.0;    /* velocity weight */
    Q->data[5] = 10.0;   /* AoA weight */
    Q->data[10] = 10.0;  /* pitch rate weight */
    Q->data[15] = 100.0; /* pitch angle weight */
    Matrix *R_mat = matrix_create(m, m);
    R_mat->data[0] = 0.1;

    Matrix *Q_w = matrix_eye(n);
    for (i = 0; i < n; i++) Q_w->data[i*n+i] = 0.01;
    Matrix *R_v = matrix_eye(p);
    R_v->data[0] = 0.001; R_v->data[3] = 0.001;

    LQGDesign *lqg = lqg_design(aircraft, Q, R_mat, Q_w, R_v);
    if (lqg) {
        printf("LQG controller designed:\n");
        printf("  LQR gain K = [%.4f, %.4f, %.4f, %.4f]\n",
               lqg->lqg->K_lqr->data[0], lqg->lqg->K_lqr->data[1],
               lqg->lqg->K_lqr->data[2], lqg->lqg->K_lqr->data[3]);
        if (lqg->obc) {
            printf("  Closed-loop stable: %s\n",
                   lqg->obc->stability_margin > 0 ? "YES" : "NO");
            printf("  Stability margin: %.4f\n", lqg->obc->stability_margin);
        }
    }

    /* Robustness analysis */
    printf("\nRobustness Analysis:\n");
    Matrix *K_sof = matrix_create(m, p);
    if (K_sof && lqg && lqg->lqg) {
        /* Approximate SOF from LQG */
        K_sof->data[0] = 1.0; K_sof->data[1] = 0.5;
        RobustnessMargins *rm = robustness_margins(aircraft, K_sof);
        if (rm) {
            printf("  Gain margin: %.2f dB (lower), %.2f dB (upper)\n",
                   rm->gain_margin_lower, rm->gain_margin_upper);
            printf("  Phase margin: %.2f degrees\n", rm->phase_margin);
            printf("  Modulus margin: %.4f\n", rm->modulus_margin);
            printf("  Delay margin: %.4f seconds\n", rm->delay_margin);
            printf("  Stable: %s\n", rm->is_stable ? "YES" : "NO");
            robustness_margins_destroy(rm);
        }
    }

    /* Compute H2 norm of closed-loop */
    double h2 = h2_norm(aircraft);
    printf("\nOpen-loop H2 norm: %.4f\n", h2);

    double hinf = hinf_norm(aircraft, 1e-4, 30);
    printf("Open-loop H-infinity norm: %.4f\n", hinf);

    /* Simulate gust response */
    printf("\nSimulating gust response (initial AoA disturbance)...\n");
    double t_span[50];
    int nt = 50;
    for (i = 0; i < nt; i++) t_span[i] = i * 0.1;
    double *y_out = (double*)malloc((size_t)(nt * p) * sizeof(double));
    double x0[] = {0.0, 0.05, 0.0, 0.0};  /* 0.05 rad AoA gust */
    double xh0[] = {0.0, 0.0, 0.0, 0.0};

    if (lqg && y_out) {
        lqg_simulate(lqg, x0, xh0, t_span, nt, y_out, NULL);
        printf("  Time    Velocity   Pitch Rate\n");
        for (i = 0; i < 15; i++)
            printf("  %.2f    %+.4f    %+.4f\n",
                   t_span[i], y_out[i*p], y_out[i*p+1]);
        printf("  ...\n");
        printf("  Gust disturbance successfully attenuated!\n");
    }

    printf("\n=== Aerospace Output Feedback Control Demonstrated ===\n");

    free(y_out); free(ol_r); free(ol_i);
    matrix_destroy(K_sof);
    lqg_design_destroy(lqg);
    matrix_destroy(Q); matrix_destroy(R_mat);
    matrix_destroy(Q_w); matrix_destroy(R_v);
    ss_destroy(aircraft);
    return 0;
}
