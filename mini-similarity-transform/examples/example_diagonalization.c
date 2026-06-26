/**
 * example_diagonalization.c
 * L6: Modal Decomposition of a DC Motor System
 *
 * Demonstrates similarity transform to diagonalize a DC motor state-space model.
 * The decoupled system has independent speed and current dynamics.
 *
 * DC motor model (simplified):
 *   d/dt [i_a; omega] = [-R/L   -K_e/L;  K_t/J   -B/J] [i_a; omega] + [1/L; 0] V
 *   y = [0  1] [i_a; omega]  (measure speed)
 *
 * Course mapping:
 *   MIT 6.302 — Motor control state-space modeling
 *   Berkeley ME132 — Electromechanical dynamics
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "similarity_transform.h"
#include "modal_decomposition.h"

int main(void) {
    printf("\n========================================\n");
    printf("  DC Motor Diagonalization Example\n");
    printf("========================================\n\n");

    /* Motor parameters */
    double R = 1.0, L = 0.5, K_e = 0.1;
    double K_t = 0.1, J = 0.01, B = 0.01;

    /* Create state-space model */
    SSModel *motor = ss_model_create(2, 1, 1);
    if (!motor) { printf("Memory error\n"); return 1; }

    /* A = [-R/L, -K_e/L; K_t/J, -B/J] */
    motor->A.data[0][0] = -R/L;   motor->A.data[0][1] = -K_e/L;
    motor->A.data[1][0] =  K_t/J; motor->A.data[1][1] = -B/J;

    /* B = [1/L; 0] */
    motor->B.data[0][0] = 1.0/L;
    motor->B.data[1][0] = 0.0;

    /* C = [0, 1] (measure speed) */
    motor->C.data[0][0] = 0.0;
    motor->C.data[0][1] = 1.0;

    printf("Original DC Motor Model:\n");
    ss_model_print(motor);

    /* Compute eigen decomposition */
    ModalDecomposition *md = modal_decompose(&motor->A, 100, 1e-10);
    if (!md) { printf("Eigen decomposition failed\n"); ss_model_destroy(motor); return 1; }

    printf("\nEigenvalues (modes):\n");
    modal_frequency_damping(md);

    /* Transform to modal coordinates */
    SSModel *modal_motor = modal_decoupled_system(md, motor);
    if (!modal_motor) { printf("Transform failed\n"); modal_decomposition_destroy(md); ss_model_destroy(motor); return 1; }

    printf("\nDecoupled (modal) system:\n");
    ss_model_print(modal_motor);

    printf("\nIn modal coordinates, each eigenvalue represents an independent\n");
    printf("first-order subsystem. The transformation matrix V maps between\n");
    printf("physical coordinates (current, speed) and modal coordinates.\n");

    /* Check stability */
    if (modal_is_asymptotically_stable(md)) {
        printf("\nMotor is ASYMPTOTICALLY STABLE (all poles in LHP).\n");
    }
    printf("Dominant time constant: %.4f seconds\n",
           modal_dominant_time_constant(md));

    /* Cleanup */
    ss_model_destroy(modal_motor);
    modal_decomposition_destroy(md);
    ss_model_destroy(motor);

    printf("\n========================================\n");
    printf("  Example complete.\n");
    printf("========================================\n\n");
    return 0;
}
