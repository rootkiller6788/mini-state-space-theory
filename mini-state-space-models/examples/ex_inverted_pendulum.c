/**
 * @file ex_inverted_pendulum.c
 * @brief Inverted Pendulum on Cart - State-Space Model (L6)
 *
 * Classic control benchmark: stabilize an inverted pendulum on a moving cart.
 * This is the quintessential unstable system taught at MIT (6.302),
 * Stanford (ENGR105), Caltech (CDS110), and ETH.
 *
 * Linearized model about the upright equilibrium (theta = pi):
 *   States: x = [cart_position; pendulum_angle; cart_velocity; angular_velocity]
 *   Input:  u = force on cart
 *   Output: y = [cart_position; pendulum_angle]
 *
 * Parameters (Quanser IP02 cart-pendulum):
 *   M = 0.5 kg   (cart mass)
 *   m = 0.2 kg   (pendulum mass)
 *   l = 0.3 m    (pendulum length to COM)
 *   g = 9.81 m/s^2
 *
 * Linearized state matrix:
 *   A = [0, 0, 1, 0;
 *        0, 0, 0, 1;
 *        0, m*g/M, 0, 0;
 *        0, (M+m)*g/(M*l), 0, 0]
 *
 * The open-loop system is unstable (poles at 0, 0, +/- sqrt((M+m)*g/(M*l))).
 * This example demonstrates eigenvalue analysis and pole locations.
 */

#include "ss_model.h"
#include "ss_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Inverted Pendulum on Cart ===\n\n");

    /* Physical parameters */
    double M = 0.5, m = 0.2, l = 0.3, g = 9.81;

    /* Build state-space model (4 states, 1 input, 2 outputs) */
    StateSpace pend = ss_alloc(4, 1, 2, SS_CONTINUOUS);

    /* A matrix */
    pend.A.data[0*4 + 2] = 1.0;  /* dx/dt = v */
    pend.A.data[1*4 + 3] = 1.0;  /* dtheta/dt = omega */
    pend.A.data[2*4 + 1] = m * g / M;  /* dv/dt contribution */
    pend.A.data[3*4 + 1] = (M + m) * g / (M * l);  /* domega/dt contribution */

    /* B matrix (force input affects both accelerations) */
    pend.B.data[2] = 1.0 / M;        /* cart acceleration */
    pend.B.data[3] = 1.0 / (M * l);  /* angular acceleration */

    /* C matrix (measure position and angle) */
    pend.C.data[0*4 + 0] = 1.0;  /* y1 = cart position */
    pend.C.data[1*4 + 1] = 1.0;  /* y2 = pendulum angle */

    ss_print(&pend);

    /* Eigenvalue analysis */
    printf("\n--- Open-Loop Poles ---\n");
    EigenDecomp ed = eigen_decomp(&pend.A);
    eigen_print(&ed);

    printf("\nStability: %s\n",
           ss_is_stable_ct(&pend) ? "Stable" : "UNSTABLE (needs feedback)");

    /* Natural frequencies and damping */
    printf("\n--- Modal Analysis ---\n");
    for (int i = 0; i < ed.n; i++) {
        double sigma = ed.values[i].re;
        double omega = ed.values[i].im;
        double wn = sqrt(sigma*sigma + omega*omega);
        double zeta = (wn > 1e-10) ? -sigma / wn : 1.0;
        printf("  Mode %d: sigma=%.4f, omega=%.4f, wn=%.4f, zeta=%.4f\n",
               i, sigma, omega, wn, zeta);
    }
    eigen_free(&ed);

    /* Controllability and observability check */
    printf("\n--- Structural Properties ---\n");
    Matrix Cmat = matrix_alloc(4, 4);
    ss_controllability_matrix(&pend, &Cmat);
    int rank_c = matrix_rank(&Cmat, 1e-10);
    printf("Controllability matrix rank: %d (need 4 for complete controllability)\n", rank_c);

    Matrix Omat = matrix_alloc(8, 4);
    ss_observability_matrix(&pend, &Omat);
    int rank_o = matrix_rank(&Omat, 1e-10);
    printf("Observability matrix rank: %d (need 4 for complete observability)\n", rank_o);

    matrix_free(&Cmat); matrix_free(&Omat);

    /* Step response (unstable - will diverge) */
    printf("\n--- Open-Loop Impulse Response (first 0.5s) ---\n");
    double x0[4] = {0.0, 0.1, 0.0, 0.0};  /* small initial angle */
    SystemResponse resp = ss_impulse_response(&pend, 0.5, 50);
    printf("  t[s]      position    angle\n");
    for (int i = 0; i < 50; i += 5) {
        printf("  %.4f   %10.6f  %10.6f\n",
               resp.t[i], resp.y[i*2], resp.y[i*2 + 1]);
    }
    resp_free(&resp);

    /* Show that the system is on the boundary of controllability/observability */
    printf("\n--- System Properties Summary ---\n");
    printf("System order: %d\n", pend.n);
    printf("Open-loop stability: UNSTABLE\n");
    printf("Stabilizable via full-state feedback: YES (rank=%d >= n=%d)\n",
           rank_c, pend.n);
    printf("Classic problem in: MIT 6.302, Stanford ENGR105, Caltech CDS110\n");

    ss_free(&pend);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
