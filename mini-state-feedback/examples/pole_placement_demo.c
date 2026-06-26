/**
 * @file pole_placement_demo.c
 * @brief Example: Pole Placement for Inverted Pendulum Stabilization
 *
 * Demonstrates Ackermann pole placement on an inverted pendulum model.
 *
 * State: x = [θ, θ_dot] (angle, angular velocity)
 * Linearized model (upright equilibrium):
 *   A = [0    1]
 *       [g/l  0]
 *   b = [0; 1/ml²]
 *
 * Physical parameters: m=0.1 kg, l=0.5 m, g=9.81 m/s²
 * Open-loop: marginally stable (eigenvalues at ±√(g/l) = ±4.43)
 * Design: place poles at -3, -4 for stable closed-loop.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "pole_placement.h"
#include "state_feedback.h"

int main(void)
{
    printf("=== Pole Placement Demo: Inverted Pendulum ===\n\n");

    /* System parameters */
    double m = 0.1, l = 0.5, g = 9.81;
    double J = m * l * l; /* moment of inertia */

    /* State-space model (2nd order) */
    int n = 2;
    double A[4] = {0, 1, g/l, 0};
    double b[2] = {0, 1.0/J};

    printf("Open-loop system:\n");
    printf("  A = [%.4f %.4f; %.4f %.4f]\n", A[0], A[1], A[2], A[3]);
    printf("  b = [%.4f; %.4f]\n", b[0], b[1]);

    /* Open-loop eigenvalues */
    double ol_ev_r[2], ol_ev_i[2];
    compute_eigenvalues(A, n, ol_ev_r, ol_ev_i);
    printf("  Open-loop poles: %.3f ± %.3fj\n",
           ol_ev_r[0], fabs(ol_ev_i[0]));
    printf("  → Marginally stable (pendulum needs feedback!)\n\n");

    /* Desired closed-loop poles */
    double des_re[2] = {-3.0, -4.0};
    double des_im[2] = {0.0, 0.0};
    desired_poles_t *dp = desired_poles_from_list(des_re, des_im, n);

    printf("Desired closed-loop poles:\n");
    desired_poles_print(dp);

    /* Compute feedback gain via Ackermann */
    double K[2] = {0, 0};
    int ret = ackermann_siso(A, b, dp, K, n);

    if (ret == 0) {
        printf("Ackermann gain: K = [%.4f, %.4f]\n", K[0], K[1]);

        /* Verify closed-loop eigenvalues */
        double cl_ev_r[2], cl_ev_i[2];
        sf_eigenvalues(A, b, K, cl_ev_r, cl_ev_i, n);
        printf("Closed-loop poles: %.3f, %.3f\n",
               cl_ev_r[0], cl_ev_r[1]);

        /* Physical interpretation */
        printf("\nPhysical interpretation:\n");
        printf("  u = -Kx = -%.2f * θ - %.2f * θ_dot\n", K[0], K[1]);
        printf("  This applies a restoring torque proportional to\n");
        printf("  angular displacement and velocity.\n");

        /* Control effort for 10-degree initial tilt */
        double theta0 = 10.0 * M_PI / 180.0;
        double u_init = -(K[0] * theta0);
        printf("  For θ(0)=10°, u(0) = %.3f N·m\n", u_init);

    } else {
        printf("ERROR: Pole placement failed (check controllability).\n");
    }

    desired_poles_free(dp);
    printf("\n=== Demo Complete ===\n");
    return 0;
}
