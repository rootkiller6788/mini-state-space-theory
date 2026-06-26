/**
 * @file deadbeat_demo.c
 * @brief Example: Deadbeat Control for Digital Positioning System
 *
 * Demonstrates deadbeat state feedback: placing all closed-loop
 * eigenvalues at z=0 for finite-time (n-step) settling.
 *
 * Discrete double integrator (position control with sampling):
 *   x(k+1) = [1 T; 0 1] x(k) + [T²/2; T] u(k)
 *   where T = sampling period
 *
 * Deadbeat property: x(n) = 0 for any x(0)
 * (after n=2 steps for 2nd-order system)
 *
 * Reference: Franklin, Powell, Workman, "Digital Control of
 *   Dynamic Systems", Ch. 6.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "deadbeat.h"
#include "state_feedback.h"

int main(void)
{
    printf("=== Deadbeat Control Demo: Digital Positioner ===\n\n");

    double T = 0.1; /* sampling period (s) */
    int n = 2, m_i = 1;

    /* Discrete double integrator */
    double A[4] = {
        1.0, T,
        0.0, 1.0
    };
    double B[2] = {
        T*T/2.0,
        T
    };

    printf("Discrete double integrator (T=%.2f):\n", T);
    printf("  A = [%.2f %.2f; %.2f %.2f]\n", A[0], A[1], A[2], A[3]);
    printf("  B = [%.4f; %.2f]\n", B[0], B[1]);

    /* Open-loop eigenvalues (both at 1.0 — marginally stable) */
    printf("  Open-loop poles: z = 1.0, 1.0 (double integrator)\n\n");

    /* Compute deadbeat gain */
    double K[2] = {0, 0};
    int ret = deadbeat_siso(A, B, K, n);

    if (ret == 0) {
        printf("Deadbeat gain: K = [%.4f, %.4f]\n", K[0], K[1]);

        /* Form closed-loop matrix */
        double A_cl[4];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                A_cl[i*n+j] = A[i*n+j] - B[i] * K[j];
            }
        }

        printf("Closed-loop matrix A-BK:\n");
        printf("  [%.6f %.6f]\n", A_cl[0], A_cl[1]);
        printf("  [%.6f %.6f]\n", A_cl[2], A_cl[3]);

        /* Verify (A_cl)^2 ≈ 0 */
        double max_err = deadbeat_verify(A_cl, n);
        printf("Max |(A-BK)^n| = %.2e (should be ~0)\n\n", max_err);

        /* Simulate with initial condition */
        printf("Simulation: x(0) = [1.0, 2.0], r = 0\n");
        int nsteps = 8;
        double x_traj[16]; /* 2 states × 8 steps */
        double u_traj[8];  /* 1 input × 8 steps */
        double x0[2] = {1.0, 2.0};

        deadbeat_simulate(A_cl, B, K, x0, 0.0, nsteps,
                          x_traj, u_traj, n, m_i);

        printf("Step |  x1(pos)  |  x2(vel)  |  u(force)\n");
        printf("-----|-----------|-----------|-----------\n");
        for (int k = 0; k < nsteps; k++) {
            printf(" %3d | %9.4f | %9.4f | %9.4f\n",
                   k, x_traj[k], x_traj[nsteps + k], u_traj[k]);
        }

        printf("\nDeadbeat property: state reaches zero in n=%d steps!\n", n);
        printf("(small residual due to numerical precision)\n");

    } else {
        printf("ERROR: Deadbeat design failed.\n");
    }

    printf("\n=== Demo Complete ===\n");
    return 0;
}
