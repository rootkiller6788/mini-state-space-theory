/**
 * @file lqr_design_demo.c
 * @brief Example: LQR Design for Satellite Attitude Control
 *
 * Demonstrates LQR design on a satellite attitude model.
 * Compares different Q/R weight ratios and their effect
 * on closed-loop performance.
 *
 * Satellite dynamics (single axis, rigid body):
 *   θ_ddot = u / J  (J = moment of inertia)
 * State: x = [θ, θ_dot]
 *   A = [0 1; 0 0],  B = [0; 1/J]
 *
 * LQR cost: J = ∫ (q₁θ² + q₂θ_dot² + r u²) dt
 *
 * Reference: Wie, "Spacecraft Dynamics and Control", Ch. 6.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "lqr.h"
#include "state_feedback.h"

int main(void)
{
    printf("=== LQR Design Demo: Satellite Attitude Control ===\n\n");

    double J = 1000.0; /* kg·m² — typical small satellite */
    int n = 2, m_i = 1;

    double A[4] = {0, 1, 0, 0};
    double B[2] = {0, 1.0/J};

    printf("Satellite Model:\n");
    printf("  Moment of inertia J = %.1f kg·m²\n", J);
    printf("  State: [θ (rad), θ_dot (rad/s)]\n");
    printf("  Control: u (N·m) — reaction wheel torque\n\n");

    /* Try different Q/R ratios */
    struct {
        double q_theta, q_rate, r;
        const char *label;
    } designs[] = {
        {1.0,   0.1,  1.0,   "Cheap control (fast response)"},
        {1.0,   1.0,  10.0,  "Balanced design"},
        {1.0,   1.0,  100.0, "Expensive control (gentle)"},
    };
    int n_designs = 3;

    printf("%-40s %10s %10s %10s %10s\n",
           "Design", "K_theta", "K_rate", "Cost(x0)", "Closed-loop poles");
    printf("--------------------------------------------------------------"
           "--------------------\n");

    for (int d = 0; d < n_designs; d++) {
        double Q[4] = {designs[d].q_theta, 0,
                       0, designs[d].q_rate};
        double R[1] = {designs[d].r};

        lqr_result_t *res = lqr_solve_kleinman(A, B, Q, R, n, m_i, 50, 1e-10);

        if (!res) {
            printf("%-40s %10s %10s %10s %10s\n",
                   designs[d].label, "FAILED", "", "", "");
            continue;
        }

        double x0[2] = {0.1, 0.0}; /* 0.1 rad ~ 5.7° initial error */
        double cost = lqr_optimal_cost(res, x0);

        double cl_ev_r[2], cl_ev_i[2];
        compute_eigenvalues(res->A_cl, n, cl_ev_r, cl_ev_i);

        char poles_str[50];
        snprintf(poles_str, sizeof(poles_str), "%.2f, %.2f",
                 cl_ev_r[0], cl_ev_r[1]);

        printf("%-40s %10.4f %10.4f %10.6f %10s\n",
               designs[d].label,
               res->K[0], res->K[1],
               cost, poles_str);

        printf("  → Iterations: %d, Residual: %.2e\n",
               res->iterations, res->residual);

        lqr_result_free(res);
    }

    printf("\nAnalysis:\n");
    printf("  'Cheap control' uses large gains → fast response, high torque.\n");
    printf("  'Expensive control' penalizes torque → slower, gentler response.\n");
    printf("  LQR automatically balances performance vs. control effort.\n");

    printf("\n=== Demo Complete ===\n");
    return 0;
}
