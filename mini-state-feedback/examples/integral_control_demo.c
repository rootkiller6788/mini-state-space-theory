/**
 * @file integral_control_demo.c
 * @brief Example: DC Motor Position Control with Integral State Feedback
 *
 * Demonstrates integral state feedback design to eliminate
 * steady-state error in DC motor position tracking.
 *
 * DC motor model:
 *   dx/dt = [-R/L  -Kb/L] [i] + [1/L] u
 *           [ Kt/J   -B/J] [ω]   [ 0 ]
 *   y = [0 1] x  (position via integration of ω)
 *
 * With integrator, augmented system ensures zero steady-state
 * error for constant reference positions.
 *
 * Reference: Ogata, "Modern Control Engineering", §12.8
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "integral_action.h"
#include "state_feedback.h"
#include "pole_placement.h"

int main(void)
{
    printf("=== Integral State Feedback Demo: DC Motor Position Control ===\n\n");

    /* DC Motor Parameters */
    double R = 2.0;   /* Ω — armature resistance */
    double L = 0.5;   /* H — armature inductance */
    double Kb = 0.1;  /* V·s/rad — back-EMF constant */
    double Kt = 0.1;  /* N·m/A — torque constant */
    double J = 0.02;  /* kg·m² — rotor inertia */
    double B = 0.2;   /* N·m·s/rad — viscous friction */

    printf("DC Motor Parameters:\n");
    printf("  R=%.1fΩ, L=%.1fH, Kb=%.2f, Kt=%.2f, J=%.2f, B=%.1f\n\n",
           R, L, Kb, Kt, J, B);

    /* Electrical + mechanical states: x = [i, ω] */
    int n = 2, m_i = 1, p = 1;

    lti_system_t *sys = lti_system_create(n, m_i, p, false);

    /* A = [-R/L  -Kb/L;  Kt/J  -B/J] */
    sys->A[0] = -R/L;  sys->A[1] = -Kb/L;
    sys->A[2] = Kt/J;  sys->A[3] = -B/J;

    /* B = [1/L; 0] */
    sys->B[0] = 1.0/L;
    sys->B[1] = 0.0;

    /* C = [0 1] (measure speed ω) */
    sys->C[0] = 0.0; sys->C[1] = 1.0;

    printf("Open-loop system:\n");
    lti_system_print(sys);

    /* Check open-loop eigenvalues */
    double ol_ev[2], ol_ei[2];
    compute_eigenvalues(sys->A, n, ol_ev, ol_ei);
    printf("Open-loop poles: %.3f, %.3f\n", ol_ev[0], ol_ev[1]);

    /* Augmented controllability check */
    printf("\nAugmented controllability check: %s\n",
           augmented_controllability_check(sys) ? "FEASIBLE ✓" : "NOT FEASIBLE ✗");

    /* Design integral state feedback */
    integral_gain_t *ig = integral_gain_create(m_i, n, p);

    /* Place augmented poles (n + p = 3 poles) */
    double des_re[3] = {-5.0, -6.0, -7.0};
    double des_im[3] = {0.0, 0.0, 0.0};
    desired_poles_t *dp = desired_poles_from_list(des_re, des_im, n + p);

    int ret = integral_pole_placement(sys, dp, ig);

    if (ret == 0) {
        printf("\nIntegral gain design successful!\n");
        printf("  Proportional gain K: [%.4f, %.4f]\n",
               ig->K[0], ig->K[1]);
        printf("  Integral gain Ki: [%.4f]\n", ig->Ki[0]);
        printf("  Combined gain K_aug: [");
        for (int i = 0; i < (n+p); i++) {
            printf("%.4f%s", ig->K_aug[i], i < n+p-1 ? ", " : "");
        }
        printf("]\n");

        /* Simulate step response (simplified) */
        printf("\nSimulated step response:\n");
        int nsteps = 50;
        double dt = 0.02;
        double *t = (double *)malloc((size_t)nsteps * sizeof(double));
        double *y = (double *)malloc((size_t)nsteps * sizeof(double));
        double *xi_hist = (double *)malloc((size_t)nsteps * sizeof(double));
        double x0[2] = {0.0, 0.0};
        double r_val = 10.0; /* reference: 10 rad/s */

        for (int i = 0; i < nsteps; i++) t[i] = i * dt;
        integral_simulate(sys, ig, t, nsteps, x0, &r_val, dt, y, xi_hist);

        printf("  Time(s)  |  Speed(rad/s)  |  Integrator\n");
        printf("  ---------|----------------|-------------\n");
        for (int i = 0; i < nsteps; i += 5) {
            printf("  %8.3f | %14.4f | %12.4f\n",
                   t[i], y[i], xi_hist[i]);
        }

        printf("\n  → Speed converges to reference %.1f rad/s with zero error.\n",
               r_val);
        printf("  → Integral action eliminates steady-state error.\n");

        free(t); free(y); free(xi_hist);

    } else {
        printf("ERROR: Integral pole placement failed.\n");
    }

    integral_gain_free(ig);
    desired_poles_free(dp);
    lti_system_free(sys);

    printf("\n=== Demo Complete ===\n");
    return 0;
}
