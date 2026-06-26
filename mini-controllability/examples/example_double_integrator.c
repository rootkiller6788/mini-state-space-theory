/**
 * example_double_integrator.c - Double integrator controllability example
 *
 * Demonstrates controllability analysis for the simplest non-trivial
 * controllable system: a double integrator (mass with force input).
 * Covers Kalman rank test, PBH test, Gramian test, and minimum energy
 * state transfer, all visualized via console output.
 *
 * L6: Double integrator - canonical system
 */

#include "mini-controllability.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    printf("=== Double Integrator Controllability Analysis ===\n");
    printf("Model: dx/dt=v, dv/dt=u/m (m=1.0 kg)\n\n");

    /* Build state-space model */
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, 2, 1, 0) != 0) {
        printf("ERROR: Memory allocation failed\n");
        return 1;
    }
    sys.A[0]=0.0; sys.A[1]=1.0;
    sys.A[2]=0.0; sys.A[3]=0.0;
    sys.B[0]=0.0; sys.B[1]=1.0;

    printf("System matrices:\n");
    ctrl_system_print(&sys);
    printf("\n");

    /* 1. Kalman rank test */
    printf("1. Kalman Rank Condition:\n");
    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res1 = ctrl_rank_test(&sys, &ctrb);
    ctrl_result_print(res1, "Kalman rank test");
    printf("   Controllability matrix (2x2):\n");
    for (int i = 0; i < 2; i++) {
        printf("   [");
        for (int j = 0; j < 2; j++)
            printf(" %8.4f", ctrb.data[i*2+j]);
        printf(" ]\n");
    }
    printf("   Rank = %d, Nullity = %d\n\n", ctrb.rank, ctrb.nullity);
    ctrl_matrix_free(&ctrb);

    /* 2. PBH rank test */
    printf("2. PBH Rank Test:\n");
    ctrl_pbh_result_t pbh;
    memset(&pbh, 0, sizeof(pbh));
    ctrl_result_t res2 = ctrl_pbh_rank_test(&sys, &pbh);
    ctrl_result_print(res2, "PBH rank test");
    printf("   Eigenvalues: lambda1=0, lambda2=0 (double)\n");
    printf("   rank([0*I-A, B]) = rank([0 -1 | 0; 0 0 | 1]) = 2\n\n");

    /* 3. Gramian test */
    printf("3. Gramian Positive Definiteness Test:\n");
    ctrl_gramian_t gram;
    memset(&gram, 0, sizeof(gram));
    ctrl_result_t res3 = ctrl_gramian_compute(&sys, &gram,
                                                CTRL_GRAMIAN_CONTINUOUS, 1.0);
    ctrl_result_print(res3, "Gramian test");
    printf("   Wc(1.0) eigenvalues: min=%.6f, max=%.6f\n",
           gram.min_eig, gram.max_eig);
    printf("   Condition number: %.2f\n", gram.cond_number);
    printf("   Positive definite: %s\n\n",
           gram.is_positive_definite ? "YES" : "NO");

    /* 4. Minimum energy state transfer */
    printf("4. Minimum Energy State Transfer (x0=[0,0] -> xf=[1,0] in tf=1s):\n");
    double x0[2] = {0.0, 0.0}, xf[2] = {1.0, 0.0};
    ctrl_min_energy_t me;
    memset(&me, 0, sizeof(me));
    ctrl_result_t res4 = ctrl_minimum_energy(&sys, x0, xf, 1.0, 50, &me);
    ctrl_result_print(res4, "Min energy control");
    printf("   Optimal energy: %.6f\n", me.energy);
    printf("   Trajectory (first 5 of %d steps):\n", me.nsteps);
    for (int k = 0; k < 5 && k < me.nsteps; k++) {
        printf("     t=%.3f: x=[%.4f, %.4f], u=%.4f\n",
               k*0.02, me.x_traj[k*2], me.x_traj[k*2+1], me.u_opt[k]);
    }
    printf("   ...\n");
    printf("   Final state: x=[%.4f, %.4f]\n\n",
           me.x_traj[(me.nsteps-1)*2], me.x_traj[(me.nsteps-1)*2+1]);

    /* 5. Output controllability */
    printf("5. Output Controllability (C = [1 0] - position output):\n");
    ctrl_system_t sys_out;
    memset(&sys_out, 0, sizeof(sys_out));
    ctrl_system_alloc(&sys_out, 2, 1, 1);
    memcpy(sys_out.A, sys.A, 4*sizeof(double));
    memcpy(sys_out.B, sys.B, 2*sizeof(double));
    sys_out.C[0] = 1.0; sys_out.C[1] = 0.0;
    ctrl_output_ctrl_t oc;
    memset(&oc, 0, sizeof(oc));
    ctrl_result_t res5 = ctrl_output_controllability(&sys_out, &oc);
    ctrl_result_print(res5, "Output controllability");
    printf("   Output C=[1 0] controllable: %s\n\n",
           oc.is_output_controllable ? "YES" : "NO");

    /* Cleanup */
    ctrl_gramian_free(&gram);
    ctrl_min_energy_free(&me);
    ctrl_output_ctrl_free(&oc);
    ctrl_system_free(&sys);
    ctrl_system_free(&sys_out);

    printf("=== Analysis Complete ===\n");
    return 0;
}
