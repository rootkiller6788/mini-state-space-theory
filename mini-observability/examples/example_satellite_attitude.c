#include "observability_core.h"
#include "observability_matrix.h"
#include "observability_pbh.h"
#include <stdio.h>
int main(void) {
    printf("Satellite Attitude Observability\n");
    printf("================================\n");
    StateSpace sat = ss_alloc(3, 1, 2);
    sat.A[0 + 1*3] = 1.0;
    sat.A[1 + 2*3] = -0.01;
    sat.B[2] = 1.0;
    sat.C[0 + 0*2] = 1.0;
    sat.C[1 + 1*2] = 1.0;
    sat.C[1 + 2*2] = 1.0;

    int is_obs = obsv_check_kalman_rank(&sat);
    printf("Observable (star tracker + gyro): %s\n", is_obs ? "YES" : "NO");

    PBHResult pbh = pbh_result_alloc(3);
    pbh_test(&sat, &pbh);
    printf("PBH test: %s\n", pbh.is_observable ? "PASS" : "FAIL");
    for (int i = 0; i < 3; i++)
        printf("  eig[%d] = %.3f%+.3fj, rank=%d\n", i,
               pbh.eigenvalues_real[i], pbh.eigenvalues_imag[i], pbh.ranks[i]);

    pbh_result_free(&pbh);
    ss_free(&sat);
    printf("Done.\n");
    return 0;
}
