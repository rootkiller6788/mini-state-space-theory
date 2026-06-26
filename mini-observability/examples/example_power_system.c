/**
 * Example: Power System State Estimation Observability
 * =====================================================
 *
 * L6: Canonical problem — multi-machine power system monitoring
 * L7: Application — smart grid, AGC (Automatic Generation Control),
 *     PMU (Phasor Measurement Unit) placement
 *
 * Analyzes observability of a 3-bus power system for state estimation.
 * The problem is to determine which bus voltages/angles can be inferred
 * from PMU measurements at selected buses.
 *
 * Reference: Abur & Exposito (2004), "Power System State Estimation"
 *            Monticelli (1999), "State Estimation in Electric Power Systems"
 *            IEEE 14-bus / 30-bus / 118-bus test systems
 */

#include "observability_core.h"
#include "observability_matrix.h"
#include "observability_gramian.h"
#include "observability_pbh.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("╔═══════════════════════════════════════════════╗\n");
    printf("║  Power System PMU Observability             ║\n");
    printf("║  Smart Grid State Estimation               ║\n");
    printf("╚═══════════════════════════════════════════════╝\n\n");

    /* === 3-bus power system === */
    /* States: [δ2, δ3, ω2, ω3] — relative angles and frequencies */
    /* (Bus 1 is reference, δ1=0) */
    /* Measurements: bus voltages and angles from PMUs */

    int n_buses = 3;
    int n_states = 2 * (n_buses - 1);  /* δ, ω for each non-reference bus */
    int n = n_states;  /* 4 */

    /* Simplified swing equation dynamics:
     * dδ_i/dt = ω_i - ω_s
     * dω_i/dt = (1/M_i)(P_mi - P_ei - D_i ω_i)
     *
     * Linearized around operating point:
     * ∂P_ei/∂δ_j = |Vi||Vj|(G_ij sin(δ_i-δ_j) - B_ij cos(δ_i-δ_j))
     */
    StateSpace grid = ss_alloc(n, 1, 2);

    /* Linearized power system matrix (3-bus, simplified) */
    /* Bus parameters */
    double M[3] = {10.0, 8.0, 6.0};  /* inertia constants */
    double D[3] = {0.5, 0.4, 0.3};   /* damping */

    /* Synchronizing power coefficients K_ij = ∂P_ei/∂δ_j */
    double K21 = 1.5, K23 = 1.2;
    double K31 = 0.8, K32 = 1.2;
    (void)K31; (void)K32; (void)K23;

    /* Build A matrix (4×4, column-major) */
    /* Pattern: [0 0 1 0; 0 0 0 1; -K21/M2 (K21+K23)/M2 -D2/M2 0; -K31/M3 0 (K31+K32)/M3 -D3/M3] */
    int n2 = n;
    grid.A[0 + 2*n2] = 1.0;    /* δ2 → ω2 */
    grid.A[1 + 3*n2] = 1.0;    /* δ3 → ω3 */

    grid.A[2 + 0*n2] = -K21 / M[1];                     /* ω2 ← δ2 */
    grid.A[2 + 1*n2] = (K21 + K23) / M[1];             /* ω2 ← δ3 */
    grid.A[2 + 2*n2] = -D[1] / M[1];                   /* ω2 ← ω2 */

    grid.A[3 + 0*n2] = (K31 + K32) / M[2];             /* ω3 ← δ2 */
    grid.A[3 + 1*n2] = -K32 / M[2];                    /* ω3 ← δ3 */
    grid.A[3 + 3*n2] = -D[2] / M[2];                   /* ω3 ← ω3 */

    /* Input: mechanical power change at bus 2 */
    grid.B[2] = 1.0 / M[1];

    /* C: PMU measurements
     * Sensor config 1: PMU at bus 2 (measures δ2, ω2)
     * Sensor config 2: PMU at bus 3 (measures δ3, ω3)
     */
    grid.C[0 + 0*grid.p] = 1.0;  /* y1: δ2 */
    grid.C[1 + 0*grid.p] = 0.0;  /* y2: δ3 */
    grid.C[0 + 1*grid.p] = 0.0;
    grid.C[1 + 1*grid.p] = 1.0;

    printf("3-Bus Power System (IEEE-style):\n");
    printf("  Bus 1: reference (δ1=0)\n");
    printf("  Bus 2: generator, M=8.0, D=0.4\n");
    printf("  Bus 3: generator, M=6.0, D=0.3\n");
    printf("  Tie-lines: K12=1.5, K13=0.8, K23=1.2\n\n");

    /* 1. PMU placement analysis */
    printf("━━━ PMU Placement & Observability ━━━\n");

    /* Config A: PMU at bus 2 */
    StateSpace cfgA = ss_alloc(n, 1, 1);
    memcpy(cfgA.A, grid.A, (size_t)n*n*sizeof(double));
    memcpy(cfgA.B, grid.B, (size_t)n*1*sizeof(double));
    cfgA.C[0] = 1.0;  /* only δ2 measured */
    int obsA = obsv_check_kalman_rank(&cfgA);
    printf("  PMU at Bus 2 (δ2 only): %s\n",
           obsA ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* Config B: PMU at bus 3 */
    StateSpace cfgB = ss_alloc(n, 1, 1);
    memcpy(cfgB.A, grid.A, (size_t)n*n*sizeof(double));
    memcpy(cfgB.B, grid.B, (size_t)n*1*sizeof(double));
    cfgB.C[1] = 1.0;  /* only δ3 measured */
    int obsB = obsv_check_kalman_rank(&cfgB);
    printf("  PMU at Bus 3 (δ3 only): %s\n",
           obsB ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* Config C: PMU at bus 2 + frequency at bus 2 */
    StateSpace cfgC = ss_alloc(n, 1, 2);
    memcpy(cfgC.A, grid.A, (size_t)n*n*sizeof(double));
    memcpy(cfgC.B, grid.B, (size_t)n*1*sizeof(double));
    cfgC.C[0] = 1.0;  /* δ2 */
    cfgC.C[1] = 0.0;  cfgC.C[3] = 0.0;  cfgC.C[2 + 1*2] = 1.0;  /* ω2 also */
    /* Actually: C = [1 0 0 0; 0 0 1 0] */
    cfgC.C[0 + 0*2] = 1.0;  cfgC.C[1 + 0*2] = 0.0;
    cfgC.C[0 + 1*2] = 0.0;  cfgC.C[1 + 1*2] = 1.0;
    int obsC = obsv_check_kalman_rank(&cfgC);
    printf("  PMU at Bus 2 (δ2 + ω2): %s\n\n",
           obsC ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* 2. Optimal PMU placement via Gramian */
    printf("━━━ Gramian-based Sensor Ranking ━━━\n");
    ObsvGramian ogA = obsv_gram_alloc(n);
    obsv_gramian_compute(&cfgA, &ogA);
    printf("  PMU at Bus 2: Gram cond = %.2e, rank = %d\n",
           ogA.cond_num, ogA.rank);

    ObsvGramian ogC = obsv_gram_alloc(n);
    obsv_gramian_compute(&cfgC, &ogC);
    printf("  PMU at Bus 2 (full): Gram cond = %.2e, rank = %d\n\n",
           ogC.cond_num, ogC.rank);

    /* 3. Detectability analysis */
    printf("━━━ Detectability ━━━\n");
    DetectabilityResult dr = detectability_alloc(n);
    detectability_check(&cfgA, &dr);
    printf("  Config A: detectable=%s, observable=%s\n",
           dr.is_detectable ? "YES ✓" : "NO ✗",
           dr.is_observable ? "YES" : "NO");
    if (detectable_not_observable(&dr)) {
        printf("  → Detectable but not observable (stable unobs modes)\n");
    }

    detectability_check(&cfgB, &dr);
    printf("  Config B: detectable=%s\n", dr.is_detectable ? "YES ✓" : "NO ✗");
    printf("  Unobservable poles: ");
    for (int i = 0; i < dr.num_unobs_modes; i++) {
        printf("%.3f%+.3fj ", dr.unobs_eigs_real[i], dr.unobs_eigs_imag[i]);
    }
    printf("\n\n");

    /* 4. Smart grid application */
    printf("━━━ Smart Grid Application ━━━\n");
    printf("  PMU (Phasor Measurement Unit) placement is a critical\n");
    printf("  observability problem in modern power grids.\n");
    printf("  IEEE 118-bus test system: ~30 PMUs needed for full\n");
    printf("  observability (optimal placement via integer programming).\n");
    printf("  ISO New England: ~80 PMUs monitor the 345 kV grid.\n\n");

    printf("  WAMS (Wide Area Measurement System):\n");
    printf("  - Uses PMU data for real-time state estimation\n");
    printf("  - Observability ensures all bus voltages can be estimated\n");
    printf("  - N-1 contingency: observability under single PMU loss\n");

    /* Cleanup */
    detectability_free(&dr);
    obsv_gram_free(&ogA); obsv_gram_free(&ogC);
    ss_free(&grid); ss_free(&cfgA); ss_free(&cfgB); ss_free(&cfgC);

    printf("\n═══════════════════════════════════════════════\n");
    printf("  Power System Observability Analysis Complete\n");
    printf("═══════════════════════════════════════════════\n");
    return 0;
}
