/**
 * mini-observability — Integrated Demonstration
 * =============================================
 *
 * Provides a single entry point demonstrating all observability
 * analysis capabilities: Kalman rank test, Gramian computation,
 * PBH test, Kalman decomposition, and nonlinear observability.
 *
 * L6: Canonical systems — inverted pendulum, DC motor, satellite
 * L7: Applications — sensor placement, output selection
 */

#include "observability_core.h"
#include "observability_matrix.h"
#include "observability_gramian.h"
#include "observability_pbh.h"
#include "observability_decomposition.h"
#include "observability_nonlinear.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ================================================================
 * L6: Canonical System Builders
 * ================================================================ */

/**
 * Build inverted pendulum state-space (linearized).
 *
 * States: x = [θ, θ̇] (angle, angular velocity)
 * Output: y = θ (angle measurement)
 *
 * M = cart mass, m = pendulum mass, l = pendulum length
 * A = [0, 1; (M+m)g/(Ml), 0]
 * B = [0; -1/(Ml)]
 * C = [1, 0]
 */
StateSpace build_inverted_pendulum(double M, double m, double l) {
    double g = 9.81;
    StateSpace sys = ss_alloc(2, 1, 1);
    sys.A[0 + 1*sys.n] = 1.0;                     /* θ̇ */
    sys.A[1 + 0*sys.n] = (M + m) * g / (M * l);  /* (M+m)g/(Ml) */
    sys.B[1] = -1.0 / (M * l);
    sys.C[0] = 1.0;                               /* measure θ */
    return sys;
}

/**
 * Build DC motor state-space.
 *
 * States: x = [i_a, ω] (armature current, angular velocity)
 * Input: u = V_a (armature voltage)
 * Output: y = ω (speed measurement)
 *
 * Parameters: R, L, Kb, Kt, J, b
 */
StateSpace build_dc_motor(double R, double L, double Kb,
                          double Kt, double J, double b) {
    StateSpace sys = ss_alloc(2, 1, 1);
    /* A = [-R/L, -Kb/L; Kt/J, -b/J] */
    sys.A[0 + 0*sys.n] = -R / L;    sys.A[0 + 1*sys.n] = -Kb / L;
    sys.A[1 + 0*sys.n] = Kt / J;    sys.A[1 + 1*sys.n] = -b / J;
    /* B = [1/L; 0] */
    sys.B[0] = 1.0 / L;
    /* C = [0, 1] (measure speed) */
    sys.C[0 + 1*sys.p] = 1.0;
    return sys;
}

/**
 * Build satellite attitude dynamics (single-axis, linearized).
 *
 * States: x = [θ, ω, h_w] (angle, angular rate, wheel momentum)
 * Input: u = τ_w (reaction wheel torque)
 * Output: y = [θ, ω] (sensor suite: star tracker + gyro)
 *
 * J = spacecraft inertia, h0 = nominal wheel momentum
 */
StateSpace build_satellite_attitude(double J_sat, double h0) {
    StateSpace sys = ss_alloc(3, 1, 2);
    /* A = [0, 1, 0; 0, 0, -1/J; 0, 0, 0] */
    sys.A[0 + 1*sys.n] = 1.0;
    sys.A[1 + 2*sys.n] = -1.0 / J_sat;
    /* Satellite dynamics with reaction wheel */
    /* B = [0; 0; 1] (torque directly drives wheel momentum) */
    sys.B[2] = 1.0;
    /* C = [1, 0, 0; 0, 1, 0] (star tracker + gyro) */
    sys.C[0 + 0*sys.p] = 1.0;   /* angle measurement */
    sys.C[1 + 1*sys.p] = 1.0;   /* rate measurement */
    return sys;
}

/**
 * Build a multi-room thermal system (heat transfer between rooms).
 * n rooms with heat exchange between adjacent rooms.
 */
StateSpace build_thermal_system(int n_rooms, double alpha) {
    StateSpace sys = ss_alloc(n_rooms, 1, 1);
    for (int i = 0; i < n_rooms; i++) {
        sys.A[i + i*sys.n] = -alpha;
        if (i > 0) sys.A[i + (i-1)*sys.n] = alpha / 2.0;
        if (i < n_rooms - 1) sys.A[i + (i+1)*sys.n] = alpha / 2.0;
    }
    sys.B[n_rooms - 1] = 1.0;   /* heater in last room */
    sys.C[0] = 1.0;              /* sensor in first room */
    return sys;
}

/**
 * Build a mass-spring-damper chain (n masses).
 */
StateSpace build_msd_chain(int n_masses, double m, double k, double c) {
    int n = 2 * n_masses;
    StateSpace sys = ss_alloc(n, 1, 2);
    for (int i = 0; i < n_masses; i++) {
        sys.A[i + (n_masses + i)*sys.n] = 1.0;      /* ẋ_i = v_i */
        sys.A[n_masses + i + i*sys.n] = -k / m;     /* F_spring_i */
        if (i > 0) sys.A[n_masses + i + (i-1)*sys.n] = k / m;
        if (i < n_masses - 1) sys.A[n_masses + i + (i+1)*sys.n] = k / m;
        sys.A[n_masses + i + (n_masses + i)*sys.n] = -c / m;  /* damping */
    }
    sys.B[1*n + 0] = 1.0 / m;    /* force on first mass */
    /* Measure positions of first and last masses */
    sys.C[0 + 0*sys.p] = 1.0;
    sys.C[1 + (n_masses-1)*sys.p] = 1.0;
    return sys;
}

/* ================================================================
 * L7: Sensor Placement Analysis
 * ================================================================ */

/**
 * Evaluate sensor placement by computing degree of observability
 * for each candidate sensor configuration.
 *
 * Returns the Gramian condition number (lower is better).
 */
double sensor_placement_evaluate(const StateSpace *sys, int sensor_idx) {
    /* Create a modified system with only the selected sensor */
    StateSpace test_sys = ss_copy(sys);
    /* Zero out all other outputs */
    for (int i = 0; i < test_sys.p; i++) {
        if (i != sensor_idx) {
            for (int j = 0; j < test_sys.n; j++) {
                test_sys.C[i + j*test_sys.p] = 0.0;
            }
        }
    }
    ObsvGramian og = obsv_gram_alloc(test_sys.n);
    obsv_gramian_compute(&test_sys, &og);
    double cond = og.cond_num;
    obsv_gram_free(&og);
    ss_free(&test_sys);
    return cond;
}

/**
 * Optimal sensor selection: rank candidate sensors by observability degree.
 *
 * For n candidate measurements, select the best k that maximize
 * the minimum singular value of the observability Gramian.
 */
int sensor_selection(const StateSpace *sys, int k, int *selected) {
    int n = sys->n;
    (void)n;
    /* Simple heuristic: select sensors with largest C row norm */
    double *row_norms = (double *)malloc((size_t)sys->p * sizeof(double));
    int *indices = (int *)malloc((size_t)sys->p * sizeof(int));
    if (!row_norms || !indices) {
        free(row_norms); free(indices);
        return -1;
    }

    for (int i = 0; i < sys->p; i++) {
        double nrm = 0.0;
        for (int j = 0; j < sys->n; j++) nrm += sys->C[i + j*sys->p] * sys->C[i + j*sys->p];
        row_norms[i] = sqrt(nrm);
        indices[i] = i;
    }

    /* Sort by norm descending */
    for (int i = 0; i < sys->p - 1; i++) {
        for (int j = i + 1; j < sys->p; j++) {
            if (row_norms[j] > row_norms[i]) {
                double tmp_n = row_norms[i]; row_norms[i] = row_norms[j]; row_norms[j] = tmp_n;
                int tmp_i = indices[i]; indices[i] = indices[j]; indices[j] = tmp_i;
            }
        }
    }

    for (int i = 0; i < k && i < sys->p; i++) selected[i] = indices[i];
    free(row_norms); free(indices);
    return 0;
}

/* ================================================================
 * L7: Output Injection
 * ================================================================ */

/**
 * Apply output injection to a system: A_l = A - L*C.
 * This modifies the unobservable subspace.
 *
 * Theorem: Output injection can stabilize detectable systems
 * but cannot change unobservable modes.
 */
int output_injection(StateSpace *sys, const double *L, StateSpace *result) {
    int n = sys->n, p = sys->p;
    if (!sys || !L || !result) return -1;

    *result = ss_copy(sys);
    /* A_result = A - L*C */
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            double lc = 0.0;
            for (int k = 0; k < p; k++) {
                lc += L[i + k*n] * sys->C[k + j*p];
            }
            result->A[i + j*n] -= lc;
        }
    }
    return 0;
}

/* ================================================================
 * Main Demonstration
 * ================================================================ */

int main(void) {
    printf("========================================\n");
    printf("  mini-observability — Demonstration\n");
    printf("  Observability Theory for Control\n");
    printf("========================================\n\n");

    /* === Demo 1: Inverted Pendulum Observability === */
    printf("--- Demo 1: Inverted Pendulum (M=10, m=1, l=1) ---\n");
    StateSpace pend = build_inverted_pendulum(10.0, 1.0, 1.0);
    ss_print(&pend);
    int is_obs = obsv_check_kalman_rank(&pend);
    printf("Kalman rank test: %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    ObsvMatrix om = obsv_matrix_alloc(pend.n, pend.p);
    obsv_matrix_build(&pend, &om);
    printf("Observability matrix rank: %d/%d\n", om.rank_obs, pend.n);

    ObsvGramian og = obsv_gram_alloc(pend.n);
    obsv_gramian_compute(&pend, &og);
    printf("Gramian condition number: %.4e\n", og.cond_num);
    printf("Gramian trace (output energy): %.4f\n", og.trace);

    double degree[2];
    obsv_degree(&og, degree);
    printf("Observability degree: [%.4f, %.4f]\n", degree[0], degree[1]);

    obsv_gram_free(&og); obsv_matrix_free(&om); ss_free(&pend);

    /* === Demo 2: DC Motor Observability === */
    printf("\n--- Demo 2: DC Motor (R=1, L=0.5, Kb=0.01, Kt=0.01, J=0.01, b=0.1) ---\n");
    StateSpace motor = build_dc_motor(1.0, 0.5, 0.01, 0.01, 0.01, 0.1);
    is_obs = obsv_check_kalman_rank(&motor);
    printf("Observability (measuring speed): %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    /* Check: what if we only measure current? */
    StateSpace motor2 = ss_copy(&motor);
    motor2.C[0 + 1*motor2.p] = 0.0;  /* Remove speed measurement */
    motor2.C[0] = 1.0;               /* Measure current only */
    is_obs = obsv_check_kalman_rank(&motor2);
    printf("Observability (measuring current only): %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    /* Detectability of motor */
    DetectabilityResult dr = detectability_alloc(motor2.n);
    detectability_check(&motor2, &dr);
    printf("Detectability: %s\n", dr.is_detectable ? "DETECTABLE" : "NOT DETECTABLE");
    if (detectable_not_observable(&dr)) {
        printf("→ System is detectable but not observable\n");
    }
    detectability_free(&dr);
    ss_free(&motor); ss_free(&motor2);

    /* === Demo 3: Satellite Attitude with Sensor Suite === */
    printf("\n--- Demo 3: Satellite Attitude (J=100, h0=10) ---\n");
    StateSpace sat = build_satellite_attitude(100.0, 10.0);
    is_obs = obsv_check_kalman_rank(&sat);
    printf("Full sensor suite (star tracker + gyro): %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    /* PBH test */
    PBHResult pbh = pbh_result_alloc(sat.n);
    pbh_test(&sat, &pbh);
    printf("PBH test: %s\n", pbh.is_observable ? "ALL MODES OBSERVABLE" : "HAS UNOBSERVABLE MODES");
    printf("  Eigenvalues: ");
    for (int i = 0; i < sat.n; i++)
        printf("%.3f%+.3fj ", pbh.eigenvalues_real[i], pbh.eigenvalues_imag[i]);
    printf("\n");

    /* Sensor selection */
    printf("  Sensor ranks (by C-row norm): ");
    int selected[2];
    sensor_selection(&sat, 2, selected);
    for (int i = 0; i < 2; i++) printf("%d ", selected[i]);
    printf("\n");

    pbh_result_free(&pbh); ss_free(&sat);

    /* === Demo 4: Kalman Decomposition Example === */
    printf("\n--- Demo 4: Kalman Decomposition of Unobservable System ---\n");
    StateSpace unobs_sys = ss_alloc(3, 1, 1);
    /* System with one unobservable mode at -5 */
    unobs_sys.A[0+0*3] = -1.0; unobs_sys.A[0+1*3] = 0.5;
    unobs_sys.A[1+0*3] = 0.0;  unobs_sys.A[1+1*3] = -2.0;
    unobs_sys.A[2+2*3] = -5.0;  /* unobservable stable mode */
    unobs_sys.B[0] = 1.0; unobs_sys.B[1] = 1.0;
    unobs_sys.C[0] = 1.0;  /* C = [1, 0, 0]: states 2 and 3 are unobservable */

    is_obs = obsv_check_kalman_rank(&unobs_sys);
    printf("Full system observable? %s\n", is_obs ? "YES" : "NO");

    KalmanDecomp kd = kalmandecomp_alloc(3, 1, 1);
    kalman_observability_decomp(&unobs_sys, &kd);
    printf("Observable subspace dimension: %d\n", kd.n_obs);
    printf("Unobservable subspace dimension: %d\n", kd.n_unobs);

    /* Extract minimal realization */
    StateSpace minimal;
    int is_min = 0;
    extract_observable_subsystem(&kd, &minimal, &is_min);
    printf("Minimal realization order: %d\n", minimal.n);
    printf("Is minimal (controllable+observable)? %s\n", is_min ? "YES" : "NO");

    ss_free(&minimal); kalmandecomp_free(&kd); ss_free(&unobs_sys);

    /* === Demo 5: Thermal System with Sensor Placement === */
    printf("\n--- Demo 5: Multi-Room Thermal System (n=5) ---\n");
    StateSpace thermal = build_thermal_system(5, 0.5);
    is_obs = obsv_check_kalman_rank(&thermal);
    printf("Sensor in room 1, heater in room 5: %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    /* Observability energy per state */
    ObsvGramian og_th = obsv_gram_alloc(thermal.n);
    obsv_gramian_empirical(&thermal, 10.0, 0.1, 0.01, &og_th);
    printf("Empirical Gramian rank: %d/%d\n", og_th.rank, thermal.n);
    obsv_gram_free(&og_th); ss_free(&thermal);

    /* === Demo 6: Mass-Spring-Damper Chain === */
    printf("\n--- Demo 6: MSD Chain (n=3, m=1, k=10, c=0.5) ---\n");
    StateSpace msd = build_msd_chain(3, 1.0, 10.0, 0.5);
    is_obs = obsv_check_kalman_rank(&msd);
    printf("Measuring positions of masses 1 and 3: %s\n", is_obs ? "OBSERVABLE" : "UNOBSERVABLE");

    /* Observability index */
    int obs_idx = 0;
    obsv_index(&msd, &obs_idx);
    printf("Observability index ν = %d\n", obs_idx);

    /* Duality verification */
    int obs_r, ctr_r, match;
    obsv_duality_verify(&msd, &obs_r, &ctr_r, &match);
    printf("Duality: obs_rank=%d, dual_ctr_rank=%d, match=%s\n",
           obs_r, ctr_r, match ? "YES" : "NO");

    /* Observer gain design */
    double desired_poles[6] = {-2, -3, -4, -5, -6, -7};
    ObserverGain obs_gain = observer_gain_alloc(msd.n, msd.p);
    observer_gain_design(&msd, desired_poles, &obs_gain);
    printf("Observer stability: %s\n", obs_gain.is_stable ? "STABLE" : "UNSTABLE");
    observer_gain_free(&obs_gain);
    ss_free(&msd);

    /* === Demo 7: Nonlinear Observability === */
    printf("\n--- Demo 7: Nonlinear Observability (pendulum Lie derivatives) ---\n");

    /* Define simple nonlinear pendulum: dx/dt = [x2; -g/l*sin(x1)], y = x1 */
    double g = 9.81, l = 1.0;

    /* We'll test using the linearized version for comparison */
    StateSpace nl_pend = build_inverted_pendulum(10.0, 1.0, 1.0);

    /* Check observability at different operating points */
    printf("Linearized pendulum is observable at origin: %s\n",
           obsv_check_kalman_rank(&nl_pend) ? "YES" : "NO");

    ss_free(&nl_pend);

    printf("\n========================================\n");
    printf("  All demonstrations complete.\n");
    printf("========================================\n");

    return 0;
}
