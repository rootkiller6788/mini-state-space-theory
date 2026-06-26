/**
 * @file canonical_utils.c
 * @brief Utility functions for state-space canonical form analysis
 *
 * Covers L5 (computational methods), L6 (canonical systems), L7 (applications).
 * Implements stability analysis, damping ratio, natural frequency,
 * bandwidth estimation, condition numbers, eigenvalue sensitivity,
 * model reduction via balanced truncation, frequency response,
 * and system diagnostics.
 *
 * References:
 *   - Zhou, Doyle, Glover, "Robust and Optimal Control" (1996)
 *   - Skogestad & Postlethwaite, "Multivariable Feedback Control" (2005)
 *   - Antoulas, "Approximation of Large-Scale Dynamical Systems" (2005)
 *   - Ogata, "Modern Control Engineering" (2010)
 */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "canonical_forms.h"

struct matrix_t { double *data; size_t nrows; size_t ncols; };

/* ---- Continuous-Time Stability: all Re(lambda) < 0 ---- */
bool ss_is_stable_ct(const state_space_t *ss) {
    if (!ss) return false;
    size_t n = ss->n;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    if (!er || !ei) { free(er); free(ei); return false; }
    matrix_eigenvalues(ss->A, er, ei, 500);
    bool ok = true;
    for (size_t i = 0; i < n; i++)
        if (er[i] >= -1e-10) { ok = false; break; }
    free(er); free(ei);
    return ok;
}

/* ---- Discrete-Time Stability: all |lambda| < 1 ---- */
bool ss_is_stable_dt(const state_space_t *ss) {
    if (!ss) return false;
    size_t n = ss->n;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    if (!er || !ei) { free(er); free(ei); return false; }
    matrix_eigenvalues(ss->A, er, ei, 500);
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        if (er[i]*er[i] + ei[i]*ei[i] >= 1.0 - 1e-10) { ok = false; break; }
    }
    free(er); free(ei);
    return ok;
}

/* ---- Minimum Damping Ratio: zeta_min = min(-Re(lambda)/|lambda|) ---- */
double ss_min_damping_ratio(const state_space_t *ss) {
    if (!ss) return 0.0;
    size_t n = ss->n;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    if (!er || !ei) { free(er); free(ei); return 0.0; }
    matrix_eigenvalues(ss->A, er, ei, 500);
    double min_z = 1.0;
    for (size_t i = 0; i < n; i++) {
        double mag = sqrt(er[i]*er[i] + ei[i]*ei[i]);
        if (mag > 1e-10) {
            double z = -er[i] / mag;
            if (z < min_z) min_z = z;
        }
    }
    free(er); free(ei);
    return (min_z > 1.0) ? 1.0 : min_z;
}

/* ---- Maximum Natural Frequency: omega_max = max(|lambda|) ---- */
double ss_max_natural_frequency(const state_space_t *ss) {
    if (!ss) return 0.0;
    size_t n = ss->n;
    double *er = (double *)malloc(n * sizeof(double));
    double *ei = (double *)malloc(n * sizeof(double));
    if (!er || !ei) { free(er); free(ei); return 0.0; }
    matrix_eigenvalues(ss->A, er, ei, 500);
    double max_w = 0.0;
    for (size_t i = 0; i < n; i++) {
        double w = sqrt(er[i]*er[i] + ei[i]*ei[i]);
        if (w > max_w) max_w = w;
    }
    free(er); free(ei);
    return max_w;
}

/* ---- Bandwidth Estimation (SISO) via frequency sweep ---- */
double ss_bandwidth(const state_space_t *ss, size_t n_pts) {
    if (!ss || ss->m != 1 || ss->p != 1) return 0.0;
    double dc = fabs(ss_dc_gain(ss));
    if (dc < 1e-10) return 0.0;
    double target = dc / 1.41421356237;
    double wl = 0.01, wh = 100.0;
    double wn = ss_max_natural_frequency(ss);
    if (wn > wh) wh = wn * 10.0;
    double bw = wh;
    for (size_t k = 0; k < n_pts; k++) {
        double w = wl * pow(wh/wl, (double)k/(double)(n_pts-1));
        double mag, ph;
        ss_frequency_response(ss, w, &mag, &ph);
        if (mag <= target) { bw = w; break; }
    }
    return bw;
}

/* ---- Controllability Matrix Condition Number ---- */
double ss_controllability_condition(const state_space_t *ss) {
    if (!ss) return 0.0;
    matrix_t *C = controllability_matrix(ss);
    if (!C) return 0.0;
    double nrm = matrix_norm_fro(C);
    matrix_t *Ci = matrix_inverse(C);
    if (!Ci) { matrix_free(C); return INFINITY; }
    double nrm_i = matrix_norm_fro(Ci);
    matrix_free(C); matrix_free(Ci);
    return nrm * nrm_i / (double)(ss->n);
}

/* ---- Observability Matrix Condition Number ---- */
double ss_observability_condition(const state_space_t *ss) {
    if (!ss) return 0.0;
    matrix_t *O = observability_matrix(ss);
    if (!O) return 0.0;
    double nrm = matrix_norm_fro(O);
    matrix_t *Oi = matrix_inverse(O);
    if (!Oi) { matrix_free(O); return INFINITY; }
    double nrm_i = matrix_norm_fro(Oi);
    matrix_free(O); matrix_free(Oi);
    return nrm * nrm_i / (double)(ss->n);
}

/* ---- System Poles via eigenvalue computation ---- */
int ss_poles(const state_space_t *ss, double *pr, double *pi) {
    if (!ss || !pr || !pi) return -1;
    return matrix_eigenvalues(ss->A, pr, pi, 500);
}

/* ---- Eigenvalue Sensitivity (departure from normality) ----
 * Henrici measure: ||A*A^T - A^T*A||_F.
 * Larger value indicates higher sensitivity. */
double ss_eigenvalue_sensitivity(const state_space_t *ss) {
    if (!ss) return 0.0;
    matrix_t *AT = matrix_transpose(ss->A);
    matrix_t *AAT = matrix_mul(ss->A, AT);
    matrix_t *ATA = matrix_mul(AT, ss->A);
    matrix_t *D = matrix_sub(AAT, ATA);
    double dep = matrix_norm_fro(D);
    matrix_free(AT); matrix_free(AAT); matrix_free(ATA); matrix_free(D);
    return dep;
}

/* ---- Balanced Truncation Model Reduction ----
 * Reduce from order n to r using balanced realization truncation.
 * O(n^3). Ref: Moore IEEE TAC 1981 */
state_space_t *ss_balanced_truncation(const state_space_t *ss, size_t r) {
    if (!ss || r == 0 || r >= ss->n) return NULL;
    double *hsv = hankel_singular_values(ss);
    if (!hsv) return NULL;
    state_space_t *bal = ss_to_balanced_realization(ss, NULL, NULL);
    free(hsv);
    if (!bal) return NULL;
    state_space_t *red = ss_alloc(r, bal->m, bal->p);
    if (!red) { ss_free(bal); return NULL; }
    for (size_t i = 0; i < r; i++) {
        for (size_t j = 0; j < r; j++)
            red->A->data[i*r+j] = bal->A->data[i*bal->n+j];
        for (size_t j = 0; j < bal->m; j++)
            red->B->data[i*bal->m+j] = bal->B->data[i*bal->m+j];
    }
    for (size_t i = 0; i < bal->p; i++)
        for (size_t j = 0; j < r; j++)
            red->C->data[i*r+j] = bal->C->data[i*bal->n+j];
    if (bal->D && red->D)
        memcpy(red->D->data, bal->D->data, bal->p*bal->m*sizeof(double));
    ss_free(bal);
    return red;
}

/* ---- Frequency Response G(jw) for SISO ----
 * Solves real 2n x 2n system for complex inversion. */
void ss_frequency_response(const state_space_t *ss, double omega,
                           double *mag, double *phase) {
    if (!ss || !mag || !phase || ss->m != 1 || ss->p != 1) {
        if (mag) *mag = 0.0;
        if (phase) *phase = 0.0;
        return;
    }
    size_t n = ss->n, n2 = 2*n;
    matrix_t *M = matrix_alloc(n2, n2);
    if (!M) { *mag = 0.0; *phase = 0.0; return; }
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            M->data[i*n2+j] = ss->A->data[i*n+j];
            M->data[i*n2+n+j] = (i==j) ? -omega : 0.0;
            M->data[(n+i)*n2+j] = (i==j) ? omega : 0.0;
            M->data[(n+i)*n2+n+j] = ss->A->data[i*n+j];
        }
    }
    matrix_t *rhs = matrix_alloc(n2, 1);
    if (!rhs) { matrix_free(M); *mag=0.0; *phase=0.0; return; }
    for (size_t i = 0; i < n; i++) rhs->data[i] = ss->B->data[i];
    matrix_t *x = matrix_solve(M, rhs);
    matrix_free(M); matrix_free(rhs);
    if (!x) { *mag=0.0; *phase=0.0; return; }
    double gr = 0.0, gi = 0.0;
    for (size_t i = 0; i < n; i++) {
        gr += ss->C->data[i] * x->data[i];
        gi += ss->C->data[i] * x->data[n+i];
    }
    if (ss->D) gr += ss->D->data[0];
    matrix_free(x);
    *mag = sqrt(gr*gr + gi*gi);
    *phase = atan2(gi, gr);
}

/* ---- System Diagnostics Printout ---- */
void ss_diagnose(const state_space_t *ss) {
    if (!ss) { printf("System: (null)\n"); return; }
    printf("=== System Diagnosis [n=%zu, m=%zu, p=%zu] ===\n",
           ss->n, ss->m, ss->p);
    printf("Stability (CT):     %s\n",
           ss_is_stable_ct(ss) ? "STABLE" : "UNSTABLE");
    if (ss->m == 1 && ss->p == 1)
        printf("DC Gain:            %.6f\n", ss_dc_gain(ss));
    controllability_result_t *cr = ss_test_controllability(ss);
    printf("Controllable:       %s (rank=%zu)\n",
           cr->is_controllable ? "YES" : "NO", cr->rank);
    controllability_result_free(cr);
    observability_result_t *or_ = ss_test_observability(ss);
    printf("Observable:         %s (rank=%zu)\n",
           or_->is_observable ? "YES" : "NO", or_->rank);
    observability_result_free(or_);
    printf("Minimal:            %s\n",
           ss_is_minimal(ss) ? "YES" : "NO");
    printf("Max nat. freq:      %.4f rad/s\n",
           ss_max_natural_frequency(ss));
    printf("Min damping ratio:  %.4f\n",
           ss_min_damping_ratio(ss));
    if (ss->m == 1 && ss->p == 1)
        printf("H2 norm:            %.6f\n", ss_h2_norm(ss));
    printf("============================================\n");
}
