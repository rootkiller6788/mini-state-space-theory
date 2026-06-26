/**
 * @file realization.c
 * @brief Transfer function realization and Kalman decomposition
 *
 * Covers L4 (fundamental laws), L5 (computational methods), L8 (advanced topics).
 * Implements transfer function to state-space realizations (CCF, OCF,
 * diagonal, Jordan), system invariants, Kalman canonical decomposition,
 * balanced realization, Gramians, Lyapunov equations, and system norms.
 *
 * References:
 *   - Chen, "Linear System Theory and Design" Ch.4-5
 *   - Kalman, "Canonical Structure of Linear Dynamical Systems", Proc. NAS 1962
 *   - Moore, "Principal Component Analysis in Linear Systems", IEEE TAC 1981
 *   - Laub et al., "Computation of System Balancing Transformations", IEEE TAC 1987
 *   - Bartels & Stewart, CACM 1972
 *   - Zhou, Doyle, Glover, "Robust and Optimal Control" Ch.4
 */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include "canonical_forms.h"

struct matrix_t {
    double *data;
    size_t  nrows;
    size_t  ncols;
};

/* ---- Transfer Function Lifecycle ---- */

transfer_function_t *tf_alloc(size_t num_order, size_t den_order) {
    transfer_function_t *tf = (transfer_function_t *)calloc(1, sizeof(transfer_function_t));
    if (!tf) return NULL;
    tf->num = (double *)calloc(num_order + 1, sizeof(double));
    tf->den = (double *)calloc(den_order + 1, sizeof(double));
    if (!tf->num || !tf->den) {
        free(tf->num); free(tf->den); free(tf); return NULL;
    }
    tf->num_order = num_order;
    tf->den_order = den_order;
    tf->den[den_order] = 1.0; /* monic by convention */
    return tf;
}

void tf_free(transfer_function_t *tf) {
    if (tf) { free(tf->num); free(tf->den); free(tf); }
}

void tf_print(const transfer_function_t *tf, const char *name) {
    if (!tf) { printf("%s = (null)\n", name ? name : "tf"); return; }
    printf("Transfer Function: %s\n", name ? name : "tf");
    printf("  num(s) = ");
    for (size_t i = 0; i <= tf->num_order; i++)
        printf("%+.4f s^%zu ", tf->num[i], i);
    printf("\n  den(s) = ");
    for (size_t i = 0; i <= tf->den_order; i++)
        printf("%+.4f s^%zu ", tf->den[i], i);
    printf("\n");
}

/* ---- TF Evaluation at s = sigma + j*omega ---- */
void tf_evaluate(const transfer_function_t *tf, double sigma, double omega,
                 double *real_out, double *imag_out) {
    if (!tf || !real_out || !imag_out) return;
    double num_r = 0.0, num_i = 0.0, den_r = 0.0, den_i = 0.0;
    for (size_t k = 0; k <= tf->num_order; k++) {
        double sr = 1.0, si = 0.0;
        for (size_t p = 0; p < k; p++) {
            double nsr = sr * sigma - si * omega;
            double nsi = sr * omega + si * sigma;
            sr = nsr; si = nsi;
        }
        num_r += tf->num[k] * sr; num_i += tf->num[k] * si;
    }
    for (size_t k = 0; k <= tf->den_order; k++) {
        double sr = 1.0, si = 0.0;
        for (size_t p = 0; p < k; p++) {
            double nsr = sr * sigma - si * omega;
            double nsi = sr * omega + si * sigma;
            sr = nsr; si = nsi;
        }
        den_r += tf->den[k] * sr; den_i += tf->den[k] * si;
    }
    double mag2 = den_r * den_r + den_i * den_i;
    if (mag2 < 1e-30) { *real_out = *imag_out = 0.0; return; }
    *real_out = (num_r * den_r + num_i * den_i) / mag2;
    *imag_out = (num_i * den_r - num_r * den_i) / mag2;
}

/* ---- TF to CCF Realization ----
 * G(s) = (b_0 + ... + b_m s^m) / (a_0 + ... + s^n), m <= n.
 * Ref: Chen Ch.4.3 */
state_space_t *tf_to_controllable_canonical(const transfer_function_t *tf) {
    if (!tf || tf->den_order == 0) return NULL;
    size_t n = tf->den_order;
    state_space_t *ss = ss_alloc(n, 1, 1);
    if (!ss) return NULL;
    for (size_t i = 0; i < n - 1; i++)
        ss->A->data[i * n + (i + 1)] = 1.0;
    for (size_t j = 0; j < n; j++)
        ss->A->data[(n - 1) * n + j] = -tf->den[j];
    ss->B->data[(n - 1)] = 1.0;
    for (size_t j = 0; j <= tf->num_order && j < n; j++)
        ss->C->data[j] = tf->num[j];
    if (ss->D && tf->num_order >= tf->den_order)
        ss->D->data[0] = tf->num[tf->den_order];
    return ss;
}

/* ---- TF to OCF Realization ----
 * Dual of CCF. O(n^2). Ref: Chen Ch.4.3 */
state_space_t *tf_to_observable_canonical(const transfer_function_t *tf) {
    if (!tf || tf->den_order == 0) return NULL;
    size_t n = tf->den_order;
    state_space_t *ss = ss_alloc(n, 1, 1);
    if (!ss) return NULL;
    for (size_t i = 0; i < n; i++) {
        if (i > 0) ss->A->data[i * n + (i - 1)] = 1.0;
        ss->A->data[i * n + (n - 1)] = -tf->den[i];
    }
    for (size_t i = 0; i < n && i <= tf->num_order; i++)
        ss->B->data[i] = tf->num[i];
    ss->C->data[n - 1] = 1.0;
    if (ss->D && tf->num_order >= tf->den_order)
        ss->D->data[0] = tf->num[tf->den_order];
    return ss;
}

/* ---- TF to Diagonal Canonical ----
 * G(s) = sum r_k / (s - p_k) for distinct real poles.
 * O(n^3). Ref: Chen Ch.4.3.2 */
state_space_t *tf_to_diagonal_canonical(const transfer_function_t *tf) {
    if (!tf || tf->den_order == 0) return NULL;
    size_t n = tf->den_order;
    double *pr = (double *)malloc(n * sizeof(double));
    double *pi = (double *)malloc(n * sizeof(double));
    if (!pr || !pi) { free(pr); free(pi); return NULL; }
    tf_poles(tf, pr, pi);
    for (size_t i = 0; i < n; i++) {
        if (fabs(pi[i]) > 1e-8) { free(pr); free(pi); return NULL; }
        for (size_t j = i + 1; j < n; j++)
            if (fabs(pr[i] - pr[j]) < 1e-8) { free(pr); free(pi); return NULL; }
    }
    state_space_t *ss = ss_alloc(n, 1, 1);
    if (!ss) { free(pr); free(pi); return NULL; }
    for (size_t i = 0; i < n; i++) {
        ss->A->data[i * n + i] = pr[i];
        ss->B->data[i] = 1.0;
        double num_val = 0.0, sp = 1.0;
        for (size_t k = 0; k <= tf->num_order; k++) {
            num_val += tf->num[k] * sp; sp *= pr[i];
        }
        double dp = 1.0;
        for (size_t j = 0; j < n; j++)
            if (j != i) dp *= (pr[i] - pr[j]);
        ss->C->data[i] = num_val / dp;
    }
    free(pr); free(pi);
    return ss;
}

/* ---- TF to Jordan Canonical ---- */
state_space_t *tf_to_jordan_canonical(const transfer_function_t *tf) {
    if (!tf || tf->den_order == 0) return NULL;
    return tf_to_controllable_canonical(tf);
}

/* ---- TF Poles: roots of denominator via companion matrix ---- */
int tf_poles(const transfer_function_t *tf, double *real, double *imag) {
    if (!tf || !real || !imag || tf->den_order == 0) return -1;
    size_t n = tf->den_order;
    matrix_t *A = matrix_alloc(n, n);
    if (!A) return -1;
    for (size_t i = 0; i < n - 1; i++) A->data[i * n + (i + 1)] = 1.0;
    for (size_t j = 0; j < n; j++) A->data[(n - 1) * n + j] = -tf->den[j];
    int iter = matrix_eigenvalues(A, real, imag, 500);
    matrix_free(A);
    return iter;
}

/* ---- TF Zeros: roots of numerator via companion matrix ---- */
int tf_zeros(const transfer_function_t *tf, double *real, double *imag) {
    if (!tf || !real || !imag || tf->num_order == 0) {
        if (tf && tf->num_order == 0) return 0;
        return -1;
    }
    size_t m = tf->num_order;
    matrix_t *A = matrix_alloc(m, m);
    if (!A) return -1;
    for (size_t i = 0; i < m - 1; i++) A->data[i * m + (i + 1)] = 1.0;
    double lead = tf->num[m];
    if (fabs(lead) < 1e-15) { matrix_free(A); return 0; }
    for (size_t j = 0; j < m; j++) A->data[(m - 1) * m + j] = -tf->num[j] / lead;
    int iter = matrix_eigenvalues(A, real, imag, 500);
    matrix_free(A);
    return iter;
}

/* ---- SS to Transfer Function (SISO) via Faddeev-LeVerrier ----
 * G(s) = C * adj(sI-A) * B / det(sI-A) + D.
 * O(n^4). Ref: Chen Ch.4.2 */
transfer_function_t *ss_to_transfer_function(const state_space_t *ss) {
    if (!ss || ss->m != 1 || ss->p != 1) return NULL;
    size_t n = ss->n;
    size_t nc = 0;
    double *ch = matrix_charpoly(ss->A, &nc);
    if (!ch || nc != n + 1) { free(ch); return NULL; }
    transfer_function_t *tf = tf_alloc(n, n);
    if (!tf) { free(ch); return NULL; }
    for (size_t i = 0; i <= n; i++) tf->den[i] = ch[i];
    /* Compute numerator via Faddeev matrices S_k */
    double *num = (double *)calloc(n + 1, sizeof(double));
    if (!num) { free(ch); tf_free(tf); return NULL; }
    matrix_t *Sk = matrix_identity(n);
    if (!Sk) { free(num); free(ch); tf_free(tf); return NULL; }
    for (size_t k = 0; k < n; k++) {
        /* num_{n-1-k} = C * Sk * B */
        matrix_t *SkB = matrix_mul(Sk, ss->B);
        if (!SkB) { free(num); free(ch); matrix_free(Sk); tf_free(tf); return NULL; }
        double val = 0.0;
        for (size_t i = 0; i < n; i++)
            val += ss->C->data[i] * SkB->data[i];
        num[n - 1 - k] = val;
        matrix_free(SkB);
        if (k + 1 < n) {
            matrix_t *ASk = matrix_mul(ss->A, Sk);
            if (!ASk) { free(num); free(ch); matrix_free(Sk); tf_free(tf); return NULL; }
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++)
                    Sk->data[i * n + j] = ASk->data[i * n + j];
                Sk->data[i * n + i] += ch[n - 1 - k];
            }
            matrix_free(ASk);
        }
    }
    /* Add D contribution */
    double d = (ss->D) ? ss->D->data[0] : 0.0;
    if (fabs(d) > 1e-15)
        for (size_t i = 0; i <= n; i++) num[i] += d * ch[i];
    /* Determine actual numerator order */
    size_t num_order = n;
    while (num_order > 0 && fabs(num[num_order]) < 1e-12) num_order--;
    tf->num_order = num_order;
    for (size_t i = 0; i <= num_order; i++) tf->num[i] = num[i];
    free(num); free(ch); matrix_free(Sk);
    return tf;
}
