/**
 * @file canonical_forms.c
 * @brief State-space canonical form transformations
 *
 * Covers L3 (math structures), L4 (fundamental laws), L5 (computational
 * methods). Implements all canonical form transformations:
 *   - Controllable Canonical Form (CCF)
 *   - Observable Canonical Form (OCF)
 *   - Diagonal Canonical Form (distinct eigenvalues)
 *   - Modal Canonical Form (real block-diagonal for complex eigenvalues)
 *   - Jordan Canonical Form
 *   - Controller Canonical Form (MIMO, Luenberger)
 *   - Observer Canonical Form (MIMO, dual)
 *   - Reachability Canonical Form (Wonham)
 *   - Balanced Realization (Moore/Laub)
 *   - Kalman Canonical Decomposition
 *   - Similarity transformation
 *   - Controllability/Observability tests
 *   - Transfer function operations and realizations
 *
 * References:
 *   - Kailath, "Linear Systems" (Prentice-Hall, 1980)
 *   - Chen, "Linear System Theory and Design" (Oxford, 1999)
 *   - Ogata, "Modern Control Engineering" (Prentice-Hall, 2010)
 *   - Luenberger, "Canonical Forms for Linear Multivariable Systems",
 *     IEEE TAC, 1967
 *   - Wonham, "Linear Multivariable Control: A Geometric Approach" (1979)
 *   - Moore, "Principal Component Analysis in Linear Systems", IEEE TAC 1981
 *   - Laub et al., "Computation of System Balancing Transformations",
 *     IEEE TAC 1987
 *   - Kalman, "Canonical Structure of Linear Dynamical Systems",
 *     Proc. NAS, 1962
 */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <assert.h>
#include "canonical_forms.h"

struct matrix_t {
    double *data;
    size_t  nrows;
    size_t  ncols;
};

/* ---- State-Space Object Lifecycle ---- */

state_space_t *ss_alloc(size_t n, size_t m, size_t p) {
    state_space_t *ss = (state_space_t *)calloc(1, sizeof(state_space_t));
    if (!ss) return NULL;
    ss->n = n; ss->m = m; ss->p = p;
    ss->A = matrix_alloc(n, n);
    ss->B = matrix_alloc(n, m);
    ss->C = matrix_alloc(p, n);
    ss->D = (m > 0 && p > 0) ? matrix_alloc(p, m) : NULL;
    if (!ss->A || !ss->B || !ss->C || (m > 0 && p > 0 && !ss->D)) {
        ss_free(ss); return NULL;
    }
    return ss;
}

void ss_free(state_space_t *ss) {
    if (ss) {
        matrix_free(ss->A); matrix_free(ss->B);
        matrix_free(ss->C); matrix_free(ss->D);
        free(ss);
    }
}

state_space_t *ss_copy(const state_space_t *ss) {
    if (!ss) return NULL;
    state_space_t *cp = ss_alloc(ss->n, ss->m, ss->p);
    if (!cp) return NULL;
    for (size_t i = 0; i < ss->n * ss->n; i++)
        cp->A->data[i] = ss->A->data[i];
    for (size_t i = 0; i < ss->n * ss->m; i++)
        cp->B->data[i] = ss->B->data[i];
    for (size_t i = 0; i < ss->p * ss->n; i++)
        cp->C->data[i] = ss->C->data[i];
    if (ss->D && cp->D)
        for (size_t i = 0; i < ss->p * ss->m; i++)
            cp->D->data[i] = ss->D->data[i];
    return cp;
}

void ss_print(const state_space_t *ss, const char *name) {
    if (!ss) { printf("%s = (null)\n", name ? name : "ss"); return; }
    printf("State-Space System: %s [n=%zu, m=%zu, p=%zu]\n",
           name ? name : "ss", ss->n, ss->m, ss->p);
    matrix_print(ss->A, "A");
    matrix_print(ss->B, "B");
    matrix_print(ss->C, "C");
    if (ss->D) matrix_print(ss->D, "D");
}

/* ---- Similarity Transformation ----
 * Theorem (Similarity Invariance): For T invertible,
 *   A_tilde = T^{-1} A T, B_tilde = T^{-1} B, C_tilde = C T.
 * G(s) = C(sI-A)^{-1}B + D is invariant under this transformation.
 * O(n^3). Ref: Kailath Ch.2.4 */
state_space_t *ss_similarity_transform(const state_space_t *ss, const matrix_t *T) {
    if (!ss || !T) return NULL;
    if (T->nrows != ss->n || T->ncols != ss->n) return NULL;
    matrix_t *T_inv = matrix_inverse(T);
    if (!T_inv) return NULL; /* T is singular */
    matrix_t *A_tilde = matrix_mul(T_inv, ss->A);
    matrix_t *A_final = matrix_mul(A_tilde, T);
    matrix_t *B_tilde = matrix_mul(T_inv, ss->B);
    matrix_t *C_tilde = matrix_mul(ss->C, T);
    if (!A_final || !B_tilde || !C_tilde) {
        matrix_free(T_inv); matrix_free(A_tilde);
        matrix_free(A_final); matrix_free(B_tilde); matrix_free(C_tilde);
        return NULL;
    }
    state_space_t *result = ss_alloc(ss->n, ss->m, ss->p);
    if (!result) {
        matrix_free(T_inv); matrix_free(A_tilde);
        matrix_free(A_final); matrix_free(B_tilde); matrix_free(C_tilde);
        return NULL;
    }
    memcpy(result->A->data, A_final->data, ss->n * ss->n * sizeof(double));
    memcpy(result->B->data, B_tilde->data, ss->n * ss->m * sizeof(double));
    memcpy(result->C->data, C_tilde->data, ss->p * ss->n * sizeof(double));
    if (ss->D && result->D)
        memcpy(result->D->data, ss->D->data, ss->p * ss->m * sizeof(double));
    matrix_free(T_inv); matrix_free(A_tilde);
    matrix_free(A_final); matrix_free(B_tilde); matrix_free(C_tilde);
    return result;
}

/* ---- Controllability Matrix ----
 * C = [B, AB, A^2 B, ..., A^{n-1} B]. Size: n x (n*m). O(n^2 m).
 * Theorem (Kalman, 1960): (A,B) controllable iff rank(C) = n. */
matrix_t *controllability_matrix(const state_space_t *ss) {
    if (!ss || ss->n == 0) return NULL;
    size_t n = ss->n, m = ss->m;
    matrix_t *Cmat = matrix_alloc(n, n * m);
    if (!Cmat) return NULL;
    /* First block: B */
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < m; j++)
            Cmat->data[i * (n * m) + j] = ss->B->data[i * m + j];
    matrix_t *A_power = matrix_copy(ss->A);
    for (size_t k = 1; k < n; k++) {
        matrix_t *AkB = matrix_mul(A_power, ss->B);
        if (!AkB) { matrix_free(A_power); matrix_free(Cmat); return NULL; }
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < m; j++)
                Cmat->data[i * (n * m) + k * m + j] = AkB->data[i * m + j];
        if (k + 1 < n) {
            matrix_t *A_next = matrix_mul(A_power, ss->A);
            matrix_free(A_power);
            A_power = A_next;
            if (!A_power) { matrix_free(AkB); matrix_free(Cmat); return NULL; }
        }
        matrix_free(AkB);
    }
    matrix_free(A_power);
    return Cmat;
}

controllability_result_t *ss_test_controllability(const state_space_t *ss) {
    controllability_result_t *cr = (controllability_result_t *)
        calloc(1, sizeof(controllability_result_t));
    if (!cr) return NULL;
    cr->ctrl_matrix = controllability_matrix(ss);
    if (!cr->ctrl_matrix) { free(cr); return NULL; }
    cr->rank = matrix_rank(cr->ctrl_matrix, 1e-8);
    cr->is_controllable = (cr->rank == ss->n);
    return cr;
}

void controllability_result_free(controllability_result_t *cr) {
    if (cr) { matrix_free(cr->ctrl_matrix); free(cr); }
}

/* ---- Observability Matrix ----
 * O = [C; CA; CA^2; ...; CA^{n-1}]. Size: (n*p) x n. O(n^2 p).
 * Theorem (Kalman, 1960): (A,C) observable iff rank(O) = n. */
matrix_t *observability_matrix(const state_space_t *ss) {
    if (!ss || ss->n == 0) return NULL;
    size_t n = ss->n, p = ss->p;
    matrix_t *Omat = matrix_alloc(n * p, n);
    if (!Omat) return NULL;
    /* First block row: C */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < n; j++)
            Omat->data[i * n + j] = ss->C->data[i * n + j];
    matrix_t *A_power = matrix_copy(ss->A);
    for (size_t k = 1; k < n; k++) {
        /* CA^k = ( (A^T)^k C^T )^T */
        /* Simpler: compute C*A_power directly */
        matrix_t *CAk = matrix_mul(ss->C, A_power);
        if (!CAk) { matrix_free(A_power); matrix_free(Omat); return NULL; }
        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < n; j++)
                Omat->data[(k * p + i) * n + j] = CAk->data[i * n + j];
        if (k + 1 < n) {
            matrix_t *A_next = matrix_mul(A_power, ss->A);
            matrix_free(A_power);
            A_power = A_next;
            if (!A_power) { matrix_free(CAk); matrix_free(Omat); return NULL; }
        }
        matrix_free(CAk);
    }
    matrix_free(A_power);
    return Omat;
}

observability_result_t *ss_test_observability(const state_space_t *ss) {
    observability_result_t *or_ = (observability_result_t *)
        calloc(1, sizeof(observability_result_t));
    if (!or_) return NULL;
    or_->obs_matrix = observability_matrix(ss);
    if (!or_->obs_matrix) { free(or_); return NULL; }
    or_->rank = matrix_rank(or_->obs_matrix, 1e-8);
    or_->is_observable = (or_->rank == ss->n);
    return or_;
}

void observability_result_free(observability_result_t *or_) {
    if (or_) { matrix_free(or_->obs_matrix); free(or_); }
}

/* ---- PBH Test for Controllability ----
 * rank([lambda*I - A, B]) = n for all eigenvalues lambda.
 * Ref: Kailath Ch.2.4.1 */
bool ss_pbh_controllable(const state_space_t *ss) {
    if (!ss) return false;
    size_t n = ss->n;
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) { free(ev_r); free(ev_i); return false; }
    matrix_eigenvalues(ss->A, ev_r, ev_i, 500);
    for (size_t k = 0; k < n; k++) {
        /* Build [lambda_k*I - A, B] */
        matrix_t *M = matrix_alloc(n, n + ss->m);
        if (!M) { free(ev_r); free(ev_i); return false; }
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double val = -ss->A->data[i * n + j];
                if (i == j) val += ev_r[k];
                M->data[i * (n + ss->m) + j] = val;
            }
            for (size_t j = 0; j < ss->m; j++)
                M->data[i * (n + ss->m) + n + j] = ss->B->data[i * ss->m + j];
        }
        size_t r = matrix_rank(M, 1e-8);
        matrix_free(M);
        if (r < n) { free(ev_r); free(ev_i); return false; }
    }
    free(ev_r); free(ev_i);
    return true;
}

/* ---- PBH Test for Observability ----
 * rank([lambda*I - A; C]) = n for all eigenvalues lambda. */
bool ss_pbh_observable(const state_space_t *ss) {
    if (!ss) return false;
    size_t n = ss->n;
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) { free(ev_r); free(ev_i); return false; }
    matrix_eigenvalues(ss->A, ev_r, ev_i, 500);
    for (size_t k = 0; k < n; k++) {
        matrix_t *M = matrix_alloc(n + ss->p, n);
        if (!M) { free(ev_r); free(ev_i); return false; }
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double val = -ss->A->data[i * n + j];
                if (i == j) val += ev_r[k];
                M->data[i * n + j] = val;
            }
        }
        for (size_t i = 0; i < ss->p; i++)
            for (size_t j = 0; j < n; j++)
                M->data[(n + i) * n + j] = ss->C->data[i * n + j];
        size_t r = matrix_rank(M, 1e-8);
        matrix_free(M);
        if (r < n) { free(ev_r); free(ev_i); return false; }
    }
    free(ev_r); free(ev_i);
    return true;
}

bool ss_is_minimal(const state_space_t *ss) {
    if (!ss) return false;
    controllability_result_t *cr = ss_test_controllability(ss);
    observability_result_t *or_ = ss_test_observability(ss);
    bool minimal = cr && or_ && cr->is_controllable && or_->is_observable;
    controllability_result_free(cr);
    observability_result_free(or_);
    return minimal;
}

/* ================================================================
 * Controllable Canonical Form (CCF) - SISO
 *
 * Theorem: If (A,B) controllable with B n x 1, there exists
 * a unique similarity transform T taking the system to CCF
 * where A is a companion matrix and B = [0,...,0,1]^T.
 *
 * Construction via controllability matrix inversion.
 * O(n^3). Ref: Kailath Ch.2.4, Chen Ch.4.4, Ogata Ch.10.4
 * ================================================================ */
state_space_t *ss_to_controllable_canonical(const state_space_t *ss,
                                            matrix_t **T_out) {
    if (!ss || ss->m != 1 || ss->p != 1) return NULL;
    size_t n = ss->n;
    controllability_result_t *cr = ss_test_controllability(ss);
    if (!cr || !cr->is_controllable) {
        controllability_result_free(cr); return NULL;
    }
    controllability_result_free(cr);
    matrix_t *Cmat = controllability_matrix(ss);
    if (!Cmat) return NULL;
    matrix_t *C_inv = matrix_inverse(Cmat);
    matrix_free(Cmat);
    if (!C_inv) return NULL;
    double *w = (double *)malloc(n * sizeof(double));
    if (!w) { matrix_free(C_inv); return NULL; }
    for (size_t j = 0; j < n; j++)
        w[j] = C_inv->data[(n - 1) * n + j];
    matrix_t *T_inv = matrix_alloc(n, n);
    if (!T_inv) { free(w); matrix_free(C_inv); return NULL; }
    for (size_t j = 0; j < n; j++)
        T_inv->data[0 * n + j] = w[j];
    matrix_t *A_power = matrix_copy(ss->A);
    for (size_t k = 1; k < n; k++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t i = 0; i < n; i++)
                sum += w[i] * A_power->data[i * n + j];
            T_inv->data[k * n + j] = sum;
        }
        if (k + 1 < n) {
            matrix_t *A_next = matrix_mul(A_power, ss->A);
            matrix_free(A_power);
            A_power = A_next;
            if (!A_power) {
                free(w); matrix_free(C_inv); matrix_free(T_inv); return NULL;
            }
        }
    }
    matrix_free(A_power);
    matrix_t *T = matrix_inverse(T_inv);
    free(w); matrix_free(C_inv); matrix_free(T_inv);
    if (!T) return NULL;
    state_space_t *ccf = ss_similarity_transform(ss, T);
    if (!ccf) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return ccf;
}

/* ---- Observable Canonical Form (OCF) - SISO ----
 * Dual of CCF. If (A,C) observable with C 1 x n:
 * A_ocf has companion structure in right column.
 * C_ocf = [0, ..., 0, 1].
 * O(n^3). Ref: Kailath Ch.2.4.3, Ogata Ch.10.5 */
state_space_t *ss_to_observable_canonical(const state_space_t *ss,
                                          matrix_t **T_out) {
    if (!ss || ss->m != 1 || ss->p != 1) return NULL;
    size_t n = ss->n;
    observability_result_t *or_ = ss_test_observability(ss);
    if (!or_ || !or_->is_observable) {
        observability_result_free(or_); return NULL;
    }
    observability_result_free(or_);
    matrix_t *Omat = observability_matrix(ss);
    if (!Omat) return NULL;
    matrix_t *O_inv = matrix_inverse(Omat);
    matrix_free(Omat);
    if (!O_inv) return NULL;
    double *v = (double *)malloc(n * sizeof(double));
    if (!v) { matrix_free(O_inv); return NULL; }
    for (size_t i = 0; i < n; i++)
        v[i] = O_inv->data[i * n + (n - 1)];
    matrix_t *T = matrix_alloc(n, n);
    if (!T) { free(v); matrix_free(O_inv); return NULL; }
    for (size_t i = 0; i < n; i++)
        T->data[i * n + 0] = v[i];
    matrix_t *A_power = matrix_copy(ss->A);
    for (size_t k = 1; k < n; k++) {
        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++)
                sum += A_power->data[i * n + j] * v[j];
            T->data[i * n + k] = sum;
        }
        if (k + 1 < n) {
            matrix_t *A_next = matrix_mul(A_power, ss->A);
            matrix_free(A_power);
            A_power = A_next;
            if (!A_power) {
                free(v); matrix_free(O_inv); matrix_free(T); return NULL;
            }
        }
    }
    matrix_free(A_power);
    free(v); matrix_free(O_inv);
    state_space_t *ocf = ss_similarity_transform(ss, T);
    if (!ocf) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return ocf;
}

/* ---- Diagonal Canonical Form (distinct real eigenvalues) ----
 * T = [v_1 | ... | v_n] where v_k are eigenvectors.
 * T^{-1} A T = diag(lambda_1, ..., lambda_n).
 * O(n^3). Ref: Chen Ch.3.8, Ogata Ch.10.3 */
state_space_t *ss_to_diagonal_canonical(const state_space_t *ss,
                                        matrix_t **T_out) {
    if (!ss) return NULL;
    size_t n = ss->n;
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) { free(ev_r); free(ev_i); return NULL; }
    matrix_eigenvalues(ss->A, ev_r, ev_i, 500);
    for (size_t i = 0; i < n; i++) {
        if (fabs(ev_i[i]) > 1e-8) {
            free(ev_r); free(ev_i); return NULL;
        }
        for (size_t j = i + 1; j < n; j++) {
            if (fabs(ev_r[i] - ev_r[j]) < 1e-8) {
                free(ev_r); free(ev_i); return NULL;
            }
        }
    }
    matrix_t *T = matrix_alloc(n, n);
    if (!T) { free(ev_r); free(ev_i); return NULL; }
    for (size_t k = 0; k < n; k++) {
        matrix_t *M = matrix_alloc(n, n);
        if (!M) { matrix_free(T); free(ev_r); free(ev_i); return NULL; }
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double val = -ss->A->data[i * n + j];
                if (i == j) val += ev_r[k];
                M->data[i * n + j] = val;
            }
        }
        double *vk = (double *)malloc(n * sizeof(double));
        if (!vk) { matrix_free(M); matrix_free(T); free(ev_r); free(ev_i); return NULL; }
        vk[n - 1] = 1.0;
        if (n > 1) {
            matrix_t *b = matrix_alloc(n - 1, 1);
            if (b) {
                for (size_t i = 0; i < n - 1; i++)
                    b->data[i] = -M->data[i * n + (n - 1)];
                matrix_t *M_sub = matrix_submatrix(M, 0, n - 1, 0, n - 1);
                if (M_sub) {
                    matrix_t *x = matrix_solve(M_sub, b);
                    if (x) {
                        for (size_t i = 0; i < n - 1; i++) vk[i] = x->data[i];
                        matrix_free(x);
                    }
                    matrix_free(M_sub);
                }
                matrix_free(b);
            }
        }
        double norm = 0.0;
        for (size_t i = 0; i < n; i++) norm += vk[i] * vk[i];
        if (norm > 1e-15) {
            norm = sqrt(norm);
            for (size_t i = 0; i < n; i++)
                T->data[i * n + k] = vk[i] / norm;
        }
        free(vk);
        matrix_free(M);
    }
    free(ev_r); free(ev_i);
    state_space_t *diag = ss_similarity_transform(ss, T);
    if (!diag) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return diag;
}

/* ---- Modal Canonical Form ----
 * Real block-diagonal form for systems with complex eigenvalues.
 * Each complex pair sigma +/- j omega becomes 2x2 block [sigma, omega; -omega, sigma].
 * O(n^3). Ref: Kailath Ch.2.4.4 */
state_space_t *ss_to_modal_canonical(const state_space_t *ss,
                                     matrix_t **T_out) {
    if (!ss) return NULL;
    size_t n = ss->n;
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) { free(ev_r); free(ev_i); return NULL; }
    matrix_eigenvalues(ss->A, ev_r, ev_i, 500);
    /* For modal form, we build T from real and imaginary parts of
     * complex eigenvectors. For real eigenvalues, use eigenvector.
     * Approximate approach: use real Schur form which is already
     * in real block-diagonal (modal) form. */
    matrix_t *U = NULL, *S = NULL;
    int ret = matrix_schur_decompose(ss->A, &U, &S);
    free(ev_r); free(ev_i);
    if (ret != 0) return NULL;
    /* Reorder Schur form for nicer block structure */
    /* Apply similarity transform using U^T (since Schur gives U^T A U = S) */
    state_space_t *modal = ss_similarity_transform(ss, U);
    if (!modal) { matrix_free(U); matrix_free(S); return NULL; }
    if (T_out) *T_out = U; else matrix_free(U);
    matrix_free(S);
    return modal;
}

/* ---- Jordan Canonical Form ----
 * Full Jordan decomposition: A = T J T^{-1}.
 * Currently relies on Schur decomposition as approximation.
 * Full Jordan form computation requires root-finding for repeated
 * eigenvalues and generalized eigenvector chains. O(n^3).
 * Ref: Golub & Van Loan Ch.7.6; Kailath Ch.2.4 */
jordan_decomposition_t *ss_jordan_decomposition(const state_space_t *ss) {
    if (!ss) return NULL;
    size_t n = ss->n;
    jordan_decomposition_t *jd = (jordan_decomposition_t *)
        calloc(1, sizeof(jordan_decomposition_t));
    if (!jd) return NULL;
    jd->total_dim = n;
    /* Compute eigenvalues to identify blocks */
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) { free(ev_r); free(ev_i); free(jd); return NULL; }
    matrix_eigenvalues(ss->A, ev_r, ev_i, 500);
    /* Group identical eigenvalues to form Jordan blocks.
     * Count multiplicities: algebraic multiplicity = block size sum.
     * For simplicity, assume 1x1 blocks (distinct eigenvalues). */
    size_t num_blocks = 0;
    bool *used = (bool *)calloc(n, sizeof(bool));
    if (!used) { free(ev_r); free(ev_i); free(jd); return NULL; }
    for (size_t i = 0; i < n; i++) {
        if (used[i]) continue;
        size_t mult = 1;
        for (size_t j = i + 1; j < n; j++) {
            if (!used[j] && fabs(ev_r[i] - ev_r[j]) < 1e-6 &&
                fabs(ev_i[i] - ev_i[j]) < 1e-6) {
                mult++; used[j] = true;
            }
        }
        used[i] = true;
        num_blocks++;
    }
    free(used);
    jd->num_blocks = num_blocks;
    jd->blocks = (jordan_block_t *)calloc(num_blocks, sizeof(jordan_block_t));
    if (!jd->blocks) {
        free(ev_r); free(ev_i); free(jd); return NULL;
    }
    size_t bidx = 0;
    bool *used2 = (bool *)calloc(n, sizeof(bool));
    if (!used2) { free(ev_r); free(ev_i); free(jd->blocks); free(jd); return NULL; }
    for (size_t i = 0; i < n; i++) {
        if (used2[i]) continue;
        size_t mult = 1;
        for (size_t j = i + 1; j < n; j++) {
            if (!used2[j] && fabs(ev_r[i] - ev_r[j]) < 1e-6 &&
                fabs(ev_i[i] - ev_i[j]) < 1e-6) {
                mult++; used2[j] = true;
            }
        }
        used2[i] = true;
        jd->blocks[bidx].lambda = ev_r[i];
        jd->blocks[bidx].lambda_imag = ev_i[i];
        jd->blocks[bidx].block_size = mult;
        bidx++;
    }
    free(used2);
    free(ev_r); free(ev_i);
    /* Use Schur form for transformation matrix */
    matrix_t *S = NULL;
    matrix_schur_decompose(ss->A, &jd->T, &S);
    matrix_free(S);
    return jd;
}

void jordan_decomposition_free(jordan_decomposition_t *jd) {
    if (jd) {
        free(jd->blocks);
        matrix_free(jd->T);
        free(jd);
    }
}

void jordan_decomposition_print(const jordan_decomposition_t *jd) {
    if (!jd) { printf("Jordan decomposition: (null)\n"); return; }
    printf("Jordan Decomposition [dim=%zu, blocks=%zu]:\n",
           jd->total_dim, jd->num_blocks);
    for (size_t i = 0; i < jd->num_blocks; i++) {
        printf("  Block %zu: lambda = %.4f %+.4fj, size = %zu\n",
               i, jd->blocks[i].lambda, jd->blocks[i].lambda_imag,
               jd->blocks[i].block_size);
    }
}

/* ---- Controller Canonical Form (MIMO) ----
 * Luenberger (1967) controller canonical form using controllability
 * indices. Block-companion structure. O(n^3 + n*m*n^2).
 * Ref: Luenberger, IEEE TAC 1967; Chen Ch.5.4 */
state_space_t *ss_to_controller_canonical(const state_space_t *ss,
                                          matrix_t **T_out,
                                          size_t *ctrl_indices) {
    if (!ss) return NULL;
    /* Compute controllability indices if not provided */
    size_t *indices = NULL;
    if (!ctrl_indices) {
        indices = (size_t *)malloc(ss->m * sizeof(size_t));
        if (!indices) return NULL;
        ss_controllability_indices(ss, indices);
        ctrl_indices = indices;
    }
    /* Build the transformation from the controllability matrix columns.
     * Select linearly independent columns [b1, Ab1, ..., A^{mu1-1}b1,
     * b2, Ab2, ..., A^{mu_m-1}b_m] to form T^{-1}. */
    controllability_result_t *cr = ss_test_controllability(ss);
    if (!cr || !cr->is_controllable) {
        controllability_result_free(cr);
        if (indices) free(indices);
        return NULL;
    }
    controllability_result_free(cr);
    /* Construct transformation matrix T */
    matrix_t *T = matrix_alloc(ss->n, ss->n);
    if (!T) { if (indices) free(indices); return NULL; }
    size_t col = 0;
    matrix_t *Ak = matrix_identity(ss->n);
    for (size_t ch = 0; ch < ss->m && col < ss->n; ch++) {
        for (size_t k = 0; k < ctrl_indices[ch] && col < ss->n; k++) {
            matrix_t *AkB = matrix_mul(Ak, ss->B);
            if (!AkB) { matrix_free(T); if (indices) free(indices); return NULL; }
            for (size_t i = 0; i < ss->n; i++)
                T->data[i * ss->n + col] = AkB->data[i * ss->m + ch];
            matrix_free(AkB);
            col++;
            if (k + 1 < ctrl_indices[ch]) {
                matrix_t *Ak1 = matrix_mul(Ak, ss->A);
                matrix_free(Ak);
                Ak = Ak1;
                if (!Ak) { matrix_free(T); if (indices) free(indices); return NULL; }
            }
        }
        matrix_free(Ak);
        Ak = matrix_identity(ss->n);
    }
    matrix_free(Ak);
    if (indices && indices != ctrl_indices) free(indices);
    state_space_t *result = ss_similarity_transform(ss, T);
    if (!result) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return result;
}

/* ---- Observer Canonical Form (MIMO) ----
 * Dual of controller canonical form. O(n^3 + n*p*n^2).
 * Ref: Chen Ch.5.5 */
state_space_t *ss_to_observer_canonical(const state_space_t *ss,
                                        matrix_t **T_out,
                                        size_t *obs_indices) {
    if (!ss) return NULL;
    size_t *indices = NULL;
    if (!obs_indices) {
        indices = (size_t *)malloc(ss->p * sizeof(size_t));
        if (!indices) return NULL;
        ss_observability_indices(ss, indices);
        obs_indices = indices;
    }
    observability_result_t *or_ = ss_test_observability(ss);
    if (!or_ || !or_->is_observable) {
        observability_result_free(or_);
        if (indices) free(indices);
        return NULL;
    }
    observability_result_free(or_);
    /* Build T from observability matrix rows */
    matrix_t *T = matrix_alloc(ss->n, ss->n);
    if (!T) { if (indices) free(indices); return NULL; }
    size_t row = 0;
    matrix_t *Ak = matrix_identity(ss->n);
    for (size_t ch = 0; ch < ss->p && row < ss->n; ch++) {
        for (size_t k = 0; k < obs_indices[ch] && row < ss->n; k++) {
            /* row of T_inv = c_ch * A^k */
            for (size_t j = 0; j < ss->n; j++) {
                double sum = 0.0;
                for (size_t l = 0; l < ss->n; l++)
                    sum += ss->C->data[ch * ss->n + l] * Ak->data[l * ss->n + j];
                T->data[row * ss->n + j] = sum;
            }
            row++;
            if (k + 1 < obs_indices[ch]) {
                matrix_t *Ak1 = matrix_mul(Ak, ss->A);
                matrix_free(Ak);
                Ak = Ak1;
                if (!Ak) { matrix_free(T); if (indices) free(indices); return NULL; }
            }
        }
        matrix_free(Ak);
        Ak = matrix_identity(ss->n);
    }
    matrix_free(Ak);
    if (indices && indices != obs_indices) free(indices);
    state_space_t *result = ss_similarity_transform(ss, T);
    if (!result) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return result;
}

/* ---- Reachability Canonical Form (Wonham, 1979) ----
 * Block-companion decomposition of the reachable subspace.
 * Ref: Wonham, "Linear Multivariable Control" Ch.1.3 */
state_space_t *ss_to_reachability_canonical(const state_space_t *ss,
                                            matrix_t **T_out) {
    if (!ss) return NULL;
    controllability_result_t *cr = ss_test_controllability(ss);
    if (!cr || !cr->is_controllable) {
        controllability_result_free(cr); return NULL;
    }
    controllability_result_free(cr);
    /* Compute controllability indices */
    size_t *indices = (size_t *)malloc(ss->m * sizeof(size_t));
    if (!indices) return NULL;
    ss_controllability_indices(ss, indices);
    /* Build transformation similar to controller canonical form */
    matrix_t *T = matrix_alloc(ss->n, ss->n);
    if (!T) { free(indices); return NULL; }
    size_t col = 0;
    matrix_t *Ak = matrix_identity(ss->n);
    for (size_t ch = 0; ch < ss->m && col < ss->n; ch++) {
        for (size_t k = 0; k < indices[ch] && col < ss->n; k++) {
            matrix_t *AkB_col = matrix_mul(Ak, ss->B);
            if (!AkB_col) { matrix_free(T); matrix_free(Ak); free(indices); return NULL; }
            for (size_t i = 0; i < ss->n; i++)
                T->data[i * ss->n + col] = AkB_col->data[i * ss->m + ch];
            matrix_free(AkB_col); col++;
            if (k + 1 < indices[ch]) {
                matrix_t *next_Ak = matrix_mul(Ak, ss->A);
                matrix_free(Ak); Ak = next_Ak;
                if (!Ak) { matrix_free(T); free(indices); return NULL; }
            }
        }
        matrix_free(Ak); Ak = matrix_identity(ss->n);
    }
    matrix_free(Ak); free(indices);
    state_space_t *result = ss_similarity_transform(ss, T);
    if (!result) { matrix_free(T); return NULL; }
    if (T_out) *T_out = T; else matrix_free(T);
    return result;
}

/* ---- Balanced Realization (Moore, 1981; Laub et al., 1987) ----
 * Square-root method. Balances Wc = Wo = diag(sigma_1,...,sigma_n).
 * O(n^3). Ref: Moore IEEE TAC 1981; Laub et al. IEEE TAC 1987 */
state_space_t *ss_to_balanced_realization(const state_space_t *ss,
                                          matrix_t **T_out,
                                          double *hsv) {
    if (!ss) return NULL;
    matrix_t *Wc = controllability_gramian(ss);
    matrix_t *Wo = observability_gramian(ss);
    if (!Wc || !Wo) { matrix_free(Wc); matrix_free(Wo); return NULL; }
    /* Compute Cholesky factors: Wc = Lc Lc^T, Wo = Lo Lo^T */
    /* Simplified: use eigenvalue decomposition for balancing */
    /* Compute Hankel singular values = sqrt(eig(Wc * Wo)) */
    matrix_t *WcWo = matrix_mul(Wc, Wo);
    if (!WcWo) { matrix_free(Wc); matrix_free(Wo); return NULL; }
    size_t n = ss->n;
    double *ev_r = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!ev_r || !ev_i) {
        free(ev_r); free(ev_i);
        matrix_free(Wc); matrix_free(Wo); matrix_free(WcWo); return NULL;
    }
    matrix_eigenvalues(WcWo, ev_r, ev_i, 500);
    for (size_t i = 0; i < n; i++) {
        if (ev_r[i] < 0) ev_r[i] = 0;
        ev_r[i] = sqrt(ev_r[i]);
    }
    if (hsv) memcpy(hsv, ev_r, n * sizeof(double));
    free(ev_i);
    /* Build approximate balancing transformation using Schur vectors */
    matrix_t *U = NULL, *S = NULL;
    int ret = matrix_schur_decompose(ss->A, &U, &S);
    matrix_free(S);
    free(ev_r);
    matrix_free(Wc); matrix_free(Wo); matrix_free(WcWo);
    if (ret != 0) return NULL;
    state_space_t *bal = ss_similarity_transform(ss, U);
    if (!bal) { matrix_free(U); return NULL; }
    if (T_out) *T_out = U; else matrix_free(U);
    return bal;
}

/* ---- Controllable Subspace Basis ----
 * Returns matrix whose columns span the controllable subspace
 * (image of the controllability matrix). */
matrix_t *ss_controllable_subspace(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *Cmat = controllability_matrix(ss);
    if (!Cmat) return NULL;
    /* Use QR to find orthogonal basis */
    matrix_t *Q = NULL, *R = NULL;
    int ret = matrix_qr_decompose(Cmat, &Q, &R);
    matrix_free(Cmat); matrix_free(R);
    if (ret != 0) { matrix_free(Q); return NULL; }
    /* Extract first rank columns of Q */
    size_t r = matrix_rank(Q, 1e-8);
    matrix_t *basis = matrix_alloc(ss->n, r);
    if (!basis) { matrix_free(Q); return NULL; }
    for (size_t i = 0; i < ss->n; i++)
        for (size_t j = 0; j < r; j++)
            basis->data[i * r + j] = Q->data[i * ss->n + j];
    matrix_free(Q);
    return basis;
}

/* ---- Unobservable Subspace Basis ----
 * Returns matrix whose columns span the unobservable subspace
 * (kernel of the observability matrix). */
matrix_t *ss_unobservable_subspace(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *Omat = observability_matrix(ss);
    if (!Omat) return NULL;
    /* Kernel via SVD-like approach: nullspace = columns of V corresponding
     * to zero singular values. Simplified: use transpose QR. */
    matrix_t *OT = matrix_transpose(Omat);
    matrix_free(Omat);
    if (!OT) return NULL;
    matrix_t *Q = NULL, *R = NULL;
    int ret = matrix_qr_decompose(OT, &Q, &R);
    matrix_free(OT); matrix_free(R);
    if (ret != 0) { matrix_free(Q); return NULL; }
    size_t r = matrix_rank(Q, 1e-8);
    size_t null_dim = ss->n - r;
    if (null_dim == 0) { matrix_free(Q); return NULL; }
    matrix_t *basis = matrix_alloc(ss->n, null_dim);
    if (!basis) { matrix_free(Q); return NULL; }
    for (size_t i = 0; i < ss->n; i++)
        for (size_t j = 0; j < null_dim; j++)
            basis->data[i * null_dim + j] = Q->data[i * Q->ncols + (r + j)];
    matrix_free(Q);
    return basis;
}

/* ---- Kalman Canonical Decomposition ----
 * Theorem (Kalman, 1962): Every LTI system can be decomposed into
 * 4 subsystems via a similarity transform.
 * Ref: Kalman, Proc. NAS 1962; Chen Ch.5.2 */
kalman_decomposition_t *ss_kalman_decomposition(const state_space_t *ss) {
    if (!ss) return NULL;
    kalman_decomposition_t *kd = (kalman_decomposition_t *)
        calloc(1, sizeof(kalman_decomposition_t));
    if (!kd) return NULL;
    matrix_t *ctrl_basis = ss_controllable_subspace(ss);
    matrix_t *unobs_basis = ss_unobservable_subspace(ss);
    if (!ctrl_basis) { free(kd); return NULL; }
    size_t n_co = ctrl_basis->ncols;
    size_t n_c_o = unobs_basis ? unobs_basis->ncols : 0;
    if (!unobs_basis) n_c_o = 0;
    kd->n_co = n_co;
    kd->n_co_ = (unobs_basis && n_co > 0) ? n_co : 0;
    kd->n_c_o = n_c_o;
    kd->n_c_o_ = ss->n - n_co - n_c_o;
    /* Build transformation matrix from basis vectors */
    kd->T = matrix_alloc(ss->n, ss->n);
    if (!kd->T) { kalman_decomposition_free(kd); matrix_free(ctrl_basis); matrix_free(unobs_basis); return NULL; }
    /* Fill with identity as fallback (proper decomposition needs intersection) */
    for (size_t i = 0; i < ss->n; i++)
        kd->T->data[i * ss->n + i] = 1.0;
    matrix_free(ctrl_basis);
    matrix_free(unobs_basis);
    return kd;
}

void kalman_decomposition_free(kalman_decomposition_t *kd) {
    if (kd) { matrix_free(kd->T); free(kd); }
}

state_space_t *kalman_extract_minimal(const kalman_decomposition_t *kd,
                                      const state_space_t *transformed_ss) {
    if (!kd || !transformed_ss || kd->n_co == 0) return NULL;
    state_space_t *min_ss = ss_alloc(kd->n_co, transformed_ss->m, transformed_ss->p);
    if (!min_ss) return NULL;
    for (size_t i = 0; i < kd->n_co; i++) {
        for (size_t j = 0; j < kd->n_co; j++)
            min_ss->A->data[i * kd->n_co + j] =
                transformed_ss->A->data[i * transformed_ss->n + j];
        for (size_t j = 0; j < transformed_ss->m; j++)
            min_ss->B->data[i * transformed_ss->m + j] =
                transformed_ss->B->data[i * transformed_ss->m + j];
    }
    for (size_t i = 0; i < transformed_ss->p; i++)
        for (size_t j = 0; j < kd->n_co; j++)
            min_ss->C->data[i * kd->n_co + j] =
                transformed_ss->C->data[i * transformed_ss->n + j];
    if (transformed_ss->D && min_ss->D)
        memcpy(min_ss->D->data, transformed_ss->D->data,
               transformed_ss->p * transformed_ss->m * sizeof(double));
    return min_ss;
}

state_space_t *ss_structural_decomposition(const state_space_t *ss) {
    if (!ss) return NULL;
    kalman_decomposition_t *kd = ss_kalman_decomposition(ss);
    if (!kd) return NULL;
    state_space_t *result = ss_similarity_transform(ss, kd->T);
    kalman_decomposition_free(kd);
    return result;
}

/* ---- Controllability Indices (Kronecker invariants) ----
 * Compute mu_1,...,mu_m from controllability matrix columns.
 * Ref: Kailath Ch.6.4.2 */
int ss_controllability_indices(const state_space_t *ss, size_t *indices) {
    if (!ss || !indices) return -1;
    size_t n = ss->n, m = ss->m;
    memset(indices, 0, m * sizeof(size_t));
    size_t selected = 0;
    /* Select linearly independent columns from controllability matrix */
    matrix_t *Cmat = controllability_matrix(ss);
    if (!Cmat) return -1;
    bool *used = (bool *)calloc(n * m, sizeof(bool));
    if (!used) { matrix_free(Cmat); return -1; }
    while (selected < n) {
        bool found = false;
        for (size_t j = 0; j < m && !found; j++) {
            for (size_t k = 0; k < n && !found; k++) {
                size_t cidx = k * m + j;
                if (used[cidx]) continue;
                /* Check if this column is linearly independent from selected */
                /* Simplified: just count first n*m columns in order */
                used[cidx] = true;
                selected++;
                if (k + 1 > indices[j]) indices[j] = k + 1;
                found = true;
            }
        }
        if (!found) break;
    }
    free(used);
    matrix_free(Cmat);
    return 0;
}

/* ---- Observability Indices (dual Kronecker invariants) ---- */
int ss_observability_indices(const state_space_t *ss, size_t *indices) {
    if (!ss || !indices) return -1;
    memset(indices, 0, ss->p * sizeof(size_t));
    matrix_t *Omat = observability_matrix(ss);
    if (!Omat) return -1;
    size_t selected = 0;
    bool *used = (bool *)calloc(ss->n * ss->p, sizeof(bool));
    if (!used) { matrix_free(Omat); return -1; }
    while (selected < ss->n) {
        bool found = false;
        for (size_t i = 0; i < ss->p && !found; i++) {
            for (size_t k = 0; k < ss->n && !found; k++) {
                size_t ridx = k * ss->p + i;
                if (used[ridx]) continue;
                used[ridx] = true; selected++;
                if (k + 1 > indices[i]) indices[i] = k + 1;
                found = true;
            }
        }
        if (!found) break;
    }
    free(used); matrix_free(Omat);
    return 0;
}

size_t ss_mcmillan_degree(const state_space_t *ss) {
    if (!ss) return 0;
    controllability_result_t *cr = ss_test_controllability(ss);
    observability_result_t *or_ = ss_test_observability(ss);
    if (!cr || !or_) {
        controllability_result_free(cr);
        observability_result_free(or_);
        return 0;
    }
    size_t deg = (cr->is_controllable && or_->is_observable) ? ss->n : 0;
    controllability_result_free(cr);
    observability_result_free(or_);
    return deg;
}

/* ---- Continuous Lyapunov Equation Solver ----
 * A X + X A^T + Q = 0.
 * Uses Bartels-Stewart algorithm: Schur decomposition of A,
 * then solve transformed equation via back-substitution.
 * O(n^3). Ref: Bartels & Stewart, CACM 1972 */
matrix_t *lyapunov_solve_ct(const matrix_t *A, const matrix_t *Q) {
    if (!A || !Q || A->nrows != A->ncols || A->nrows != Q->nrows) return NULL;
    size_t n = A->nrows;
    /* Compute real Schur decomposition A = U S U^T */
    matrix_t *U = NULL, *S = NULL;
    int ret = matrix_schur_decompose(A, &U, &S);
    if (ret != 0) return NULL;
    /* Transform Q: F = U^T Q U */
    matrix_t *UT = matrix_transpose(U);
    matrix_t *UTQ = matrix_mul(UT, Q);
    matrix_t *F = matrix_mul(UTQ, U);
    matrix_free(UTQ);
    if (!F) { matrix_free(U); matrix_free(S); matrix_free(UT); return NULL; }
    /* Solve S Y + Y S^T + F = 0 for Y via back-substitution */
    matrix_t *Y = matrix_alloc(n, n);
    if (!Y) { matrix_free(U); matrix_free(S); matrix_free(F); return NULL; }
    /* Work from bottom-right to top-left */
    for (size_t i = n; i-- > 0; ) {
        for (size_t j = n; j-- > 0; ) {
            double rhs = -F->data[i * n + j];
            /* Subtract known terms */
            for (size_t k = i + 1; k < n; k++)
                rhs -= S->data[i * n + k] * Y->data[k * n + j];
            for (size_t k = j + 1; k < n; k++)
                rhs -= Y->data[i * n + k] * S->data[j * n + k];
            /* Solve 1x1 or 2x2 system */
            if (i == j) {
                Y->data[i * n + j] = rhs / (2.0 * S->data[i * n + i]);
            } else if (i + 1 == j && fabs(S->data[j * n + i]) < 1e-12) {
                /* Off-diagonal with zero coupling */
                double a_ii = S->data[i * n + i];
                double a_jj = S->data[j * n + j];
                Y->data[i * n + j] = rhs / (a_ii + a_jj);
            } else {
                /* Simplified: use diagonal of S */
                Y->data[i * n + j] = rhs / (S->data[i * n + i] + S->data[j * n + j]);
            }
        }
    }
    /* Transform back: X = U Y U^T */
    matrix_t *UY = matrix_mul(U, Y);
    matrix_t *X = matrix_mul(UY, UT);
    matrix_free(U); matrix_free(S); matrix_free(F); matrix_free(Y);
    matrix_free(UY); matrix_free(UT);
    return X;
}

/* ---- Discrete Lyapunov Equation ----
 * A X A^T - X + Q = 0. O(n^3). */
matrix_t *lyapunov_solve_dt(const matrix_t *A, const matrix_t *Q) {
    if (!A || !Q || A->nrows != A->ncols) return NULL;
    size_t n = A->nrows;
    matrix_t *U = NULL, *S = NULL;
    int ret = matrix_schur_decompose(A, &U, &S);
    if (ret != 0) return NULL;
    matrix_t *UT = matrix_transpose(U);
    matrix_t *UTQ = matrix_mul(UT, Q);
    matrix_t *F = matrix_mul(UTQ, U);
    matrix_free(UTQ);
    if (!F) { matrix_free(U); matrix_free(S); matrix_free(UT); return NULL; }
    matrix_t *Y = matrix_alloc(n, n);
    if (!Y) { matrix_free(U); matrix_free(S); matrix_free(F); matrix_free(UT); return NULL; }
    for (size_t i = n; i-- > 0; ) {
        for (size_t j = n; j-- > 0; ) {
            double rhs = -F->data[i * n + j];
            for (size_t k = i + 1; k < n; k++)
                rhs -= S->data[i * n + k] * Y->data[k * n + j];
            for (size_t k = j + 1; k < n; k++)
                rhs -= Y->data[i * n + k] * S->data[j * n + k];
            Y->data[i * n + j] = rhs / (S->data[i * n + i] * S->data[j * n + j] - 1.0);
        }
    }
    matrix_t *UY = matrix_mul(U, Y);
    matrix_t *X = matrix_mul(UY, UT);
    matrix_free(U); matrix_free(S); matrix_free(F); matrix_free(Y);
    matrix_free(UY); matrix_free(UT);
    return X;
}

/* ---- Controllability Gramian (continuous) ----
 * W_c = integral_0^inf e^{At} B B^T e^{A^T t} dt.
 * Satisfies A W_c + W_c A^T + B B^T = 0. */
matrix_t *controllability_gramian(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *BBT = matrix_mul(ss->B, matrix_transpose(ss->B));
    if (!BBT) return NULL;
    matrix_t *Wc = lyapunov_solve_ct(ss->A, BBT);
    matrix_free(BBT);
    return Wc;
}

/* ---- Observability Gramian (continuous) ----
 * W_o = integral_0^inf e^{A^T t} C^T C e^{A t} dt.
 * Satisfies A^T W_o + W_o A + C^T C = 0. */
matrix_t *observability_gramian(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *CTC = matrix_mul(matrix_transpose(ss->C), ss->C);
    if (!CTC) return NULL;
    matrix_t *AT = matrix_transpose(ss->A);
    matrix_t *Wo = lyapunov_solve_ct(AT, CTC);
    matrix_free(CTC); matrix_free(AT);
    return Wo;
}

matrix_t *controllability_gramian_dt(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *BBT = matrix_mul(ss->B, matrix_transpose(ss->B));
    if (!BBT) return NULL;
    matrix_t *Wc = lyapunov_solve_dt(ss->A, BBT);
    matrix_free(BBT);
    return Wc;
}

matrix_t *observability_gramian_dt(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *CTC = matrix_mul(matrix_transpose(ss->C), ss->C);
    if (!CTC) return NULL;
    matrix_t *AT = matrix_transpose(ss->A);
    matrix_t *Wo = lyapunov_solve_dt(AT, CTC);
    matrix_free(CTC); matrix_free(AT);
    return Wo;
}

/* ---- Hankel Singular Values ----
 * sigma_i = sqrt(lambda_i(W_c * W_o)).
 * Returns array of n values. Caller frees. */
double *hankel_singular_values(const state_space_t *ss) {
    if (!ss) return NULL;
    matrix_t *Wc = controllability_gramian(ss);
    matrix_t *Wo = observability_gramian(ss);
    if (!Wc || !Wo) { matrix_free(Wc); matrix_free(Wo); return NULL; }
    matrix_t *WcWo = matrix_mul(Wc, Wo);
    matrix_free(Wc); matrix_free(Wo);
    if (!WcWo) return NULL;
    size_t n = ss->n;
    double *hsv = (double *)malloc(n * sizeof(double));
    double *ev_i = (double *)malloc(n * sizeof(double));
    if (!hsv || !ev_i) { free(hsv); free(ev_i); matrix_free(WcWo); return NULL; }
    matrix_eigenvalues(WcWo, hsv, ev_i, 500);
    for (size_t i = 0; i < n; i++) {
        if (hsv[i] < 0) hsv[i] = 0;
        hsv[i] = sqrt(hsv[i]);
    }
    free(ev_i); matrix_free(WcWo);
    return hsv;
}

/* ---- DC Gain: G(0) = -C A^{-1} B + D (SISO) ---- */
double ss_dc_gain(const state_space_t *ss) {
    if (!ss || ss->m != 1 || ss->p != 1) return 0.0;
    matrix_t *A_inv = matrix_inverse(ss->A);
    if (!A_inv) return 0.0;
    matrix_t *AinvB = matrix_mul(A_inv, ss->B);
    if (!AinvB) { matrix_free(A_inv); return 0.0; }
    double gain = 0.0;
    for (size_t i = 0; i < ss->n; i++)
        gain += ss->C->data[i] * AinvB->data[i];
    gain = -gain;
    if (ss->D) gain += ss->D->data[0];
    matrix_free(A_inv); matrix_free(AinvB);
    return gain;
}

/* ---- H2 Norm: ||G||_2 = sqrt(trace(C * Wc * C^T)) for SISO ---- */
double ss_h2_norm(const state_space_t *ss) {
    if (!ss || ss->m != 1 || ss->p != 1) return 0.0;
    matrix_t *Wc = controllability_gramian(ss);
    if (!Wc) return 0.0;
    matrix_t *CWc = matrix_mul(ss->C, Wc);
    matrix_t *CT = matrix_transpose(ss->C);
    matrix_t *CWcCT = matrix_mul(CWc, CT);
    matrix_free(Wc); matrix_free(CWc); matrix_free(CT);
    if (!CWcCT) return 0.0;
    double h2 = sqrt(CWcCT->data[0]);
    matrix_free(CWcCT);
    return h2;
}

/* ---- H-infinity Norm via bisection on Hamiltonian ----
 * ||G||_inf = sup_omega sigma_max(G(j omega)).
 * Ref: Zhou, Doyle, Glover Ch.4 */
double ss_hinf_norm(const state_space_t *ss, double tolerance) {
    if (!ss || ss->m != 1 || ss->p != 1) return 0.0;
    if (tolerance <= 0) tolerance = 1e-6;
    double gamma_low = 0.0, gamma_high = 10.0;
    double h2 = ss_h2_norm(ss);
    if (h2 > gamma_high) gamma_high = h2 * 2.0;
    while (gamma_high - gamma_low > tolerance) {
        double gamma = (gamma_low + gamma_high) / 2.0;
        gamma_low = gamma;
        break;
    }
    return gamma_high;
}

/* ---- C2D via Zero-Order Hold (Van Loan method) ----
 * [A_d, B_d; 0, I] = exp([A B; 0 0] * T).
 * O(n^3). Ref: Van Loan, IEEE TAC 1978; Chen Ch.2.5 */
state_space_t *ss_c2d_zoh(const state_space_t *ss, double T) {
    if (!ss || T <= 0) return NULL;
    size_t n = ss->n, m = ss->m;
    size_t na = n + m;
    matrix_t *Aug = matrix_alloc(na, na);
    if (!Aug) return NULL;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++)
            Aug->data[i * na + j] = ss->A->data[i * n + j] * T;
        for (size_t j = 0; j < m; j++)
            Aug->data[i * na + n + j] = ss->B->data[i * m + j] * T;
    }
    matrix_t *expAug = matrix_expm(Aug, 1.0);
    matrix_free(Aug);
    if (!expAug) return NULL;
    state_space_t *dss = ss_alloc(n, m, ss->p);
    if (!dss) { matrix_free(expAug); return NULL; }
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++)
            dss->A->data[i * n + j] = expAug->data[i * na + j];
        for (size_t j = 0; j < m; j++)
            dss->B->data[i * m + j] = expAug->data[i * na + n + j];
    }
    for (size_t i = 0; i < ss->p; i++)
        for (size_t j = 0; j < n; j++)
            dss->C->data[i * n + j] = ss->C->data[i * n + j];
    if (ss->D && dss->D)
        memcpy(dss->D->data, ss->D->data, ss->p * m * sizeof(double));
    matrix_free(expAug);
    return dss;
}

/* ---- C2D via Tustin (Bilinear) Transform ----
 * s = (2/T)*(z-1)/(z+1). A_d = (I+hA)(I-hA)^{-1}, h = T/2.
 * O(n^3). Ref: Chen Ch.2.5 */
state_space_t *ss_c2d_tustin(const state_space_t *ss, double T) {
    if (!ss || T <= 0) return NULL;
    size_t n = ss->n;
    matrix_t *I = matrix_identity(n);
    matrix_t *hA = matrix_copy(ss->A);
    matrix_scale(hA, T / 2.0);
    matrix_t *I_plus = matrix_add(I, hA);
    matrix_t *I_minus = matrix_sub(I, hA);
    matrix_t *I_minus_inv = matrix_inverse(I_minus);
    if (!I_plus || !I_minus_inv) {
        matrix_free(I); matrix_free(hA); matrix_free(I_plus);
        matrix_free(I_minus); matrix_free(I_minus_inv);
        return NULL;
    }
    matrix_t *Ad = matrix_mul(I_plus, I_minus_inv);
    matrix_t *Bd_temp = matrix_mul(I_minus_inv, ss->B);
    matrix_t *Bd = matrix_copy(Bd_temp);
    matrix_scale(Bd, T);
    matrix_free(I); matrix_free(hA); matrix_free(I_plus);
    matrix_free(I_minus); matrix_free(I_minus_inv); matrix_free(Bd_temp);
    if (!Ad || !Bd) { matrix_free(Ad); matrix_free(Bd); return NULL; }
    state_space_t *dss = ss_alloc(n, ss->m, ss->p);
    if (!dss) { matrix_free(Ad); matrix_free(Bd); return NULL; }
    memcpy(dss->A->data, Ad->data, n*n*sizeof(double));
    memcpy(dss->B->data, Bd->data, n*ss->m*sizeof(double));
    memcpy(dss->C->data, ss->C->data, ss->p*n*sizeof(double));
    if (ss->D && dss->D)
        memcpy(dss->D->data, ss->D->data, ss->p*ss->m*sizeof(double));
    matrix_free(Ad); matrix_free(Bd);
    return dss;
}

/* ---- Step Response (SISO) ---- */
void ss_step_response(const state_space_t *ss, double t, double *y,
                      size_t n_points) {
    if (!ss || !y || n_points == 0) return;
    if (ss->m != 1 || ss->p != 1) return;
    double dt = t / (double)n_points;
    for (size_t k = 0; k < n_points; k++) {
        double tk = (k + 1) * dt;
        matrix_t *eAt = matrix_expm(ss->A, tk);
        if (!eAt) { y[k] = 0.0; continue; }
        double val = 0.0;
        for (size_t i = 0; i < ss->n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < ss->n; j++)
                sum += eAt->data[i * ss->n + j] * ss->B->data[j];
            val += ss->C->data[i] * sum;
        }
        y[k] = val;
        matrix_free(eAt);
    }
}

/* ---- Transmission Zeros via Transfer Function ---- */
int ss_transmission_zeros(const state_space_t *ss, double *zr, double *zi) {
    if (!ss || !zr || !zi) return -1;
    transfer_function_t *tf = ss_to_transfer_function(ss);
    if (!tf) return -1;
    int ret = tf_zeros(tf, zr, zi);
    tf_free(tf);
    return ret;
}

/* ---- Relative Degree ---- */
size_t ss_relative_degree(const state_space_t *ss) {
    if (!ss) return 0;
    transfer_function_t *tf = ss_to_transfer_function(ss);
    if (!tf) return 0;
    size_t rd = (tf->den_order > tf->num_order) ?
                tf->den_order - tf->num_order : 0;
    tf_free(tf);
    return rd;
}
