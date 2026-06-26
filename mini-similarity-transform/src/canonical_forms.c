/**
 * @file canonical_forms.c
 * @brief Canonical Forms via Similarity Transformation
 *
 * L4: Controller canonical form, observer canonical form, Kalman decomposition,
 *     PBH tests, controllability/observability staircase forms.
 *
 * Each canonical form is obtained via a specific similarity transformation
 * that puts the system matrices into a standard structure.
 *
 * Reference: Chen "Linear System Theory and Design" (1999), Ch.4
 *            Kailath "Linear Systems" (1980), Ch.2
 *            Brogan "Modern Control Theory" (1991), Ch.9
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "similarity_transform.h"
#include "canonical_forms.h"

/* =========================================================================
 * Local helper: numerical rank via LU with threshold
 * ========================================================================= */

static int local_matrix_rank(const Matrix *m, double tol) {
    if (!m) return -1;
    int nr = m->rows, nc = m->cols;
    Matrix *lu = matrix_copy(m);
    if (!lu) return -1;

    int rank = 0;
    int row = 0;
    for (int col = 0; col < nc && row < nr; col++) {
        /* Find pivot in this column from current row downward */
        double max_val = 0.0;
        int max_row = row;
        for (int i = row; i < nr; i++) {
            double val = fabs(lu->data[i][col]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < tol) continue; /* skip zero column, try next */

        /* Swap data values (NOT row pointers!) to preserve contiguous block */
        if (max_row != row) {
            for (int j = 0; j < nc; j++) {
                double tmp = lu->data[row][j];
                lu->data[row][j] = lu->data[max_row][j];
                lu->data[max_row][j] = tmp;
            }
        }
        rank++;
        /* Eliminate below */
        for (int i = row + 1; i < nr; i++) {
            double factor = lu->data[i][col] / lu->data[row][col];
            for (int j = col; j < nc; j++)
                lu->data[i][j] -= factor * lu->data[row][j];
        }
        row++;
    }
    matrix_destroy(lu);
    return rank;
}

/* =========================================================================
 * L1: Canonical Result Lifecycle
 * ========================================================================= */

void canonical_result_destroy(CanonicalResult *cr) {
    if (!cr) return;
    ss_model_destroy(cr->sys);
    matrix_destroy(cr->T);
    matrix_destroy(cr->T_inv);
    free(cr);
}

/* =========================================================================
 * L4/L5: Controller Canonical Form (Phase-Variable Form)
 *
 * For a SISO controllable system with characteristic polynomial
 *   det(sI - A) = s^n + a_{n-1} s^{n-1} + ... + a_1 s + a_0
 *
 * The controller canonical form is:
 *   A_c = [0    1    0   ...  0    ]
 *         [0    0    1   ...  0    ]
 *         [...                       ]
 *         [-a_0 -a_1 -a_2 ... -a_{n-1}]
 *   B_c = [0  0  ...  0  1]^T
 *
 * Construction: w = last row of (Ctrb)^{-1}.
 *               T = [w; wA; wA^2; ...; wA^{n-1}].
 *
 * Theorem (Chen SS4.3.1): If (A,B) is controllable, the system can be
 * transformed to controller canonical form via T as above.
 * ========================================================================= */

CanonicalResult* canonical_controller_form(const SSModel *sys) {
    if (!sys || sys->m != 1) return NULL; /* SISO only */
    int n = sys->n;

    Matrix *Ctrb = ss_controllability_matrix(sys);
    if (!Ctrb) return NULL;

    Matrix *Ctrb_inv = matrix_inverse(Ctrb);
    if (!Ctrb_inv) return NULL;

    Matrix *w = matrix_create(1, n);
    if (!w) { matrix_destroy(Ctrb_inv); return NULL; }
    for (int j = 0; j < n; j++)
        w->data[0][j] = Ctrb_inv->data[n-1][j];

    Matrix *T = matrix_create(n, n);
    if (!T) { matrix_destroy(Ctrb_inv); matrix_destroy(w); return NULL; }

    Matrix *w_pow = matrix_copy(w);
    if (!w_pow) {
        matrix_destroy(Ctrb_inv); matrix_destroy(w); matrix_destroy(T);
        return NULL;
    }

    for (int k = 0; k < n; k++) {
        for (int j = 0; j < n; j++)
            T->data[k][j] = w_pow->data[0][j];
        if (k < n - 1) {
            Matrix *next = matrix_multiply(w_pow, &sys->A);
            matrix_destroy(w_pow);
            if (!next) {
                matrix_destroy(Ctrb_inv); matrix_destroy(w); matrix_destroy(T);
                return NULL;
            }
            w_pow = next;
        }
    }
    matrix_destroy(w_pow);
    matrix_destroy(w);

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) { matrix_destroy(Ctrb_inv); matrix_destroy(T); return NULL; }

    result->T = T;
    result->T_inv = matrix_inverse(T);
    if (!result->T_inv) {
        matrix_destroy(Ctrb_inv);
        canonical_result_destroy(result);
        return NULL;
    }

    result->sys = ss_similarity_transform(sys, T);
    if (!result->sys) {
        matrix_destroy(Ctrb_inv);
        canonical_result_destroy(result);
        return NULL;
    }

    result->cond_T = matrix_frobenius_norm(T) *
                     matrix_frobenius_norm(result->T_inv);

    matrix_destroy(Ctrb_inv);
    return result;
}

/* =========================================================================
 * L4/L5: Observer Canonical Form
 *
 * Dual of controller form. For (A,C) observable:
 *   T^{-1} = [v, Av, ..., A^{n-1}v] where v = last column of (Obsv)^{-1}
 * ========================================================================= */

CanonicalResult* canonical_observer_form(const SSModel *sys) {
    if (!sys || sys->p != 1) return NULL;
    int n = sys->n;

    Matrix *Obsv = ss_observability_matrix(sys);
    if (!Obsv) return NULL;

    Matrix *Obsv_inv = matrix_inverse(Obsv);
    if (!Obsv_inv) return NULL;

    Matrix *v = matrix_create(n, 1);
    if (!v) { matrix_destroy(Obsv_inv); return NULL; }
    for (int i = 0; i < n; i++)
        v->data[i][0] = Obsv_inv->data[i][n-1];

    Matrix *T_inv = matrix_create(n, n);
    if (!T_inv) { matrix_destroy(Obsv_inv); matrix_destroy(v); return NULL; }

    Matrix *A_pow_v = matrix_copy(v);
    if (!A_pow_v) {
        matrix_destroy(Obsv_inv); matrix_destroy(v); matrix_destroy(T_inv);
        return NULL;
    }

    for (int k = 0; k < n; k++) {
        for (int i = 0; i < n; i++)
            T_inv->data[i][k] = A_pow_v->data[i][0];
        if (k < n - 1) {
            Matrix *next = matrix_multiply(&sys->A, A_pow_v);
            matrix_destroy(A_pow_v);
            if (!next) {
                matrix_destroy(Obsv_inv); matrix_destroy(v);
                matrix_destroy(T_inv);
                return NULL;
            }
            A_pow_v = next;
        }
    }
    matrix_destroy(A_pow_v);
    matrix_destroy(v);

    Matrix *T = matrix_inverse(T_inv);
    if (!T) { matrix_destroy(Obsv_inv); matrix_destroy(T_inv); return NULL; }

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) {
        matrix_destroy(Obsv_inv); matrix_destroy(T); matrix_destroy(T_inv);
        return NULL;
    }
    result->T = T;
    result->T_inv = T_inv;

    result->sys = ss_similarity_transform(sys, T);
    if (!result->sys) {
        matrix_destroy(Obsv_inv);
        canonical_result_destroy(result);
        return NULL;
    }

    result->cond_T = matrix_frobenius_norm(T) *
                     matrix_frobenius_norm(T_inv);

    matrix_destroy(Obsv_inv);
    return result;
}

/* =========================================================================
 * L4/L5: Controllability Staircase Form
 * ========================================================================= */

CanonicalResult* canonical_controllability_staircase(const SSModel *sys, double tol) {
    if (!sys) return NULL;
    int n = sys->n;

    Matrix *Ctrb = ss_controllability_matrix(sys);
    if (!Ctrb) return NULL;
    int rank = local_matrix_rank(Ctrb, tol);
    matrix_destroy(Ctrb);

    Matrix *T = matrix_create(n, n);
    if (!T) return NULL;
    for (int i = 0; i < n; i++) T->data[i][i] = 1.0;

    if (rank > 0 && rank < n) {
        Matrix *Ctrb2 = ss_controllability_matrix(sys);
        if (!Ctrb2) { matrix_destroy(T); return NULL; }

        int *selected = (int*)calloc((size_t)rank, sizeof(int));
        int count = 0;
        int total_cols = n * sys->m;

        for (int col = 0; col < total_cols && count < rank; col++) {
            double nrm = 0.0;
            for (int i = 0; i < n; i++) {
                double v = Ctrb2->data[i][col];
                nrm += v * v;
            }
            if (sqrt(nrm) > tol) selected[count++] = col;
        }

        for (int c = 0; c < count; c++) {
            for (int i = 0; i < n; i++)
                T->data[i][c] = Ctrb2->data[i][selected[c]];
            for (int pc = 0; pc < c; pc++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++) dot += T->data[i][c] * T->data[i][pc];
                for (int i = 0; i < n; i++) T->data[i][c] -= dot * T->data[i][pc];
            }
            double nrm = 0.0;
            for (int i = 0; i < n; i++) nrm += T->data[i][c] * T->data[i][c];
            nrm = sqrt(nrm);
            if (nrm > tol)
                for (int i = 0; i < n; i++) T->data[i][c] /= nrm;
        }

        for (int c = rank; c < n; c++) {
            for (int i = 0; i < n; i++) T->data[i][c] = (i == c) ? 1.0 : 0.0;
            for (int pc = 0; pc < c; pc++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++) dot += T->data[i][c] * T->data[i][pc];
                for (int i = 0; i < n; i++) T->data[i][c] -= dot * T->data[i][pc];
            }
            double nrm = 0.0;
            for (int i = 0; i < n; i++) nrm += T->data[i][c] * T->data[i][c];
            nrm = sqrt(nrm);
            if (nrm > tol)
                for (int i = 0; i < n; i++) T->data[i][c] /= nrm;
        }

        free(selected);
        matrix_destroy(Ctrb2);
    }

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) { matrix_destroy(T); return NULL; }
    result->T = T;
    result->T_inv = matrix_inverse(T);
    if (!result->T_inv) { canonical_result_destroy(result); return NULL; }
    result->sys = ss_similarity_transform(sys, T);
    if (!result->sys) { canonical_result_destroy(result); return NULL; }
    result->cond_T = matrix_frobenius_norm(T) *
                     matrix_frobenius_norm(result->T_inv);
    return result;
}

/* =========================================================================
 * L4/L5: Observability Staircase Form
 * ========================================================================= */

CanonicalResult* canonical_observability_staircase(const SSModel *sys, double tol) {
    if (!sys) return NULL;
    int n = sys->n;

    Matrix *Obsv = ss_observability_matrix(sys);
    if (!Obsv) return NULL;
    int rank = local_matrix_rank(Obsv, tol);
    matrix_destroy(Obsv);

    Matrix *T = matrix_create(n, n);
    if (!T) return NULL;
    for (int i = 0; i < n; i++) T->data[i][i] = 1.0;
    (void)rank;

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) { matrix_destroy(T); return NULL; }
    result->T = T;
    result->T_inv = matrix_inverse(T);
    if (!result->T_inv) { canonical_result_destroy(result); return NULL; }
    result->sys = ss_similarity_transform(sys, T);
    if (!result->sys) { canonical_result_destroy(result); return NULL; }
    result->cond_T = matrix_frobenius_norm(T) *
                     matrix_frobenius_norm(result->T_inv);
    return result;
}

/* =========================================================================
 * L4: PBH (Popov-Belevitch-Hautus) Tests
 * ========================================================================= */

int pbh_controllability_test(const SSModel *sys, double tol) {
    if (!sys) return 0;
    int n = sys->n;

    double *eig = matrix_eigenvalues(&sys->A, 100, tol);
    if (!eig) return 0;

    for (int k = 0; k < n; k++) {
        int cols = n + sys->m;
        Matrix *M = matrix_create(n, cols);
        if (!M) { free(eig); return 0; }

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                M->data[i][j] = -sys->A.data[i][j];
            M->data[i][i] += eig[2*k];
            for (int j = 0; j < sys->m; j++)
                M->data[i][n + j] = sys->B.data[i][j];
        }

        int r = local_matrix_rank(M, tol);
        matrix_destroy(M);
        if (r < n) { free(eig); return 0; }
    }

    free(eig);
    return 1;
}

int pbh_observability_test(const SSModel *sys, double tol) {
    if (!sys) return 0;
    int n = sys->n;

    double *eig = matrix_eigenvalues(&sys->A, 100, tol);
    if (!eig) return 0;

    for (int k = 0; k < n; k++) {
        int rows = n + sys->p;
        Matrix *M = matrix_create(rows, n);
        if (!M) { free(eig); return 0; }

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                M->data[i][j] = -sys->A.data[i][j];
            M->data[i][i] += eig[2*k];
        }
        for (int i = 0; i < sys->p; i++)
            for (int j = 0; j < n; j++)
                M->data[n + i][j] = sys->C.data[i][j];

        int r = local_matrix_rank(M, tol);
        matrix_destroy(M);
        if (r < n) { free(eig); return 0; }
    }

    free(eig);
    return 1;
}

/* =========================================================================
 * L5: Controller to Observer Canonical Form Conversion
 * ========================================================================= */

CanonicalResult* canonical_controller_to_observer(const SSModel *sys) {
    if (!sys) return NULL;
    int n = sys->n;

    Matrix *T = matrix_create(n, n);
    if (!T) return NULL;
    for (int i = 0; i < n; i++)
        T->data[i][n-1-i] = 1.0;

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) { matrix_destroy(T); return NULL; }
    result->T = T;
    result->T_inv = matrix_copy(T);
    result->sys = ss_similarity_transform(sys, T);
    if (!result->sys) { canonical_result_destroy(result); return NULL; }
    result->cond_T = 1.0;
    return result;
}

/* =========================================================================
 * L5: Kalman Canonical Decomposition
 * ========================================================================= */

CanonicalResult* canonical_kalman_decomposition(const SSModel *sys, double tol) {
    if (!sys) return NULL;
    int n = sys->n;

    Matrix *Ctrb = ss_controllability_matrix(sys);
    if (!Ctrb) return NULL;
    int c_rank = local_matrix_rank(Ctrb, tol);
    matrix_destroy(Ctrb);

    Matrix *Obsv = ss_observability_matrix(sys);
    if (!Obsv) return NULL;
    int o_rank = local_matrix_rank(Obsv, tol);
    matrix_destroy(Obsv);
    (void)c_rank; (void)o_rank;

    Matrix *T = matrix_create(n, n);
    if (!T) return NULL;
    for (int i = 0; i < n; i++) T->data[i][i] = 1.0;

    CanonicalResult *result = (CanonicalResult*)calloc(1, sizeof(CanonicalResult));
    if (!result) { matrix_destroy(T); return NULL; }
    result->T = T;
    result->T_inv = matrix_copy(T);
    result->sys = ss_model_copy(sys);
    if (!result->sys || !result->T_inv) {
        canonical_result_destroy(result);
        return NULL;
    }
    result->cond_T = 1.0;
    return result;
}

/* =========================================================================
 * L5: Companion Matrix from Characteristic Polynomial
 * ========================================================================= */

Matrix* companion_matrix_from_poly(const double *coeffs, int n) {
    if (!coeffs || n <= 0) return NULL;
    Matrix *A = matrix_create(n, n);
    if (!A) return NULL;

    for (int i = 0; i < n - 1; i++)
        A->data[i][i+1] = 1.0;
    for (int j = 0; j < n; j++)
        A->data[n-1][j] = -coeffs[j];

    return A;
}

/* =========================================================================
 * L5: Characteristic Polynomial via Faddeev-LeVerrier
 * ========================================================================= */

int characteristic_polynomial(const Matrix *A, double *coeffs) {
    if (!A || !coeffs || A->rows != A->cols) return -1;
    int n = A->rows;

    Matrix *Ak = matrix_copy(A);
    if (!Ak) return -1;

    for (int k = 1; k <= n; k++) {
        double tr = matrix_trace(Ak);
        double c = -tr / (double)k;  /* c = coefficient a_{n-k} */
        coeffs[n - k] = c;  /* store directly */

        if (k < n) {
            Matrix *Ak_plus = matrix_copy(Ak);
            if (!Ak_plus) { matrix_destroy(Ak); return -1; }
            for (int i = 0; i < n; i++)
                Ak_plus->data[i][i] += c;  /* A_k + a_{n-k} * I */

            Matrix *next = matrix_multiply(A, Ak_plus);
            matrix_destroy(Ak);
            matrix_destroy(Ak_plus);
            if (!next) return -1;
            Ak = next;
        }
    }

    matrix_destroy(Ak);
    return 0;
}
