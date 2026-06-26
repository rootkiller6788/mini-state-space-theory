/**
 * @file matrix_ops.c
 * @brief Dense matrix operations for canonical forms library
 *
 * Covers L2 (core concepts) and L3 (mathematical structures).
 * Implements all fundamental matrix operations needed by canonical
 * form computations: allocation, arithmetic, LU decomposition with
 * partial pivoting, matrix solve, determinant, inverse, rank,
 * Frobenius norm, upper triangular check, Householder QR,
 * definiteness, characteristic polynomial (Faddeev-LeVerrier),
 * eigenvalues (Francis QR), matrix exponential (scaling-and-squaring
 * Pade), real Schur decomposition, and pretty-printing.
 *
 * References:
 *   - Golub & Van Loan, "Matrix Computations" (4th ed, 2013)
 *   - Higham, "Functions of Matrices" (SIAM, 2008)
 *   - Trefethen & Bau, "Numerical Linear Algebra" (SIAM, 1997)
 *   - Francis, "The QR Transformation", Computer Journal, 1961
 *   - Faddeev & Faddeeva, "Computational Methods of Linear Algebra" (1963)
 *   - Bartels & Stewart, "Solution of the Matrix Equation AX+XB=C", CACM 1972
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

static inline size_t mat_idx(const matrix_t *m, size_t row, size_t col) {
    return row * m->ncols + col;
}

matrix_t *matrix_alloc(size_t nrows, size_t ncols) {
    if (nrows == 0 || ncols == 0) return NULL;
    matrix_t *m = (matrix_t *)malloc(sizeof(matrix_t));
    if (!m) return NULL;
    m->data = (double *)calloc(nrows * ncols, sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->nrows = nrows; m->ncols = ncols;
    return m;
}

void matrix_free(matrix_t *m) {
    if (m) { free(m->data); free(m); }
}

double matrix_get(const matrix_t *m, size_t row, size_t col) {
    if (!m) return 0.0;
    return m->data[mat_idx(m, row, col)];
}

void matrix_set(matrix_t *m, size_t row, size_t col, double value) {
    if (m) m->data[mat_idx(m, row, col)] = value;
}

size_t matrix_rows(const matrix_t *m) { return m ? m->nrows : 0; }
size_t matrix_cols(const matrix_t *m) { return m ? m->ncols : 0; }

matrix_t *matrix_copy(const matrix_t *m) {
    if (!m) return NULL;
    matrix_t *c = matrix_alloc(m->nrows, m->ncols);
    if (!c) return NULL;
    memcpy(c->data, m->data, m->nrows * m->ncols * sizeof(double));
    return c;
}

void matrix_fill(matrix_t *m, double value) {
    if (!m) return;
    size_t n = m->nrows * m->ncols;
    for (size_t i = 0; i < n; i++) m->data[i] = value;
}

matrix_t *matrix_identity(size_t n) {
    matrix_t *I = matrix_alloc(n, n);
    if (!I) return NULL;
    for (size_t i = 0; i < n; i++) I->data[i * n + i] = 1.0;
    return I;
}

matrix_t *matrix_add(const matrix_t *A, const matrix_t *B) {
    if (!A || !B) return NULL;
    if (A->nrows != B->nrows || A->ncols != B->ncols) return NULL;
    matrix_t *C = matrix_alloc(A->nrows, A->ncols);
    if (!C) return NULL;
    size_t n = A->nrows * A->ncols;
    for (size_t i = 0; i < n; i++) C->data[i] = A->data[i] + B->data[i];
    return C;
}

matrix_t *matrix_sub(const matrix_t *A, const matrix_t *B) {
    if (!A || !B) return NULL;
    if (A->nrows != B->nrows || A->ncols != B->ncols) return NULL;
    matrix_t *C = matrix_alloc(A->nrows, A->ncols);
    if (!C) return NULL;
    size_t n = A->nrows * A->ncols;
    for (size_t i = 0; i < n; i++) C->data[i] = A->data[i] - B->data[i];
    return C;
}

matrix_t *matrix_mul(const matrix_t *A, const matrix_t *B) {
    if (!A || !B) return NULL;
    if (A->ncols != B->nrows) return NULL;
    size_t m = A->nrows, k = A->ncols, n = B->ncols;
    matrix_t *C = matrix_alloc(m, n);
    if (!C) return NULL;
    for (size_t i = 0; i < m; i++) {
        for (size_t l = 0; l < k; l++) {
            double a_il = A->data[i * k + l];
            if (fabs(a_il) < 1e-300) continue;
            double *c_row = &C->data[i * n];
            double *b_row = &B->data[l * n];
            for (size_t j = 0; j < n; j++) c_row[j] += a_il * b_row[j];
        }
    }
    return C;
}

int matrix_scale(matrix_t *A, double alpha) {
    if (!A) return -1;
    size_t n = A->nrows * A->ncols;
    for (size_t i = 0; i < n; i++) A->data[i] *= alpha;
    return 0;
}

matrix_t *matrix_transpose(const matrix_t *A) {
    if (!A) return NULL;
    matrix_t *T = matrix_alloc(A->ncols, A->nrows);
    if (!T) return NULL;
    for (size_t i = 0; i < A->nrows; i++)
        for (size_t j = 0; j < A->ncols; j++)
            T->data[j * A->nrows + i] = A->data[i * A->ncols + j];
    return T;
}

matrix_t *matrix_get_column(const matrix_t *m, size_t j) {
    if (!m || j >= m->ncols) return NULL;
    matrix_t *col = matrix_alloc(m->nrows, 1);
    if (!col) return NULL;
    for (size_t i = 0; i < m->nrows; i++)
        col->data[i] = m->data[i * m->ncols + j];
    return col;
}

int matrix_set_column(matrix_t *m, size_t j, const matrix_t *v) {
    if (!m || !v || j >= m->ncols) return -1;
    if (v->nrows != m->nrows || v->ncols != 1) return -1;
    for (size_t i = 0; i < m->nrows; i++)
        m->data[i * m->ncols + j] = v->data[i];
    return 0;
}

matrix_t *matrix_submatrix(const matrix_t *m, size_t r0, size_t r1,
                            size_t c0, size_t c1) {
    if (!m || r0 >= r1 || c0 >= c1 || r1 > m->nrows || c1 > m->ncols)
        return NULL;
    size_t rows = r1 - r0, cols = c1 - c0;
    matrix_t *s = matrix_alloc(rows, cols);
    if (!s) return NULL;
    for (size_t i = 0; i < rows; i++)
        for (size_t j = 0; j < cols; j++)
            s->data[i * cols + j] = m->data[(r0 + i) * m->ncols + (c0 + j)];
    return s;
}

/* ---- LU Decomposition with Partial Pivoting (in-place) ----
 * P*A = L*U. L stored in sub-diagonal, U on and above diagonal.
 * Returns pivot array (caller frees). NULL if singular. O(n^3).
 * Ref: Golub & Van Loan Ch.3.4 */
static size_t *lu_decompose_inplace(matrix_t *A) {
    if (!A || A->nrows != A->ncols) return NULL;
    size_t n = A->nrows;
    size_t *piv = (size_t *)malloc(n * sizeof(size_t));
    if (!piv) return NULL;
    for (size_t i = 0; i < n; i++) piv[i] = i;
    for (size_t k = 0; k < n; k++) {
        double max_val = 0.0; size_t max_row = k;
        for (size_t i = k; i < n; i++) {
            double val = fabs(A->data[i * n + k]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < 1e-15) { free(piv); return NULL; }
        if (max_row != k) {
            size_t tmp = piv[k]; piv[k] = piv[max_row]; piv[max_row] = tmp;
            for (size_t j = 0; j < n; j++) {
                double t = A->data[k * n + j];
                A->data[k * n + j] = A->data[max_row * n + j];
                A->data[max_row * n + j] = t;
            }
        }
        double pivot = A->data[k * n + k];
        for (size_t i = k + 1; i < n; i++) {
            double factor = A->data[i * n + k] / pivot;
            A->data[i * n + k] = factor;
            for (size_t j = k + 1; j < n; j++)
                A->data[i * n + j] -= factor * A->data[k * n + j];
        }
    }
    return piv;
}

/* ---- Solve Ax = b via LU ---- */
matrix_t *matrix_solve(const matrix_t *A, const matrix_t *b) {
    if (!A || !b) return NULL;
    if (A->nrows != A->ncols || A->nrows != b->nrows || b->ncols != 1)
        return NULL;
    size_t n = A->nrows;
    matrix_t *LU = matrix_copy(A);
    if (!LU) return NULL;
    size_t *piv = lu_decompose_inplace(LU);
    if (!piv) { matrix_free(LU); return NULL; }
    matrix_t *x = matrix_alloc(n, 1);
    if (!x) { free(piv); matrix_free(LU); return NULL; }
    for (size_t i = 0; i < n; i++) {
        x->data[i] = b->data[piv[i]];
        for (size_t j = 0; j < i; j++)
            x->data[i] -= LU->data[i * n + j] * x->data[j];
    }
    for (size_t i = n; i-- > 0; ) {
        for (size_t j = i + 1; j < n; j++)
            x->data[i] -= LU->data[i * n + j] * x->data[j];
        x->data[i] /= LU->data[i * n + i];
    }
    free(piv); matrix_free(LU);
    return x;
}

/* ---- Determinant via LU ---- */
double matrix_det(const matrix_t *A) {
    if (!A || A->nrows != A->ncols) return 0.0;
    size_t n = A->nrows;
    matrix_t *LU = matrix_copy(A);
    if (!LU) return 0.0;
    size_t *piv = lu_decompose_inplace(LU);
    if (!piv) { matrix_free(LU); return 0.0; }
    double det = 1.0;
    for (size_t i = 0; i < n; i++) det *= LU->data[i * n + i];
    int parity = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (piv[i] > piv[j]) parity ^= 1;
    if (parity) det = -det;
    free(piv); matrix_free(LU);
    return det;
}

/* ---- Matrix Inverse via LU ---- */
matrix_t *matrix_inverse(const matrix_t *A) {
    if (!A || A->nrows != A->ncols) return NULL;
    size_t n = A->nrows;
    matrix_t *LU = matrix_copy(A);
    if (!LU) return NULL;
    size_t *piv = lu_decompose_inplace(LU);
    if (!piv) { matrix_free(LU); return NULL; }
    matrix_t *inv = matrix_alloc(n, n);
    if (!inv) { free(piv); matrix_free(LU); return NULL; }
    for (size_t col = 0; col < n; col++) {
        for (size_t i = 0; i < n; i++) {
            double rhs = (piv[i] == col) ? 1.0 : 0.0;
            for (size_t j = 0; j < i; j++)
                rhs -= LU->data[i * n + j] * inv->data[j * n + col];
            inv->data[i * n + col] = rhs;
        }
        for (size_t i = n; i-- > 0; ) {
            for (size_t j = i + 1; j < n; j++)
                inv->data[i * n + col] -= LU->data[i * n + j] * inv->data[j * n + col];
            inv->data[i * n + col] /= LU->data[i * n + i];
        }
    }
    free(piv); matrix_free(LU);
    return inv;
}

/* ---- Matrix Rank via Gaussian Elimination ---- */
size_t matrix_rank(const matrix_t *m, double tolerance) {
    if (!m) return 0;
    if (tolerance <= 0.0) tolerance = 1e-10;
    matrix_t *R = matrix_copy(m);
    if (!R) return 0;
    size_t nrows = R->nrows, ncols = R->ncols, rank = 0, row = 0;
    for (size_t col = 0; col < ncols && row < nrows; col++) {
        size_t sel = row;
        double max_val = fabs(R->data[sel * ncols + col]);
        for (size_t i = row + 1; i < nrows; i++) {
            double v = fabs(R->data[i * ncols + col]);
            if (v > max_val) { max_val = v; sel = i; }
        }
        if (max_val < tolerance) continue;
        if (sel != row) {
            for (size_t j = col; j < ncols; j++) {
                double t = R->data[row * ncols + j];
                R->data[row * ncols + j] = R->data[sel * ncols + j];
                R->data[sel * ncols + j] = t;
            }
        }
        double pivot = R->data[row * ncols + col];
        for (size_t i = row + 1; i < nrows; i++) {
            double factor = R->data[i * ncols + col] / pivot;
            for (size_t j = col; j < ncols; j++)
                R->data[i * ncols + j] -= factor * R->data[row * ncols + j];
        }
        rank++; row++;
    }
    matrix_free(R);
    return rank;
}

double matrix_norm_fro(const matrix_t *A) {
    if (!A) return 0.0;
    double sum = 0.0;
    size_t n = A->nrows * A->ncols;
    for (size_t i = 0; i < n; i++) sum += A->data[i] * A->data[i];
    return sqrt(sum);
}

bool matrix_is_upper_triangular(const matrix_t *A) {
    if (!A) return false;
    for (size_t i = 0; i < A->nrows; i++)
        for (size_t j = 0; j < A->ncols && j < i; j++)
            if (fabs(A->data[i * A->ncols + j]) > 1e-15) return false;
    return true;
}

/* ---- Householder QR Decomposition ----
 * A = Q R. Q orthogonal (m x m), R upper triangular (m x n).
 * O(m n^2). Ref: Golub & Van Loan Ch.5.2 */
int matrix_qr_decompose(const matrix_t *A, matrix_t **Q_out, matrix_t **R_out) {
    if (!A || !Q_out || !R_out) return -1;
    size_t m = A->nrows, n = A->ncols;
    matrix_t *R = matrix_copy(A);
    if (!R) return -1;
    matrix_t *Q = matrix_identity(m);
    if (!Q) { matrix_free(R); return -1; }
    size_t k = (m < n) ? m : n;
    for (size_t j = 0; j < k; j++) {
        double norm_x = 0.0;
        for (size_t i = j; i < m; i++)
            norm_x += R->data[i * n + j] * R->data[i * n + j];
        if (norm_x < 1e-30) continue;
        norm_x = sqrt(norm_x);
        double alpha = R->data[j * n + j];
        double sigma = (alpha > 0) ? -norm_x : norm_x;
        double beta = alpha - sigma;
        R->data[j * n + j] = beta;
        for (size_t i = j + 1; i < m; i++) R->data[i * n + j] /= beta;
        double vtv = 1.0;
        for (size_t i = j + 1; i < m; i++)
            vtv += R->data[i * n + j] * R->data[i * n + j];
        double tau = 2.0 / vtv;
        for (size_t col = j; col < n; col++) {
            double dot = R->data[j * n + col];
            for (size_t i = j + 1; i < m; i++)
                dot += R->data[i * n + j] * R->data[i * n + col];
            double w = tau * dot;
            R->data[j * n + col] -= w;
            for (size_t i = j + 1; i < m; i++)
                R->data[i * n + col] -= w * R->data[i * n + j];
        }
        for (size_t row = 0; row < m; row++) {
            double dot = Q->data[row * m + j];
            for (size_t i = j + 1; i < m; i++)
                dot += Q->data[row * m + i] * R->data[i * n + j];
            double w = tau * dot;
            Q->data[row * m + j] -= w;
            for (size_t i = j + 1; i < m; i++)
                Q->data[row * m + i] -= w * R->data[i * n + j];
        }
    }
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < n && j < i; j++)
            R->data[i * n + j] = 0.0;
    *Q_out = Q; *R_out = R;
    return 0;
}

/* ---- Matrix Definiteness via Cholesky attempt ----
 * Returns: +1 pos-def, -1 neg-def, 0 indefinite, 2 pos-semi-def. */
int matrix_definiteness(const matrix_t *A) {
    if (!A || A->nrows != A->ncols) return 0;
    size_t n = A->nrows;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (fabs(A->data[i * n + j] - A->data[j * n + i]) > 1e-12)
                return 0;
    bool pos_ok = true;
    matrix_t *L = matrix_alloc(n, n);
    if (!L) return 0;
    for (size_t j = 0; j < n && pos_ok; j++) {
        double sum = A->data[j * n + j];
        for (size_t k = 0; k < j; k++)
            sum -= L->data[j * n + k] * L->data[j * n + k];
        if (sum <= 1e-15) pos_ok = false;
        else {
            L->data[j * n + j] = sqrt(sum);
            for (size_t i = j + 1; i < n; i++) {
                sum = A->data[i * n + j];
                for (size_t k = 0; k < j; k++)
                    sum -= L->data[i * n + k] * L->data[j * n + k];
                L->data[i * n + j] = sum / L->data[j * n + j];
            }
        }
    }
    matrix_free(L);
    if (pos_ok) return 1;
    double *ev_r = (double *)malloc(2 * n * sizeof(double));
    if (!ev_r) return 0;
    double *ev_i = ev_r + n;
    matrix_eigenvalues(A, ev_r, ev_i, 500);
    bool all_nonneg = true, all_nonpos = true;
    for (size_t i = 0; i < n; i++) {
        if (fabs(ev_i[i]) > 1e-10) { all_nonneg = all_nonpos = false; break; }
        if (ev_r[i] < -1e-10) all_nonneg = false;
        if (ev_r[i] > 1e-10) all_nonpos = false;
    }
    free(ev_r);
    if (all_nonneg) return 2;
    if (all_nonpos) return -2;
    return 0;
}

/* ---- Characteristic Polynomial (Faddeev-LeVerrier) ----
 * det(sI - A) = s^n + c_{n-1}s^{n-1} + ... + c_0.
 * Returns n+1 coeffs [c_0,...,c_{n-1},1.0]. Caller frees. O(n^4).
 * Ref: Faddeev & Faddeeva (1963), Gantmacher Vol.1 */
double *matrix_charpoly(const matrix_t *A, size_t *coeff_count) {
    if (!A || A->nrows != A->ncols || !coeff_count) return NULL;
    size_t n = A->nrows;
    double *coeff = (double *)calloc(n + 1, sizeof(double));
    if (!coeff) return NULL;
    coeff[n] = 1.0;
    matrix_t *S = matrix_identity(n);
    if (!S) { free(coeff); return NULL; }
    for (size_t k = 1; k <= n; k++) {
        matrix_t *AS = matrix_mul(A, S);
        if (!AS) { matrix_free(S); free(coeff); return NULL; }
        double trace = 0.0;
        for (size_t i = 0; i < n; i++) trace += AS->data[i * n + i];
        coeff[n - k] = -trace / (double)k;
        if (k < n) {
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++)
                    S->data[i * n + j] = AS->data[i * n + j];
                S->data[i * n + i] += coeff[n - k];
            }
        }
        matrix_free(AS);
    }
    matrix_free(S);
    *coeff_count = n + 1;
    return coeff;
}

/* ================================================================
 * Eigenvalue Computation via QR Algorithm (Francis, 1961)
 *
 * Phase 1: Reduce A to upper Hessenberg form (Householder).
 * Phase 2: QR iteration with Wilkinson shifts and deflation.
 * Phase 3: Extract eigenvalues from quasi-triangular form.
 *
 * Real eigenvalues appear on the diagonal; complex conjugate
 * pairs appear as 2x2 diagonal blocks (eigenvalues extracted
 * from block traces and determinants).
 *
 * O(n^3) per iteration. max_iter typical: 100-500.
 * Returns iteration count; -1 on error.
 * Ref: Golub & Van Loan Ch.7.5; Francis, Comp. J. 1961
 * ================================================================ */

static int hessenberg_reduce(matrix_t *H) {
    size_t n = H->nrows;
    for (size_t k = 0; k + 1 < n; k++) {
        double norm_x = 0.0;
        for (size_t i = k + 1; i < n; i++)
            norm_x += H->data[i * n + k] * H->data[i * n + k];
        if (norm_x < 1e-30) continue;
        double alpha = H->data[(k + 1) * n + k];
        double sigma = (alpha > 0) ? -sqrt(norm_x) : sqrt(norm_x);
        double beta = alpha - sigma;
        H->data[(k + 1) * n + k] = beta;
        for (size_t i = k + 2; i < n; i++)
            H->data[i * n + k] /= beta;
        double vtv = 1.0;
        for (size_t i = k + 2; i < n; i++)
            vtv += H->data[i * n + k] * H->data[i * n + k];
        double tau = 2.0 / vtv;
        for (size_t j = k + 1; j < n; j++) {
            double dot = H->data[(k + 1) * n + j];
            for (size_t i = k + 2; i < n; i++)
                dot += H->data[i * n + k] * H->data[i * n + j];
            double w = tau * dot;
            H->data[(k + 1) * n + j] -= w;
            for (size_t i = k + 2; i < n; i++)
                H->data[i * n + j] -= w * H->data[i * n + k];
        }
        for (size_t i = 0; i < n; i++) {
            double dot = H->data[i * n + (k + 1)];
            for (size_t j = k + 2; j < n; j++)
                dot += H->data[i * n + j] * H->data[j * n + k];
            double w = tau * dot;
            H->data[i * n + (k + 1)] -= w;
            for (size_t j = k + 2; j < n; j++)
                H->data[i * n + j] -= w * H->data[j * n + k];
        }
    }
    for (size_t i = 2; i < n; i++)
        for (size_t j = 0; j + 1 < i; j++)
            H->data[i * n + j] = 0.0;
    return 0;
}

static double wilkinson_shift(const matrix_t *H, size_t n_active) {
    size_t nc = H->ncols;
    double a = H->data[(n_active - 2) * nc + (n_active - 2)];
    double b = H->data[(n_active - 2) * nc + (n_active - 1)];
    double c = H->data[(n_active - 1) * nc + (n_active - 2)];
    double d = H->data[(n_active - 1) * nc + (n_active - 1)];
    double trace = a + d, det = a * d - b * c;
    double disc = trace * trace - 4.0 * det;
    if (disc < 0) disc = 0.0;
    double sqrt_disc = sqrt(disc);
    double mu1 = (trace + sqrt_disc) / 2.0;
    double mu2 = (trace - sqrt_disc) / 2.0;
    return (fabs(mu1 - d) < fabs(mu2 - d)) ? mu1 : mu2;
}

static void qr_shift_step(matrix_t *H, size_t n_active, double shift) {
    size_t nc = H->ncols;
    double x = H->data[0] - shift;
    double y = H->data[1 * nc + 0];
    for (size_t k = 0; k + 1 < n_active; k++) {
        double r = hypot(x, y);
        if (r < 1e-30) {
            if (k + 2 < n_active) {
                x = H->data[(k + 1) * nc + (k + 1)] - shift;
                y = H->data[(k + 2) * nc + (k + 1)];
            }
            continue;
        }
        double cs = x / r, sn = -y / r;
        for (size_t j = k; j < n_active; j++) {
            double h1 = H->data[k * nc + j];
            double h2 = H->data[(k + 1) * nc + j];
            H->data[k * nc + j]       = cs * h1 - sn * h2;
            H->data[(k + 1) * nc + j] = sn * h1 + cs * h2;
        }
        size_t max_row = (k + 2 < n_active) ? k + 2 : n_active;
        for (size_t i = 0; i < max_row; i++) {
            double h1 = H->data[i * nc + k];
            double h2 = H->data[i * nc + (k + 1)];
            H->data[i * nc + k]       = cs * h1 - sn * h2;
            H->data[i * nc + (k + 1)] = sn * h1 + cs * h2;
        }
        if (k + 2 < n_active) {
            x = H->data[(k + 1) * nc + k];
            y = H->data[(k + 2) * nc + k];
        }
    }
}

int matrix_eigenvalues(const matrix_t *A, double *real, double *imag,
                        size_t max_iter) {
    if (!A || A->nrows != A->ncols || !real || !imag) return -1;
    size_t n = A->nrows;
    if (n == 0) return 0;
    if (n == 1) { real[0] = A->data[0]; imag[0] = 0.0; return 1; }
    matrix_t *H = matrix_copy(A);
    if (!H) return -1;
    hessenberg_reduce(H);
    size_t iter = 0, m = n;
    while (m > 1 && iter < max_iter) {
        size_t l = m;
        for (size_t k = m - 1; k > 0; k--) {
            double diag_sum = fabs(H->data[(k - 1) * n + (k - 1)])
                            + fabs(H->data[k * n + k]);
            if (fabs(H->data[k * n + (k - 1)]) < 1e-15 * diag_sum)
                { l = k; break; }
        }
        if (l == m) {
            if (fabs(H->data[(m - 1) * n + (m - 2)]) < 1e-14) { m--; continue; }
            double shift = wilkinson_shift(H, m);
            qr_shift_step(H, m, shift);
            iter++;
        } else { m = l; }
    }
    for (size_t i = 0; i < n; ) {
        if (i + 1 < n && fabs(H->data[(i + 1) * n + i]) > 1e-12) {
            double a = H->data[i * n + i], b = H->data[i * n + (i + 1)];
            double c = H->data[(i + 1) * n + i], d = H->data[(i + 1) * n + (i + 1)];
            double trace = a + d, det = a * d - b * c;
            double disc = trace * trace - 4.0 * det;
            if (disc >= 0) {
                double sd = sqrt(disc);
                real[i] = (trace + sd) / 2.0; imag[i] = 0.0;
                real[i+1] = (trace - sd) / 2.0; imag[i+1] = 0.0;
            } else {
                real[i] = real[i+1] = trace / 2.0;
                imag[i] = sqrt(-disc) / 2.0; imag[i+1] = -imag[i];
            }
            i += 2;
        } else {
            real[i] = H->data[i * n + i]; imag[i] = 0.0; i++;
        }
    }
    matrix_free(H);
    return (int)iter;
}

/* ---- Matrix Exponential: e^(A*t) via Scaling-and-Squaring ----
 * e^{At} = (e^{At/2^s})^{2^s} with s = ceil(log2(||At||/0.5)).
 * Uses [5/5] Pade approximant for the scaled matrix.
 * O(n^3 log(||At||)). Ref: Higham, SIAM Review 2009. */
matrix_t *matrix_expm(const matrix_t *A, double t) {
    if (!A || A->nrows != A->ncols) return NULL;
    size_t n = A->nrows;
    double norm = 0.0;
    for (size_t i = 0; i < n; i++) {
        double row_sum = 0.0;
        for (size_t j = 0; j < n; j++)
            row_sum += fabs(A->data[i * n + j] * t);
        if (row_sum > norm) norm = row_sum;
    }
    int s = 0;
    if (norm > 0.5) { s = (int)ceil(log2(norm / 0.5)); if (s < 0) s = 0; }
    matrix_t *As = matrix_alloc(n, n);
    if (!As) return NULL;
    double scale = t / (double)(1LL << s);
    for (size_t i = 0; i < n * n; i++) As->data[i] = A->data[i] * scale;

    double c[6] = {1.0, 0.5, 5.0/44.0, 1.0/66.0, 1.0/792.0, 1.0/15840.0};
    matrix_t *I = matrix_identity(n);
    matrix_t *As2 = matrix_mul(As, As);
    matrix_t *As3 = matrix_mul(As2, As);
    matrix_t *As4 = matrix_mul(As3, As);
    matrix_t *As5 = matrix_mul(As4, As);
    matrix_t *N = matrix_alloc(n, n);
    matrix_t *D = matrix_alloc(n, n);
    matrix_t *R = NULL;
    if (!N || !D) goto expm_cleanup;
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] = c[0] * I->data[i];
        D->data[i] = c[0] * I->data[i];
    }
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] += c[1] * As->data[i];  D->data[i] -= c[1] * As->data[i];
    }
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] += c[2] * As2->data[i]; D->data[i] += c[2] * As2->data[i];
    }
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] += c[3] * As3->data[i]; D->data[i] -= c[3] * As3->data[i];
    }
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] += c[4] * As4->data[i]; D->data[i] += c[4] * As4->data[i];
    }
    for (size_t i = 0; i < n * n; i++) {
        N->data[i] += c[5] * As5->data[i]; D->data[i] -= c[5] * As5->data[i];
    }
    matrix_t *D_inv = matrix_inverse(D);
    if (D_inv) { R = matrix_mul(D_inv, N); matrix_free(D_inv); }
    if (R) {
        for (int k = 0; k < s; k++) {
            matrix_t *R2 = matrix_mul(R, R); matrix_free(R); R = R2;
            if (!R) break;
        }
    }
expm_cleanup:
    matrix_free(I); matrix_free(As); matrix_free(As2);
    matrix_free(As3); matrix_free(As4); matrix_free(As5);
    matrix_free(N); matrix_free(D);
    return R;
}

/* ---- Real Schur Decomposition: A = U T U^T ----
 * U orthogonal, T quasi-upper-triangular. O(n^3).
 * Ref: Golub & Van Loan Ch.7.4 */
int matrix_schur_decompose(const matrix_t *A, matrix_t **U, matrix_t **T) {
    if (!A || A->nrows != A->ncols || !U || !T) return -1;
    size_t n = A->nrows;
    matrix_t *H = matrix_copy(A);
    if (!H) return -1;
    hessenberg_reduce(H);
    matrix_t *Q = matrix_identity(n);
    if (!Q) { matrix_free(H); return -1; }
    for (size_t iter = 0; iter < 500; iter++) {
        bool converged = true;
        for (size_t i = 1; i < n; i++) {
            if (fabs(H->data[i * n + (i - 1)]) > 1e-14) {
                converged = false; break;
            }
        }
        if (converged) break;
        double shift = wilkinson_shift(H, n);
        qr_shift_step(H, n, shift);
        double x = H->data[0] - shift;
        double y = H->data[1 * n + 0];
        for (size_t k = 0; k + 1 < n; k++) {
            double r = hypot(x, y);
            if (r < 1e-30) {
                if (k + 2 < n) {
                    x = H->data[(k + 1) * n + (k + 1)] - shift;
                    y = H->data[(k + 2) * n + (k + 1)];
                }
                continue;
            }
            double cs = x / r, sn = -y / r;
            for (size_t i = 0; i < n; i++) {
                double q1 = Q->data[i * n + k], q2 = Q->data[i * n + (k + 1)];
                Q->data[i * n + k]       = cs * q1 - sn * q2;
                Q->data[i * n + (k + 1)] = sn * q1 + cs * q2;
            }
            if (k + 2 < n) {
                x = H->data[(k + 1) * n + k]; y = H->data[(k + 2) * n + k];
            }
        }
    }
    *U = Q; *T = H;
    return 0;
}

void matrix_print(const matrix_t *m, const char *name) {
    if (!m) { printf("%s = (null)\n", name ? name : "matrix"); return; }
    printf("%s [%zu x %zu]:\n", name ? name : "matrix", m->nrows, m->ncols);
    for (size_t i = 0; i < m->nrows; i++) {
        printf("  ");
        for (size_t j = 0; j < m->ncols; j++)
            printf("% 10.4f ", m->data[i * m->ncols + j]);
        printf("\n");
    }
}
