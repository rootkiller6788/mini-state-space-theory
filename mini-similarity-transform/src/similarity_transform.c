/**
 * @file similarity_transform.c
 * @brief Core implementation: Matrix library + similarity transform operations
 *
 * Implements L1-L5: matrix lifecycle, arithmetic, LU decomposition,
 * determinant, inverse, eigenvalues (QR algorithm), matrix exponential,
 * similarity transform, Markov parameters, invariance verification.
 *
 * Reference: Golub & Van Loan "Matrix Computations" (2013)
 *            Chen "Linear System Theory and Design" (1999)
 *            Kailath "Linear Systems" (1980)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "similarity_transform.h"

/* =========================================================================
 * L1: Matrix Lifecycle — create, destroy, identity, copy, fill, get, set
 * ========================================================================= */

Matrix* matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    Matrix *m = (Matrix*)malloc(sizeof(Matrix));
    if (!m) return NULL;
    m->rows = rows; m->cols = cols;
    double *block = (double*)calloc((size_t)rows * cols, sizeof(double));
    if (!block) { free(m); return NULL; }
    m->data = (double**)malloc((size_t)rows * sizeof(double*));
    if (!m->data) { free(block); free(m); return NULL; }
    for (int i = 0; i < rows; i++) m->data[i] = block + (size_t)i * cols;
    return m;
}

void matrix_destroy(Matrix *m) {
    if (!m) return;
    if (m->data && m->rows > 0) { free(m->data[0]); free(m->data); }
    free(m);
}

Matrix* matrix_identity(int n) {
    if (n <= 0) return NULL;
    Matrix *m = matrix_create(n, n);
    if (!m) return NULL;
    for (int i = 0; i < n; i++) m->data[i][i] = 1.0;
    return m;
}

Matrix* matrix_copy(const Matrix *m) {
    if (!m) return NULL;
    Matrix *c = matrix_create(m->rows, m->cols);
    if (!c) return NULL;
    for (int i = 0; i < m->rows; i++)
        memcpy(c->data[i], m->data[i], (size_t)m->cols * sizeof(double));
    return c;
}

void matrix_fill(Matrix *m, double v) {
    if (!m) return;
    for (int i = 0; i < m->rows; i++)
        for (int j = 0; j < m->cols; j++)
            m->data[i][j] = v;
}

double matrix_get(const Matrix *m, int i, int j) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return NAN;
    return m->data[i][j];
}

void matrix_set(Matrix *m, int i, int j, double v) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return;
    m->data[i][j] = v;
}

/* =========================================================================
 * L2: Matrix Arithmetic — add, sub, mul, scale, transpose
 * ========================================================================= */

Matrix* matrix_add(const Matrix *a, const Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix *c = matrix_create(a->rows, a->cols);
    if (!c) return NULL;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++)
            c->data[i][j] = a->data[i][j] + b->data[i][j];
    return c;
}

Matrix* matrix_subtract(const Matrix *a, const Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix *c = matrix_create(a->rows, a->cols);
    if (!c) return NULL;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++)
            c->data[i][j] = a->data[i][j] - b->data[i][j];
    return c;
}

Matrix* matrix_multiply(const Matrix *a, const Matrix *b) {
    if (!a || !b || a->cols != b->rows) return NULL;
    Matrix *c = matrix_create(a->rows, b->cols);
    if (!c) return NULL;
    for (int i = 0; i < a->rows; i++) {
        for (int k = 0; k < a->cols; k++) {
            double aik = a->data[i][k];
            if (fabs(aik) < 1e-30) continue;
            for (int j = 0; j < b->cols; j++)
                c->data[i][j] += aik * b->data[k][j];
        }
    }
    return c;
}

Matrix* matrix_scale(const Matrix *a, double s) {
    if (!a) return NULL;
    Matrix *c = matrix_copy(a);
    if (!c) return NULL;
    for (int i = 0; i < c->rows; i++)
        for (int j = 0; j < c->cols; j++)
            c->data[i][j] *= s;
    return c;
}

Matrix* matrix_transpose(const Matrix *a) {
    if (!a) return NULL;
    Matrix *c = matrix_create(a->cols, a->rows);
    if (!c) return NULL;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++)
            c->data[j][i] = a->data[i][j];
    return c;
}

/* =========================================================================
 * L3: LU Decomposition with Partial Pivoting (Doolittle algorithm)
 * A = L U, L unit lower triangular, U upper triangular.
 * Used for: determinant, inverse, linear system solving.
 * O(n^3), in-place on a copy.
 * Reference: Golub & Van Loan, "Matrix Computations" (2013), Section 3.4
 * ========================================================================= */

/** In-place LU decomposition. Returns pivot vector; caller frees.
 *  Returns NULL if matrix is numerically singular. */
static int* lu_decompose(Matrix *a) {
    int n = a->rows;
    int *piv = (int*)malloc((size_t)n * sizeof(int));
    if (!piv) return NULL;
    for (int i = 0; i < n; i++) piv[i] = i;

    for (int k = 0; k < n; k++) {
        /* Find pivot element in column k */
        double max_val = 0.0;
        int max_row = k;
        for (int i = k; i < n; i++) {
            double val = fabs(a->data[i][k]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < 1e-15) { free(piv); return NULL; }

        /* Swap rows k and max_row — swap DATA VALUES, not row pointers,
         * to preserve the contiguous block for safe free(). */
        if (max_row != k) {
            for (int j = 0; j < n; j++) {
                double tmp = a->data[k][j];
                a->data[k][j] = a->data[max_row][j];
                a->data[max_row][j] = tmp;
            }
            int pt = piv[k];
            piv[k] = piv[max_row];
            piv[max_row] = pt;
        }

        /* Compute multipliers and eliminate */
        for (int i = k + 1; i < n; i++) {
            a->data[i][k] /= a->data[k][k];
            for (int j = k + 1; j < n; j++)
                a->data[i][j] -= a->data[i][k] * a->data[k][j];
        }
    }
    return piv;
}

/** Solve L U x = P b via forward and back substitution.
 *  lu contains both L (below diag, unit diag implicit) and U (diag and above).
 *  piv is the permutation vector from lu_decompose. */
static void lu_solve(const Matrix *lu, const int *piv, double *b, int n) {
    double *y = (double*)malloc((size_t)n * sizeof(double));
    if (!y) return;

    /* Apply permutation: y = P b */
    for (int i = 0; i < n; i++) y[i] = b[piv[i]];

    /* Forward substitution: solve L y = y (in-place) */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            y[i] -= lu->data[i][j] * y[j];

    /* Back substitution: solve U x = y */
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            y[i] -= lu->data[i][j] * y[j];
        y[i] /= lu->data[i][i];
    }

    memcpy(b, y, (size_t)n * sizeof(double));
    free(y);
}

/* =========================================================================
 * L4: Determinant — det(A) via LU decomposition
 *
 * Theorem: det(P A) = det(L U) = det(U) = product of diagonal elements of U.
 * det(A) = (-1)^{#transpositions} * product(diag(U)).
 *
 * Invariance: det(T A T^{-1}) = det(T) det(A) det(T^{-1}) = det(A).
 *             So determinant is preserved under similarity transform.
 * ========================================================================= */

double matrix_determinant(const Matrix *a) {
    if (!a || a->rows != a->cols) return NAN;
    int n = a->rows;
    if (n == 0) return 1.0; /* convention: det of empty matrix is 1 */

    Matrix *lu = matrix_copy(a);
    if (!lu) return NAN;

    int *piv = lu_decompose(lu);
    if (!piv) { matrix_destroy(lu); return 0.0; } /* singular */

    /* Count permutation transpositions via cycle decomposition */
    int transpositions = 0;
    int *visited = (int*)calloc((size_t)n, sizeof(int));
    for (int i = 0; i < n; i++) {
        if (visited[i]) continue;
        int j = i, cycle_len = 0;
        while (!visited[j]) {
            visited[j] = 1;
            j = piv[j];
            cycle_len++;
        }
        transpositions += cycle_len - 1;
    }
    free(visited);

    double det = 1.0;
    for (int i = 0; i < n; i++) det *= lu->data[i][i];
    if (transpositions % 2 == 1) det = -det;

    free(piv);
    matrix_destroy(lu);
    return det;
}

/* =========================================================================
 * L3: Trace — tr(A) = sum_i a_{ii}
 * Invariant under similarity: tr(TAT^{-1}) = tr(A T^{-1} T) = tr(A).
 * Also equals sum of eigenvalues (with multiplicities).
 * ========================================================================= */

double matrix_trace(const Matrix *a) {
    if (!a || a->rows != a->cols) return NAN;
    double tr = 0.0;
    for (int i = 0; i < a->rows; i++) tr += a->data[i][i];
    return tr;
}

/* =========================================================================
 * L4: Matrix Inverse — via LU decomposition
 * Solve A X = I column by column, storing X in inv.
 * O(n^3). Returns NULL for singular matrices.
 *
 * Theorem: (TAT^{-1})^{-1} = T A^{-1} T^{-1}.
 * ========================================================================= */

Matrix* matrix_inverse(const Matrix *a) {
    if (!a || a->rows != a->cols || a->rows == 0) return NULL;
    int n = a->rows;

    Matrix *lu = matrix_copy(a);
    if (!lu) return NULL;

    int *piv = lu_decompose(lu);
    if (!piv) { matrix_destroy(lu); return NULL; }

    Matrix *inv = matrix_create(n, n);
    if (!inv) { free(piv); matrix_destroy(lu); return NULL; }

    double *col = (double*)malloc((size_t)n * sizeof(double));
    if (!col) {
        free(piv); matrix_destroy(lu); matrix_destroy(inv);
        return NULL;
    }

    for (int j = 0; j < n; j++) {
        memset(col, 0, (size_t)n * sizeof(double));
        col[j] = 1.0; /* solve for j-th column of I */
        lu_solve(lu, piv, col, n);
        for (int i = 0; i < n; i++) inv->data[i][j] = col[i];
    }

    free(col);
    free(piv);
    matrix_destroy(lu);
    return inv;
}

/* =========================================================================
 * L5: Linear System Solver — solve A x = b
 * ========================================================================= */

Matrix* matrix_solve(const Matrix *A, const Matrix *b) {
    if (!A || !b || A->rows != A->cols || A->rows != b->rows || b->cols != 1)
        return NULL;
    int n = A->rows;

    Matrix *lu = matrix_copy(A);
    if (!lu) return NULL;

    int *piv = lu_decompose(lu);
    if (!piv) { matrix_destroy(lu); return NULL; }

    double *x = (double*)malloc((size_t)n * sizeof(double));
    if (!x) { free(piv); matrix_destroy(lu); return NULL; }

    for (int i = 0; i < n; i++) x[i] = b->data[i][0];
    lu_solve(lu, piv, x, n);

    Matrix *result = matrix_create(n, 1);
    if (result)
        for (int i = 0; i < n; i++) result->data[i][0] = x[i];

    free(x); free(piv); matrix_destroy(lu);
    return result;
}

/* =========================================================================
 * L3: Frobenius Norm — ||A||_F = sqrt(sum_{i,j} a_{ij}^2) = sqrt(tr(A^T A))
 * Invariant under orthogonal similarity transforms.
 * ========================================================================= */

double matrix_frobenius_norm(const Matrix *a) {
    if (!a) return NAN;
    double ss = 0.0;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++) {
            double v = a->data[i][j];
            ss += v * v;
        }
    return sqrt(ss);
}

/* =========================================================================
 * L5: Eigenvalue Computation — QR Algorithm with Wilkinson Shift
 *
 * Implements the implicit-shift QR algorithm for real matrices.
 * Steps:
 *   1. Reduce A to upper Hessenberg form via Householder reflections
 *   2. QR iteration with Wilkinson shift (eigenvalue of trailing 2x2)
 *   3. Deflation when subdiagonal elements converge to zero
 *
 * Handles real eigenvalues (deflated one at a time) and complex conjugate
 * pairs (extracted from 2x2 diagonal blocks).
 *
 * Convergence: cubic with Wilkinson shift.
 * O(n^3) for Hessenberg reduction + O(n^2) per QR iteration.
 *
 * Reference: Watkins, "Fundamentals of Matrix Computations" (2010), Ch.5
 *            Golub & Van Loan, "Matrix Computations" (2013), Ch.7
 * ========================================================================= */

/* Apply Givens rotation to two values: [a;b] := G^T * [a;b] */
static void givens_rot(double *a, double *b, double c, double s) {
    double ta = *a, tb = *b;
    *a =  c * ta + s * tb;
    *b = -s * ta + c * tb;
}

/* Reduce A to upper Hessenberg form via Householder reflections.
 * A = Q^T * H * Q where H is upper Hessenberg and Q is orthogonal.
 * Only H is stored (in-place on A). O(n^3). */
static void to_hessenberg(Matrix *A) {
    int n = A->rows;
    for (int k = 0; k < n - 2; k++) {
        /* Norm of subdiagonal portion of column k */
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++)
            sigma += A->data[i][k] * A->data[i][k];
        if (sigma < 1e-30) continue;

        double x1 = A->data[k+1][k];
        double alpha = (x1 > 0) ? -sqrt(sigma) : sqrt(sigma);
        double r = sqrt(2.0 * alpha * (alpha - x1));
        if (r < 1e-30) continue;

        /* Householder vector v */
        double *v = (double*)calloc((size_t)n, sizeof(double));
        if (!v) continue;
        v[k+1] = (x1 - alpha) / r;
        for (int i = k + 2; i < n; i++) v[i] = A->data[i][k] / r;

        /* Apply P = I - 2 v v^T from left: H = P * A */
        for (int j = k; j < n; j++) {
            double dot = 0.0;
            for (int i = k + 1; i < n; i++) dot += v[i] * A->data[i][j];
            for (int i = k + 1; i < n; i++) A->data[i][j] -= 2.0 * v[i] * dot;
        }

        /* Apply P from right: H = H * P */
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int j = k + 1; j < n; j++) dot += A->data[i][j] * v[j];
            for (int j = k + 1; j < n; j++) A->data[i][j] -= 2.0 * dot * v[j];
        }

        free(v);
    }
}

/* Single-shift QR step on current trailing submatrix of size p.
 * Returns: 0 = deflate 1x1 block, 2 = complex pair detected, 1 = iterate more */
static int qr_iteration(Matrix *H, int p, double tol) {
    if (p < 2) return 0;

    /* Check if H[p-1][p-2] is negligible → deflate 1x1 */
    double sub = fabs(H->data[p-1][p-2]);
    double ref = fabs(H->data[p-1][p-1]) + fabs(H->data[p-2][p-2]);
    if (sub <= tol * (ref > 1e-15 ? ref : 1.0))
        return 0;

    /* Check if H[p-2][p-3] is negligible → process 2x2 trailing block */
    if (p >= 3) {
        double sub2 = fabs(H->data[p-2][p-3]);
        double ref2 = fabs(H->data[p-2][p-2]) + fabs(H->data[p-3][p-3]);
        if (sub2 <= tol * (ref2 > 1e-15 ? ref2 : 1.0)) {
            /* Examine 2x2 block for complex conjugate pair */
            double a = H->data[p-2][p-2], b = H->data[p-2][p-1];
            double c = H->data[p-1][p-2], d = H->data[p-1][p-1];
            double tr = a + d;
            double dt = a * d - b * c;
            double disc = tr * tr - 4.0 * dt;
            if (disc < -1e-15) return 2; /* complex pair */
            /* Real eigenvalues — let normal iteration handle them */
        }
    }

    /* Wilkinson shift: eigenvalue of trailing 2x2 closest to H[p-1][p-1] */
    double a = H->data[p-2][p-2], b = H->data[p-2][p-1];
    double cv = H->data[p-1][p-2], d = H->data[p-1][p-1];
    double tr = a + d;
    double dt = a * d - b * cv;
    double disc = tr * tr - 4.0 * dt;
    double shift;
    if (disc >= 0) {
        double s1 = (tr + sqrt(disc)) / 2.0;
        double s2 = (tr - sqrt(disc)) / 2.0;
        shift = (fabs(s1 - d) < fabs(s2 - d)) ? s1 : s2;
    } else {
        shift = tr / 2.0; /* use real part if complex */
    }

    /* Bulge-chasing QR step with implicit shift */
    double x = H->data[0][0] - shift;
    double z = H->data[1][0];

    for (int k = 0; k < p - 1; k++) {
        double r = hypot(x, z);
        if (r < 1e-30) { x = r; z = 0.0; continue; }
        double cs = x / r, sn = z / r;

        /* Apply Givens to rows k..p-1 */
        for (int j = k; j < p; j++)
            givens_rot(&H->data[k][j], &H->data[k+1][j], cs, sn);

        /* Apply Givens to columns 0..k+1 (right multiply by G):
         * H*G means [H[i][k]; H[i][k+1]] = [c*H[i][k]+s*H[i][k+1];
         *                                     -s*H[i][k]+c*H[i][k+1]]
         * Note: +sn for right multiply, NOT -sn */
        for (int i = 0; i <= k + 1 && i < p; i++)
            givens_rot(&H->data[i][k], &H->data[i][k+1], cs, sn);

        if (k < p - 2) {
            x = H->data[k+1][k];
            z = H->data[k+2][k];
        }
    }
    return 1;
}

double* matrix_eigenvalues(const Matrix *a, int max_iter, double tol) {
    if (!a || a->rows != a->cols || a->rows < 1) return NULL;
    int n = a->rows;

    if (n == 1) {
        double *eig = (double*)malloc(2 * sizeof(double));
        if (!eig) return NULL;
        eig[0] = a->data[0][0]; eig[1] = 0.0;
        return eig;
    }

    Matrix *H = matrix_copy(a);
    if (!H) return NULL;

    to_hessenberg(H);

    double *eig = (double*)calloc((size_t)(2 * n), sizeof(double));
    if (!eig) { matrix_destroy(H); return NULL; }

    int p = n;
    while (p > 1 && max_iter > 0) {
        int res = qr_iteration(H, p, tol);
        max_iter--;

        if (res == 0) {
            /* Real eigenvalue converged at H[p-1][p-1] */
            eig[2*(p-1)]   = H->data[p-1][p-1];
            eig[2*(p-1)+1] = 0.0;
            p--;
        } else if (res == 2) {
            /* Complex pair from trailing 2x2 */
            double a11 = H->data[p-2][p-2], a12 = H->data[p-2][p-1];
            double a21 = H->data[p-1][p-2], a22 = H->data[p-1][p-1];
            double tr = a11 + a22;
            double dt = a11 * a22 - a12 * a21;
            double disc = tr * tr - 4.0 * dt;
            if (disc < 0) {
                double re = tr / 2.0;
                double im = sqrt(-disc) / 2.0;
                eig[2*(p-2)]   = re;  eig[2*(p-2)+1] = im;
                eig[2*(p-1)]   = re;  eig[2*(p-1)+1] = -im;
            } else {
                double sq = sqrt(disc);
                eig[2*(p-2)]   = (tr + sq) / 2.0;  eig[2*(p-2)+1] = 0.0;
                eig[2*(p-1)]   = (tr - sq) / 2.0;  eig[2*(p-1)+1] = 0.0;
            }
            p -= 2;
        }
        /* else: continue iterating */
    }

    /* Any remaining unconverged: use diagonal as estimate */
    for (int i = 0; i < p; i++) {
        eig[2*i]   = H->data[i][i];
        eig[2*i+1] = 0.0;
    }

    matrix_destroy(H);
    return eig;
}

/* =========================================================================
 * L5: Spectral Norm — largest singular value via power iteration
 * ||A||_2 = sigma_max(A) = sqrt(lambda_max(A^T A))
 *
 * Power iteration on A^T A converges to the dominant eigenvalue.
 * O(n^2) per iteration. Linear convergence rate depends on
 * sigma_1 / sigma_2.
 * ========================================================================= */

double matrix_spectral_norm(const Matrix *a, int max_iter, double tol) {
    if (!a) return NAN;
    int m = a->rows, nc = a->cols;

    double *v  = (double*)malloc((size_t)nc * sizeof(double));
    double *Av = (double*)malloc((size_t)m  * sizeof(double));
    double *ATAv = (double*)malloc((size_t)nc * sizeof(double));
    if (!v || !Av || !ATAv) {
        free(v); free(Av); free(ATAv);
        return NAN;
    }

    double init_norm = sqrt((double)nc);
    for (int j = 0; j < nc; j++) v[j] = 1.0 / init_norm;

    double lambda = 0.0;
    for (int iter = 0; iter < max_iter; iter++) {
        /* Av = A * v */
        for (int i = 0; i < m; i++) {
            Av[i] = 0.0;
            for (int j = 0; j < nc; j++)
                Av[i] += a->data[i][j] * v[j];
        }

        /* ATAv = A^T * Av */
        for (int j = 0; j < nc; j++) {
            ATAv[j] = 0.0;
            for (int i = 0; i < m; i++)
                ATAv[j] += a->data[i][j] * Av[i];
        }

        /* Rayleigh quotient */
        double num = 0.0, den = 0.0;
        for (int j = 0; j < nc; j++) {
            num += v[j] * ATAv[j];
            den += v[j] * v[j];
        }
        double lambda_old = lambda;
        lambda = num / den;

        /* Normalize */
        double nrm = 0.0;
        for (int j = 0; j < nc; j++) nrm += ATAv[j] * ATAv[j];
        nrm = sqrt(nrm);
        if (nrm < 1e-30) break;
        for (int j = 0; j < nc; j++) v[j] = ATAv[j] / nrm;

        if (fabs(lambda - lambda_old) < tol * (fabs(lambda) + 1e-15)) break;
    }

    free(v); free(Av); free(ATAv);
    return sqrt(lambda > 0 ? lambda : 0.0);
}

/* =========================================================================
 * L5: Matrix Exponential — exp(A) via Scaling and Squaring
 *
 * exp(A) = (exp(A / 2^k))^{2^k}
 * where the inner exp is computed via truncated Taylor series.
 * Scaling factor k chosen so that ||A/2^k||_F < 0.5 for fast convergence.
 *
 * Reference: Moler & Van Loan, "Nineteen Dubious Ways to Compute the
 *            Exponential of a Matrix, Twenty-Five Years Later" (2003),
 *            SIAM Review.
 * ========================================================================= */

Matrix* matrix_exponential(const Matrix *a, int terms) {
    if (!a || a->rows != a->cols) return NULL;
    int n = a->rows;

    /* Scale: find k such that ||A/2^k||_F < 0.5 */
    double nrm = matrix_frobenius_norm(a);
    int k = 0;
    double scale = 1.0;
    while (nrm * scale > 0.5 && k < 30) {
        scale /= 2.0;
        k++;
    }

    /* Compute exp(A_scaled) via Taylor series */
    Matrix *As = matrix_scale(a, scale);
    if (!As) return NULL;

    Matrix *result = matrix_identity(n);
    Matrix *pow_term = matrix_identity(n);
    if (!result || !pow_term) {
        matrix_destroy(As); matrix_destroy(result); matrix_destroy(pow_term);
        return NULL;
    }

    double factorial = 1.0;
    for (int t = 1; t < terms; t++) {
        /* pow_term = pow_term * As = As^t */
        Matrix *next_pow = matrix_multiply(pow_term, As);
        matrix_destroy(pow_term);
        if (!next_pow) break;
        pow_term = next_pow;

        factorial *= (double)t;

        /* Add pow_term / t! */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                result->data[i][j] += pow_term->data[i][j] / factorial;

        /* Convergence: max element in current term */
        double max_term = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double v = fabs(pow_term->data[i][j] / factorial);
                if (v > max_term) max_term = v;
            }
        if (max_term < 1e-15) break;
    }

    matrix_destroy(pow_term);
    matrix_destroy(As);

    /* Repeated squaring: result = result^{2^k} */
    for (int s = 0; s < k; s++) {
        Matrix *sq = matrix_multiply(result, result);
        matrix_destroy(result);
        result = sq;
        if (!result) return NULL;
    }

    return result;
}

/* =========================================================================
 * L4: Matrix Polynomial — p(A) = sum c_k A^k via Horner's method
 * p(A) = c_0 I + A * (c_1 I + A * (c_2 I + ... + A * c_deg I)...)
 * O(deg * n^3). Used for Cayley-Hamilton verification.
 * ========================================================================= */

Matrix* matrix_polynomial(const Matrix *a, const double *coeffs, int deg) {
    if (!a || !coeffs || a->rows != a->cols || deg < 0) return NULL;
    int n = a->rows;

    Matrix *result = NULL;
    for (int k = deg; k >= 0; k--) {
        if (!result) {
            result = matrix_identity(n);
            if (!result) return NULL;
            for (int i = 0; i < n; i++) result->data[i][i] = coeffs[k];
        } else {
            Matrix *temp = matrix_multiply(result, a);
            matrix_destroy(result);
            if (!temp) return NULL;
            result = temp;
            for (int i = 0; i < n; i++) result->data[i][i] += coeffs[k];
        }
    }
    return result;
}

/* =========================================================================
 * L3: Resolvent — (sI - A)^{-1} for real frequency s
 * Appears in transfer function: G(s) = C (sI-A)^{-1} B + D.
 * For complex s, requires complex arithmetic — not implemented here.
 * ========================================================================= */

Matrix* matrix_resolvent(const Matrix *A, double s_re, double s_im) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;

    if (fabs(s_im) > 1e-15) {
        /* Complex resolvent needs complex matrix operations.
         * Handle via realification to 2n x 2n block matrix. */
        return NULL;
    }

    Matrix *sIA = matrix_create(n, n);
    if (!sIA) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            sIA->data[i][j] = -A->data[i][j];
        sIA->data[i][i] += s_re;
    }

    Matrix *resolvent = matrix_inverse(sIA);
    matrix_destroy(sIA);
    return resolvent;
}

/* =========================================================================
 * L2: Markov Parameters — h_k = C A^{k-1} B (impulse response matrices)
 *
 * For continuous-time, these are the coefficients in the Laurent expansion
 * of the transfer function: G(s) = D + sum_{k=1}^{inf} h_k / s^k.
 *
 * Theorem (Chen SS3.4): Markov parameters are invariant under similarity
 * transform: C~ A~^{k-1} B~ = C T^{-1} (TAT^{-1})^{k-1} T B = C A^{k-1} B.
 *
 * @param sys  State-space model
 * @param K    Number of Markov parameters (h_0 = D, h_1 = CB, ...)
 * @return     Array of K p-by-m matrices; caller frees each.
 * ========================================================================= */

Matrix** ss_markov_parameters(const SSModel *sys, int K) {
    if (!sys || K <= 0) return NULL;

    Matrix **hk = (Matrix**)calloc((size_t)K, sizeof(Matrix*));
    if (!hk) return NULL;

    /* h_0 = D */
    hk[0] = matrix_copy(&sys->D);
    if (!hk[0]) { free(hk); return NULL; }
    if (K == 1) return hk;

    /* h_1 = C * B */
    hk[1] = matrix_multiply(&sys->C, &sys->B);
    if (!hk[1]) {
        matrix_destroy(hk[0]); free(hk);
        return NULL;
    }
    if (K == 2) return hk;

    /* Build A^{k-1} iteratively */
    Matrix *A_pow = matrix_copy(&sys->A);
    if (!A_pow) {
        for (int i = 0; i < 2; i++) matrix_destroy(hk[i]);
        free(hk); return NULL;
    }

    for (int k = 2; k < K; k++) {
        Matrix *CAk = matrix_multiply(&sys->C, A_pow);
        if (!CAk) break;
        hk[k] = matrix_multiply(CAk, &sys->B);
        matrix_destroy(CAk);

        if (k < K - 1) {
            Matrix *next = matrix_multiply(A_pow, &sys->A);
            matrix_destroy(A_pow);
            A_pow = next;
            if (!A_pow) break;
        }
    }
    matrix_destroy(A_pow);
    return hk;
}

/* =========================================================================
 * L1: State-Space Model Lifecycle
 * ========================================================================= */

SSModel* ss_model_create(int n, int m, int p) {
    if (n <= 0 || m < 0 || p < 0) return NULL;
    SSModel *sys = (SSModel*)calloc(1, sizeof(SSModel));
    if (!sys) return NULL;
    sys->n = n; sys->m = m; sys->p = p;

    Matrix *A = matrix_create(n, n);
    Matrix *B = matrix_create(n, m);
    Matrix *C = matrix_create(p, n);
    Matrix *D = matrix_create(p, m);
    if (!A || !B || !C || !D) {
        matrix_destroy(A); matrix_destroy(B);
        matrix_destroy(C); matrix_destroy(D);
        free(sys); return NULL;
    }
    sys->A = *A; free(A);
    sys->B = *B; free(B);
    sys->C = *C; free(C);
    sys->D = *D; free(D);
    return sys;
}

void ss_model_destroy(SSModel *sys) {
    if (!sys) return;
    if (sys->A.data) { free(sys->A.data[0]); free(sys->A.data); }
    if (sys->B.data) { free(sys->B.data[0]); free(sys->B.data); }
    if (sys->C.data) { free(sys->C.data[0]); free(sys->C.data); }
    if (sys->D.data) { free(sys->D.data[0]); free(sys->D.data); }
    free(sys);
}

SSModel* ss_model_copy(const SSModel *sys) {
    if (!sys) return NULL;
    SSModel *cpy = ss_model_create(sys->n, sys->m, sys->p);
    if (!cpy) return NULL;
    for (int i = 0; i < sys->n; i++)
        for (int j = 0; j < sys->n; j++)
            cpy->A.data[i][j] = sys->A.data[i][j];
    for (int i = 0; i < sys->n; i++)
        for (int j = 0; j < sys->m; j++)
            cpy->B.data[i][j] = sys->B.data[i][j];
    for (int i = 0; i < sys->p; i++)
        for (int j = 0; j < sys->n; j++)
            cpy->C.data[i][j] = sys->C.data[i][j];
    for (int i = 0; i < sys->p; i++)
        for (int j = 0; j < sys->m; j++)
            cpy->D.data[i][j] = sys->D.data[i][j];
    return cpy;
}

void ss_model_print(const SSModel *sys) {
    if (!sys) {
        printf("SSModel: NULL\n");
        return;
    }
    printf("SSModel: n=%d, m=%d, p=%d\n", sys->n, sys->m, sys->p);
    matrix_print(&sys->A, "A");
    matrix_print(&sys->B, "B");
    matrix_print(&sys->C, "C");
    matrix_print(&sys->D, "D");
}

/* =========================================================================
 * L1/L2: Similarity Transformation — x = T z
 *
 * Given a nonsingular transformation matrix T in R^{n x n},
 * the state vector transforms as x = T z.
 *
 * Transformed system:
 *   A_tilde = T A T^{-1}    (system dynamics in new coordinates)
 *   B_tilde = T B           (input mapping)
 *   C_tilde = C T^{-1}      (output mapping)
 *   D_tilde = D             (feedthrough is invariant)
 *
 * Theorem (Chen SS3.4, Kailath SS2.4): Transfer function invariance.
 *   G(s) = C(sI-A)^{-1}B + D = C_tilde(sI-A_tilde)^{-1}B_tilde + D_tilde
 *
 * Proof:
 *   C_tilde(sI-A_tilde)^{-1}B_tilde
 *   = (CT^{-1})(T(sI-A)T^{-1})^{-1}(TB)
 *   = (CT^{-1}) T (sI-A)^{-1} T^{-1} (TB)
 *   = C (sI-A)^{-1} B
 *
 * This is the fundamental fact that state-space realizations form
 * equivalence classes under similarity transformation.
 * ========================================================================= */

SSModel* ss_similarity_transform(const SSModel *sys, const Matrix *T) {
    if (!sys || !T || T->rows != T->cols || T->rows != sys->n) return NULL;

    /* Compute T^{-1} */
    Matrix *T_inv = matrix_inverse(T);
    if (!T_inv) return NULL;

    /* A_tilde = T * A * T^{-1} */
    Matrix *TA = matrix_multiply(T, &sys->A);
    if (!TA) { matrix_destroy(T_inv); return NULL; }
    Matrix *A_new = matrix_multiply(TA, T_inv);
    matrix_destroy(TA);

    /* B_tilde = T * B */
    Matrix *B_new = matrix_multiply(T, &sys->B);

    /* C_tilde = C * T^{-1} */
    Matrix *C_new = matrix_multiply(&sys->C, T_inv);
    matrix_destroy(T_inv);

    if (!A_new || !B_new || !C_new) {
        matrix_destroy(A_new); matrix_destroy(B_new); matrix_destroy(C_new);
        return NULL;
    }

    SSModel *result = ss_model_create(sys->n, sys->m, sys->p);
    if (!result) {
        matrix_destroy(A_new); matrix_destroy(B_new); matrix_destroy(C_new);
        return NULL;
    }

    /* Transfer ownership: free embedded matrix data,
     * then copy over from heap-allocated A_new/B_new/C_new.
     * Note: result->A etc. are embedded Matrix structs (not heap ptrs),
     * so we free their internal data arrays only. */
    free(result->A.data[0]); free(result->A.data);
    free(result->B.data[0]); free(result->B.data);
    free(result->C.data[0]); free(result->C.data);
    result->A = *A_new; free(A_new);
    result->B = *B_new; free(B_new);
    result->C = *C_new; free(C_new);

    /* D is invariant */
    for (int i = 0; i < sys->p; i++)
        for (int j = 0; j < sys->m; j++)
            result->D.data[i][j] = sys->D.data[i][j];

    return result;
}

/* =========================================================================
 * L4: Eigenvalue Invariance Verification
 *
 * Theorem: det(sI - A) = det(sI - TAT^{-1})
 * Proof: det(sI - TAT^{-1}) = det(T(sI-A)T^{-1})
 *        = det(T)det(sI-A)det(T^{-1}) = det(sI-A)
 *
 * This function verifies numerically that eigenvalues are preserved.
 * Uses nearest-neighbor matching between eigenvalue sets.
 * ========================================================================= */

double ss_verify_eigenvalue_invariance(const SSModel *sys, const Matrix *T,
                                        int max_iter, double tol) {
    SSModel *trans = ss_similarity_transform(sys, T);
    if (!trans) return INFINITY;

    double *e1 = matrix_eigenvalues(&sys->A, max_iter, tol);
    double *e2 = matrix_eigenvalues(&trans->A, max_iter, tol);
    if (!e1 || !e2) {
        free(e1); free(e2); ss_model_destroy(trans);
        return INFINITY;
    }

    double max_diff = 0.0;
    int *used = (int*)calloc((size_t)sys->n, sizeof(int));
    if (!used) { free(e1); free(e2); ss_model_destroy(trans); return INFINITY; }

    for (int i = 0; i < sys->n; i++) {
        double best = INFINITY;
        int best_j = -1;
        for (int j = 0; j < sys->n; j++) {
            if (used[j]) continue;
            double diff = hypot(e1[2*i]-e2[2*j], e1[2*i+1]-e2[2*j+1]);
            if (diff < best) { best = diff; best_j = j; }
        }
        if (best_j >= 0) {
            used[best_j] = 1;
            if (best > max_diff) max_diff = best;
        }
    }

    free(used); free(e1); free(e2);
    ss_model_destroy(trans);
    return max_diff;
}

/* =========================================================================
 * L4: Transfer Function Invariance via Markov Parameters
 *
 * Since the transfer function G(s) is uniquely determined by its Markov
 * parameters (impulse response matrices), comparing Markov parameters
 * provides a sufficient test for transfer function invariance.
 * ========================================================================= */

double ss_verify_transfer_function_invariance(const SSModel *sys,
                                               const Matrix *T, int K) {
    SSModel *trans = ss_similarity_transform(sys, T);
    if (!trans) return INFINITY;

    Matrix **h1 = ss_markov_parameters(sys, K);
    Matrix **h2 = ss_markov_parameters(trans, K);
    if (!h1 || !h2) {
        if (h1) { for (int i=0;i<K;i++) matrix_destroy(h1[i]); free(h1); }
        if (h2) { for (int i=0;i<K;i++) matrix_destroy(h2[i]); free(h2); }
        ss_model_destroy(trans); return INFINITY;
    }

    double max_diff = 0.0;
    for (int k = 0; k < K; k++) {
        if (!h1[k] || !h2[k]) continue;
        for (int i = 0; i < sys->p; i++)
            for (int j = 0; j < sys->m; j++) {
                double diff = fabs(h1[k]->data[i][j] - h2[k]->data[i][j]);
                if (diff > max_diff) max_diff = diff;
            }
    }

    for (int k = 0; k < K; k++) {
        matrix_destroy(h1[k]); matrix_destroy(h2[k]);
    }
    free(h1); free(h2);
    ss_model_destroy(trans);
    return max_diff;
}

/* =========================================================================
 * L4: Compute Transformation Between Two Realizations
 *
 * Given two controllable SISO realizations of the same system,
 * T = Ctrb_2 * (Ctrb_1)^{-1}  satisfies A_2 = T A_1 T^{-1}.
 *
 * This follows from the fact that for SISO systems in controllable form,
 * the controllability matrix is nonsingular and defines the coordinate basis.
 * ========================================================================= */

Matrix* ss_compute_transformation(const SSModel *sys1, const SSModel *sys2) {
    if (!sys1 || !sys2 || sys1->n != sys2->n) return NULL;

    Matrix *Ctrb1 = ss_controllability_matrix(sys1);
    if (!Ctrb1) return NULL;
    if (Ctrb1->rows != Ctrb1->cols) {
        matrix_destroy(Ctrb1);
        return NULL; /* multi-input requires pseudoinverse */
    }

    Matrix *Ctrb1_inv = matrix_inverse(Ctrb1);
    matrix_destroy(Ctrb1);
    if (!Ctrb1_inv) return NULL;

    Matrix *Ctrb2 = ss_controllability_matrix(sys2);
    if (!Ctrb2) { matrix_destroy(Ctrb1_inv); return NULL; }

    if (Ctrb2->rows != Ctrb1_inv->rows) {
        matrix_destroy(Ctrb1_inv); matrix_destroy(Ctrb2);
        return NULL;
    }

    Matrix *T = matrix_multiply(Ctrb2, Ctrb1_inv);
    matrix_destroy(Ctrb1_inv);
    matrix_destroy(Ctrb2);
    return T;
}

/* =========================================================================
 * L4: Controllability/Observability Rank Invariance
 *
 * Theorem: rank([B AB ... A^{n-1}B]) = rank([T B (TAT^{-1})(T B) ...])
 * These ranks are invariant under similarity transform since the
 * controllability subspace is coordinate-independent.
 * ========================================================================= */

static int matrix_numerical_rank(const Matrix *m, double tol) {
    if (!m) return -1;
    int nr = m->rows, nc = m->cols;
    Matrix *lu = matrix_copy(m);
    if (!lu) return -1;

    int rank = 0;
    int row = 0;
    for (int col = 0; col < nc && row < nr; col++) {
        double max_val = 0.0;
        int max_row = row;
        for (int i = row; i < nr; i++) {
            double val = fabs(lu->data[i][col]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < tol) continue;

        /* Swap data values, not row pointers */
        if (max_row != row) {
            for (int j = 0; j < nc; j++) {
                double tmp = lu->data[row][j];
                lu->data[row][j] = lu->data[max_row][j];
                lu->data[max_row][j] = tmp;
            }
        }
        rank++;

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

int ss_controllability_rank_invariant(const SSModel *sys, const Matrix *T,
                                       double tol) {
    Matrix *C_orig = ss_controllability_matrix(sys);
    if (!C_orig) return 0;

    SSModel *trans = ss_similarity_transform(sys, T);
    if (!trans) { matrix_destroy(C_orig); return 0; }

    Matrix *C_trans = ss_controllability_matrix(trans);
    int result = 0;
    if (C_trans) {
        int r1 = matrix_numerical_rank(C_orig, tol);
        int r2 = matrix_numerical_rank(C_trans, tol);
        result = (r1 == r2) ? 1 : 0;
        matrix_destroy(C_trans);
    }

    matrix_destroy(C_orig);
    ss_model_destroy(trans);
    return result;
}

int ss_observability_rank_invariant(const SSModel *sys, const Matrix *T,
                                     double tol) {
    Matrix *O_orig = ss_observability_matrix(sys);
    if (!O_orig) return 0;

    SSModel *trans = ss_similarity_transform(sys, T);
    if (!trans) { matrix_destroy(O_orig); return 0; }

    Matrix *O_trans = ss_observability_matrix(trans);
    int result = 0;
    if (O_trans) {
        int r1 = matrix_numerical_rank(O_orig, tol);
        int r2 = matrix_numerical_rank(O_trans, tol);
        result = (r1 == r2) ? 1 : 0;
        matrix_destroy(O_trans);
    }

    matrix_destroy(O_orig);
    ss_model_destroy(trans);
    return result;
}

/* =========================================================================
 * L4: Controllability and Observability Matrices
 *
 * Controllability matrix: Ctrb = [B, AB, A^2 B, ..., A^{n-1} B]
 *   Size: n x (n*m).  System controllable iff rank(Ctrb) = n.
 *
 * Observability matrix: Obsv = [C; CA; CA^2; ...; CA^{n-1}]
 *   Size: (n*p) x n.  System observable iff rank(Obsv) = n.
 *
 * Theorem (Kalman, 1960): These rank conditions are necessary and
 * sufficient for controllability/observability of LTI systems.
 * ========================================================================= */

Matrix* ss_controllability_matrix(const SSModel *sys) {
    if (!sys || sys->n <= 0) return NULL;
    int n = sys->n, m = sys->m;

    Matrix *Ctrb = matrix_create(n, n * m);
    if (!Ctrb) return NULL;

    /* First block: B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            Ctrb->data[i][j] = sys->B.data[i][j];

    /* Iterate: A_pow_B tracks A^{k-1} B */
    Matrix *A_pow_B = matrix_copy(&sys->B);
    if (!A_pow_B) { matrix_destroy(Ctrb); return NULL; }

    for (int k = 1; k < n; k++) {
        Matrix *next = matrix_multiply(&sys->A, A_pow_B);
        matrix_destroy(A_pow_B);
        if (!next) { matrix_destroy(Ctrb); return NULL; }
        A_pow_B = next;

        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                Ctrb->data[i][k * m + j] = A_pow_B->data[i][j];
    }
    matrix_destroy(A_pow_B);
    return Ctrb;
}

Matrix* ss_observability_matrix(const SSModel *sys) {
    if (!sys || sys->n <= 0) return NULL;
    int n = sys->n, p = sys->p;

    Matrix *Obsv = matrix_create(n * p, n);
    if (!Obsv) return NULL;

    /* First block row: C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            Obsv->data[i][j] = sys->C.data[i][j];

    /* Iterate: C_A_pow tracks C A^{k-1} */
    Matrix *C_A_pow = matrix_copy(&sys->C);
    if (!C_A_pow) { matrix_destroy(Obsv); return NULL; }

    for (int k = 1; k < n; k++) {
        Matrix *next = matrix_multiply(C_A_pow, &sys->A);
        matrix_destroy(C_A_pow);
        if (!next) { matrix_destroy(Obsv); return NULL; }
        C_A_pow = next;

        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                Obsv->data[k * p + i][j] = C_A_pow->data[i][j];
    }
    matrix_destroy(C_A_pow);
    return Obsv;
}

/* =========================================================================
 * L5: Output Utilities
 * ========================================================================= */

void matrix_print(const Matrix *m, const char *label) {
    if (!m) {
        printf("%s: NULL\n", label ? label : "matrix");
        return;
    }
    printf("%s (%dx%d):\n", label ? label : "matrix", m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        printf("  ");
        for (int j = 0; j < m->cols; j++)
            printf("% 10.6f ", m->data[i][j]);
        printf("\n");
    }
}

double matrix_compare(const Matrix *a, const Matrix *b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return INFINITY;
    double max_diff = 0.0;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++) {
            double diff = fabs(a->data[i][j] - b->data[i][j]);
            if (diff > max_diff) max_diff = diff;
        }
    return max_diff;
}
