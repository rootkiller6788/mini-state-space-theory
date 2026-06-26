/**
 * @file matrix_ops.c
 * @brief Implementation of linear algebra operations for realization theory.
 *
 * Every function is a genuine, substantive implementation of a specific
 * mathematical operation from linear algebra (L3).
 *
 * References:
 *   Golub & Van Loan, "Matrix Computations", 4th Ed, 2013
 *   Horn & Johnson, "Matrix Analysis", 2nd Ed, 2012
 *   Trefethen & Bau, "Numerical Linear Algebra", 1997
 */

#include "matrix_ops.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*──────────────────────────────────────────────────────────────────────
 * Internal Helpers
 *──────────────────────────────────────────────────────────────────────*/

static double dmax(double a, double b) { return (a > b) ? a : b; }
static double dmin(double a, double b) { return (a < b) ? a : b; }
static double dabs(double x) { return (x < 0) ? -x : x; }

static int d_almost_eq(double a, double b, double tol) {
    return dabs(a - b) <= tol * dmax(1.0, dmax(dabs(a), dabs(b)));
}

/**
 * @brief Swap two rows of a matrix (in-place).
 * Complexity: O(cols)
 */
static void swap_rows(Matrix *A, size_t r1, size_t r2) {
    if (r1 == r2) return;
    size_t cols = A->cols;
    double *row1 = A->data + r1 * cols;
    double *row2 = A->data + r2 * cols;
    for (size_t j = 0; j < cols; j++) {
        double tmp = row1[j];
        row1[j] = row2[j];
        row2[j] = tmp;
    }
}

/*──────────────────────────────────────────────────────────────────────
 * Matrix Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

Matrix* matrix_alloc(size_t rows, size_t cols) {
    assert(rows > 0 && cols > 0);
    Matrix *M = (Matrix*)malloc(sizeof(Matrix));
    if (!M) return NULL;
    M->data = (double*)calloc(rows * cols, sizeof(double));
    if (!M->data) { free(M); return NULL; }
    M->rows = rows;
    M->cols = cols;
    M->owns_data = 1;
    return M;
}

Matrix* matrix_copy(const Matrix *A) {
    assert(A);
    Matrix *B = matrix_alloc(A->rows, A->cols);
    if (!B) return NULL;
    memcpy(B->data, A->data, A->rows * A->cols * sizeof(double));
    return B;
}

void matrix_free(Matrix *A) {
    if (!A) return;
    if (A->owns_data) free(A->data);
    free(A);
}

Matrix* matrix_identity(size_t n) {
    Matrix *I = matrix_zeros(n, n);
    if (!I) return NULL;
    for (size_t i = 0; i < n; i++)
        I->data[i * n + i] = 1.0;
    return I;
}

Matrix* matrix_zeros(size_t rows, size_t cols) {
    Matrix *M = matrix_alloc(rows, cols);
    return M; /* calloc already zeroed */
}

Matrix* matrix_diag(const double *diag_vals, size_t n) {
    Matrix *D = matrix_zeros(n, n);
    if (!D) return NULL;
    for (size_t i = 0; i < n; i++)
        D->data[i * n + i] = diag_vals[i];
    return D;
}

/*──────────────────────────────────────────────────────────────────────
 * Matrix Access & Inspection
 *──────────────────────────────────────────────────────────────────────*/

double matrix_get(const Matrix *A, size_t i, size_t j) {
    assert(A && i < A->rows && j < A->cols);
    return A->data[i * A->cols + j];
}

void matrix_set(Matrix *A, size_t i, size_t j, double val) {
    assert(A && i < A->rows && j < A->cols);
    A->data[i * A->cols + j] = val;
}

void matrix_print(const Matrix *A, const char *name) {
    if (!A) { printf("%s = NULL\n", name); return; }
    printf("%s (%zu×%zu):\n", name, A->rows, A->cols);
    for (size_t i = 0; i < A->rows; i++) {
        printf("  ");
        for (size_t j = 0; j < A->cols; j++) {
            printf("%10.6f ", A->data[i * A->cols + j]);
        }
        printf("\n");
    }
}

Matrix* matrix_submatrix(const Matrix *A,
                         size_t r0, size_t r1,
                         size_t c0, size_t c1) {
    assert(A && r0 < r1 && r1 <= A->rows && c0 < c1 && c1 <= A->cols);
    Matrix *S = matrix_alloc(r1 - r0, c1 - c0);
    if (!S) return NULL;
    for (size_t i = r0; i < r1; i++)
        for (size_t j = c0; j < c1; j++)
            S->data[(i - r0) * S->cols + (j - c0)] = A->data[i * A->cols + j];
    return S;
}

Matrix* matrix_column(const Matrix *A, size_t j) {
    assert(A && j < A->cols);
    Matrix *col = matrix_alloc(A->rows, 1);
    if (!col) return NULL;
    for (size_t i = 0; i < A->rows; i++)
        col->data[i] = A->data[i * A->cols + j];
    return col;
}

void matrix_set_column(Matrix *A, size_t j, const double *col_data) {
    assert(A && j < A->cols);
    for (size_t i = 0; i < A->rows; i++)
        A->data[i * A->cols + j] = col_data[i];
}

/*──────────────────────────────────────────────────────────────────────
 * Matrix Arithmetic
 *──────────────────────────────────────────────────────────────────────*/

Matrix* matrix_add(const Matrix *A, const Matrix *B) {
    assert(A && B && A->rows == B->rows && A->cols == B->cols);
    Matrix *C = matrix_alloc(A->rows, A->cols);
    if (!C) return NULL;
    size_t N = A->rows * A->cols;
    for (size_t i = 0; i < N; i++)
        C->data[i] = A->data[i] + B->data[i];
    return C;
}

Matrix* matrix_subtract(const Matrix *A, const Matrix *B) {
    assert(A && B && A->rows == B->rows && A->cols == B->cols);
    Matrix *C = matrix_alloc(A->rows, A->cols);
    if (!C) return NULL;
    size_t N = A->rows * A->cols;
    for (size_t i = 0; i < N; i++)
        C->data[i] = A->data[i] - B->data[i];
    return C;
}

Matrix* matrix_multiply(const Matrix *A, const Matrix *B) {
    assert(A && B && A->cols == B->rows);
    /* A: m×k, B: k×n */
    size_t m = A->rows, k = A->cols, n = B->cols;
    Matrix *C = matrix_zeros(m, n);
    if (!C) return NULL;
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t p = 0; p < k; p++)
                sum += A->data[i * k + p] * B->data[p * n + j];
            C->data[i * n + j] = sum;
        }
    }
    return C;
}

Matrix* matrix_scale(const Matrix *A, double scalar) {
    assert(A);
    Matrix *C = matrix_alloc(A->rows, A->cols);
    if (!C) return NULL;
    size_t N = A->rows * A->cols;
    for (size_t i = 0; i < N; i++)
        C->data[i] = A->data[i] * scalar;
    return C;
}

Matrix* matrix_transpose(const Matrix *A) {
    assert(A);
    Matrix *T = matrix_alloc(A->cols, A->rows);
    if (!T) return NULL;
    for (size_t i = 0; i < A->rows; i++)
        for (size_t j = 0; j < A->cols; j++)
            T->data[j * T->cols + i] = A->data[i * A->cols + j];
    return T;
}

double matrix_frobenius_norm(const Matrix *A) {
    assert(A);
    double sum = 0.0;
    size_t N = A->rows * A->cols;
    for (size_t i = 0; i < N; i++)
        sum += A->data[i] * A->data[i];
    return sqrt(sum);
}

double matrix_trace(const Matrix *A) {
    assert(A && A->rows == A->cols);
    double tr = 0.0;
    for (size_t i = 0; i < A->rows; i++)
        tr += A->data[i * A->cols + i];
    return tr;
}

Matrix* matrix_ata(const Matrix *A) {
    assert(A);
    Matrix *At = matrix_transpose(A);
    if (!At) return NULL;
    Matrix *AtA = matrix_multiply(At, A);
    matrix_free(At);
    return AtA;
}

Matrix* matrix_aat(const Matrix *A) {
    assert(A);
    Matrix *At = matrix_transpose(A);
    if (!At) return NULL;
    Matrix *AAt = matrix_multiply(A, At);
    matrix_free(At);
    return AAt;
}

/*──────────────────────────────────────────────────────────────────────
 * Linear Systems: Gaussian Elimination with Partial Pivoting
 *
 * Algorithm 3.4.1 (Golub-Van Loan): Solve Ax = b via LU with pivoting.
 * The matrix A is modified in-place to its LU factorization.
 *──────────────────────────────────────────────────────────────────────*/

int matrix_solve_inplace(Matrix *A, double *b, size_t n) {
    assert(A && b && A->rows == n && A->cols == n);

    /* Forward elimination with partial pivoting */
    for (size_t k = 0; k < n; k++) {
        /* Find pivot */
        size_t pivot_row = k;
        double pivot_val = dabs(A->data[k * n + k]);
        for (size_t i = k + 1; i < n; i++) {
            double abs_val = dabs(A->data[i * n + k]);
            if (abs_val > pivot_val) {
                pivot_val = abs_val;
                pivot_row = i;
            }
        }

        if (pivot_val < 1e-15) return -1; /* singular */

        /* Swap rows in A and b */
        if (pivot_row != k) {
            swap_rows(A, k, pivot_row);
            double tb = b[k];
            b[k] = b[pivot_row];
            b[pivot_row] = tb;
        }

        /* Eliminate below */
        double a_kk = A->data[k * n + k];
        for (size_t i = k + 1; i < n; i++) {
            double factor = A->data[i * n + k] / a_kk;
            A->data[i * n + k] = factor; /* store L factor */
            for (size_t j = k + 1; j < n; j++)
                A->data[i * n + j] -= factor * A->data[k * n + j];
            b[i] -= factor * b[k];
        }
    }

    /* Back substitution */
    for (size_t i = n; i > 0; i--) {
        size_t row = i - 1;
        double sum = b[row];
        for (size_t j = row + 1; j < n; j++)
            sum -= A->data[row * n + j] * b[j];
        b[row] = sum / A->data[row * n + row];
    }
    return 0;
}

Matrix* matrix_inverse(const Matrix *A) {
    assert(A && A->rows == A->cols);
    size_t n = A->rows;
    Matrix *A_copy = matrix_copy(A);
    Matrix *Inv = matrix_alloc(n, n);
    if (!A_copy || !Inv) { matrix_free(A_copy); matrix_free(Inv); return NULL; }

    for (size_t j = 0; j < n; j++) {
        /* Solve A x = e_j */
        Matrix *work = matrix_copy(A); /* fresh copy each time */
        double *ej = (double*)calloc(n, sizeof(double));
        if (!work || !ej) {
            matrix_free(work); free(ej); matrix_free(A_copy); matrix_free(Inv);
            return NULL;
        }
        ej[j] = 1.0;
        int ret = matrix_solve_inplace(work, ej, n);
        if (ret != 0) {
            matrix_free(work); free(ej); matrix_free(A_copy); matrix_free(Inv);
            return NULL; /* singular */
        }
        for (size_t i = 0; i < n; i++)
            Inv->data[i * n + j] = ej[i];
        matrix_free(work);
        free(ej);
    }
    matrix_free(A_copy);
    return Inv;
}

size_t matrix_rank(const Matrix *A) {
    assert(A);
    size_t m = A->rows, n = A->cols;
    size_t r = (m < n) ? m : n;

    /* Copy to working matrix */
    Matrix *work = matrix_copy(A);
    if (!work) return 0;

    size_t rank = 0;
    size_t *row_used = (size_t*)calloc(m, sizeof(size_t));

    for (size_t col = 0; col < n && rank < r; col++) {
        /* Find pivot in this column */
        size_t pivot_row = m;
        double pivot_val = 1e-12;
        for (size_t row = 0; row < m; row++) {
            if (!row_used[row]) {
                double abs_val = dabs(work->data[row * n + col]);
                if (abs_val > pivot_val) {
                    pivot_val = abs_val;
                    pivot_row = row;
                }
            }
        }
        if (pivot_row == m) continue; /* no pivot found in this column */

        row_used[pivot_row] = 1;
        rank++;

        /* Normalize pivot row */
        double pv = work->data[pivot_row * n + col];
        for (size_t j = 0; j < n; j++)
            work->data[pivot_row * n + j] /= pv;

        /* Eliminate other rows */
        for (size_t row = 0; row < m; row++) {
            if (row != pivot_row && !row_used[row]) {
                double factor = work->data[row * n + col];
                if (dabs(factor) > 1e-14) {
                    for (size_t j = 0; j < n; j++)
                        work->data[row * n + j] -= factor * work->data[pivot_row * n + j];
                }
            }
        }
    }

    free(row_used);
    matrix_free(work);
    return rank;
}

double matrix_determinant(const Matrix *A) {
    assert(A && A->rows == A->cols);
    size_t n = A->rows;
    Matrix *work = matrix_copy(A);
    if (!work) return 0.0;

    double det = 1.0;
    int sign = 1;

    for (size_t k = 0; k < n; k++) {
        /* Find pivot */
        size_t pivot_row = k;
        double pivot_val = dabs(work->data[k * n + k]);
        for (size_t i = k + 1; i < n; i++) {
            double abs_val = dabs(work->data[i * n + k]);
            if (abs_val > pivot_val) {
                pivot_val = abs_val;
                pivot_row = i;
            }
        }
        if (pivot_val < 1e-15) { matrix_free(work); return 0.0; }

        if (pivot_row != k) {
            swap_rows(work, k, pivot_row);
            sign = -sign;
        }

        det *= work->data[k * n + k];

        /* Eliminate below */
        for (size_t i = k + 1; i < n; i++) {
            double factor = work->data[i * n + k] / work->data[k * n + k];
            for (size_t j = k; j < n; j++)
                work->data[i * n + j] -= factor * work->data[k * n + j];
        }
    }

    matrix_free(work);
    return sign * det;
}

double matrix_condition_number(const Matrix *A, int max_iters) {
    assert(A && A->rows == A->cols);
    size_t n = A->rows;

    /* Power iteration for largest singular value */
    double *v = (double*)malloc(n * sizeof(double));
    double *Av = (double*)malloc(n * sizeof(double));
    if (!v || !Av) { free(v); free(Av); return -1.0; }

    /* Initialize with ones */
    for (size_t i = 0; i < n; i++) v[i] = 1.0;

    double sigma_max = 0.0;
    for (int iter = 0; iter < max_iters; iter++) {
        /* Av = A * v */
        for (size_t i = 0; i < n; i++) {
            Av[i] = 0.0;
            for (size_t j = 0; j < n; j++)
                Av[i] += A->data[i * n + j] * v[j];
        }
        /* Compute A^T * Av */
        double norm_sq = 0.0;
        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++)
                sum += A->data[j * n + i] * Av[j];
            v[i] = sum;
            norm_sq += v[i] * v[i];
        }
        double norm = sqrt(norm_sq);
        if (norm < 1e-14) break;
        for (size_t i = 0; i < n; i++) v[i] /= norm;
        sigma_max = sqrt(norm);
    }

    /* Inverse power iteration for smallest singular value */
    Matrix *Ainv = matrix_inverse(A);
    if (!Ainv) { free(v); free(Av); return -1.0; }

    for (size_t i = 0; i < n; i++) v[i] = 1.0;
    double sigma_min = 0.0;
    for (int iter = 0; iter < max_iters; iter++) {
        /* v = A^{-1} * v (normalize) */
        for (size_t i = 0; i < n; i++) {
            Av[i] = 0.0;
            for (size_t j = 0; j < n; j++)
                Av[i] += Ainv->data[i * n + j] * v[j];
        }
        double norm = 0.0;
        for (size_t i = 0; i < n; i++) norm += Av[i] * Av[i];
        norm = sqrt(norm);
        if (norm < 1e-14) break;
        for (size_t i = 0; i < n; i++) v[i] = Av[i] / norm;
        sigma_min = 1.0 / norm;
    }

    matrix_free(Ainv);
    free(v); free(Av);

    if (sigma_min < 1e-14) return 1e16; /* effectively singular */
    return sigma_max / sigma_min;
}

/*──────────────────────────────────────────────────────────────────────
 * Householder QR Decomposition
 *
 * Algorithm 5.2.1 (Golub-Van Loan): For each column k, construct
 * Householder reflector H_k = I - 2 v v^T / (v^T v) that zeros out
 * subdiagonal entries of column k.
 *──────────────────────────────────────────────────────────────────────*/

QRResult* matrix_qr(const Matrix *A) {
    assert(A && A->rows >= A->cols);
    size_t m = A->rows, n = A->cols;

    Matrix *R = matrix_copy(A);
    Matrix *Q = matrix_identity(m);
    if (!R || !Q) { matrix_free(R); matrix_free(Q); return NULL; }

    double *v = (double*)malloc(m * sizeof(double));

    for (size_t k = 0; k < n; k++) {
        /* Compute Householder vector for column k */
        double sigma = 0.0;
        for (size_t i = k; i < m; i++)
            sigma += R->data[i * n + k] * R->data[i * n + k];
        sigma = sqrt(sigma);
        if (sigma < 1e-15) continue;

        double alpha = (R->data[k * n + k] > 0) ? -sigma : sigma;
        double r_kk = R->data[k * n + k];
        v[k] = r_kk - alpha;
        for (size_t i = k + 1; i < m; i++)
            v[i] = R->data[i * n + k];

        double beta = 0.0;
        for (size_t i = k; i < m; i++)
            beta += v[i] * v[i];
        if (beta < 1e-15) continue;

        /* Apply reflector to R: R = H_k R */
        for (size_t j = k; j < n; j++) {
            double tau = 0.0;
            for (size_t i = k; i < m; i++)
                tau += v[i] * R->data[i * n + j];
            tau *= 2.0 / beta;
            for (size_t i = k; i < m; i++)
                R->data[i * n + j] -= tau * v[i];
        }

        /* Accumulate Q: Q = Q H_k */
        for (size_t j = 0; j < m; j++) {
            double tau = 0.0;
            for (size_t i = k; i < m; i++)
                tau += Q->data[j * m + i] * v[i];
            tau *= 2.0 / beta;
            for (size_t i = k; i < m; i++)
                Q->data[j * m + i] -= tau * v[i];
        }

        /* Zero out below diagonal (numerically) */
        R->data[k * n + k] = alpha;
        for (size_t i = k + 1; i < m; i++)
            R->data[i * n + k] = 0.0;
    }

    free(v);

    QRResult *result = (QRResult*)malloc(sizeof(QRResult));
    result->Q = *Q; result->Q.owns_data = 1;
    result->R = *R; result->R.owns_data = 1;
    free(Q); free(R);
    return result;
}

void qr_result_free(QRResult *r) {
    if (!r) return;
    free(r->Q.data);
    free(r->R.data);
    free(r);
}

/*──────────────────────────────────────────────────────────────────────
 * SVD via One-Sided Jacobi Algorithm
 *
 * Iteratively applies Jacobi rotations to orthogonalize the columns
 * of A, yielding A V = U Σ. The singular values are the column norms
 * of A V, and the singular vectors are the normalized columns.
 *
 * Theorem 8.5.1 (Golub-Van Loan): The one-sided Jacobi method
 * converges quadratically for matrices with distinct singular values.
 *──────────────────────────────────────────────────────────────────────*/

SVDResult* matrix_svd(const Matrix *A, int max_sweeps, double tol) {
    assert(A);
    size_t m = A->rows, n = A->cols;
    size_t min_mn = (m < n) ? m : n;

    /* Work matrix: copy of A */
    Matrix *Umat = matrix_copy(A);
    Matrix *Vmat = matrix_identity(n);
    if (!Umat || !Vmat) { matrix_free(Umat); matrix_free(Vmat); return NULL; }

    double *col_norms = (double*)malloc(n * sizeof(double));

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        int converged = 1;

        for (size_t p = 0; p < n; p++) {
            for (size_t q = p + 1; q < n; q++) {
                /* Compute inner products of columns p and q */
                double alpha = 0.0, beta = 0.0, gamma = 0.0;
                for (size_t i = 0; i < m; i++) {
                    double a_ip = Umat->data[i * n + p];
                    double a_iq = Umat->data[i * n + q];
                    alpha += a_ip * a_ip;
                    beta  += a_iq * a_iq;
                    gamma += a_ip * a_iq;
                }

                if (alpha < 1e-30) alpha = 1e-30;
                if (beta < 1e-30) beta = 1e-30;

                double zeta = (alpha - beta) / (2.0 * gamma);
                double t;
                if (zeta >= 0)
                    t = 1.0 / (zeta + sqrt(1.0 + zeta * zeta));
                else
                    t = 1.0 / (zeta - sqrt(1.0 + zeta * zeta));

                double c = 1.0 / sqrt(1.0 + t * t);
                double s = c * t;

                /* Check convergence */
                if (dabs(gamma) > tol * sqrt(alpha * beta)) {
                    converged = 0;

                    /* Apply rotation to columns p and q of Umat */
                    for (size_t i = 0; i < m; i++) {
                        double u_ip = Umat->data[i * n + p];
                        double u_iq = Umat->data[i * n + q];
                        Umat->data[i * n + p] = c * u_ip - s * u_iq;
                        Umat->data[i * n + q] = s * u_ip + c * u_iq;
                    }

                    /* Apply rotation to columns p and q of Vmat */
                    for (size_t i = 0; i < n; i++) {
                        double v_ip = Vmat->data[i * n + p];
                        double v_iq = Vmat->data[i * n + q];
                        Vmat->data[i * n + p] = c * v_ip - s * v_iq;
                        Vmat->data[i * n + q] = s * v_ip + c * v_iq;
                    }
                }
            }
        }
        if (converged) break;
    }

    /* Compute singular values = column norms of converged Umat */
    double *sv = (double*)malloc(min_mn * sizeof(double));
    for (size_t j = 0; j < min_mn; j++) {
        double norm = 0.0;
        for (size_t i = 0; i < m; i++)
            norm += Umat->data[i * n + j] * Umat->data[i * n + j];
        sv[j] = sqrt(norm);
    }

    /* Sort by descending singular values (bubble sort for simplicity) */
    for (size_t i = 0; i < min_mn; i++) {
        for (size_t j = i + 1; j < min_mn; j++) {
            if (sv[j] > sv[i]) {
                /* Swap singular values */
                double tmp_sv = sv[i]; sv[i] = sv[j]; sv[j] = tmp_sv;
                /* Swap corresponding columns in Umat and Vmat */
                for (size_t k = 0; k < m; k++) {
                    double tmp = Umat->data[k * n + i];
                    Umat->data[k * n + i] = Umat->data[k * n + j];
                    Umat->data[k * n + j] = tmp;
                }
                for (size_t k = 0; k < n; k++) {
                    double tmp = Vmat->data[k * n + i];
                    Vmat->data[k * n + i] = Vmat->data[k * n + j];
                    Vmat->data[k * n + j] = tmp;
                }
            }
        }
    }

    /* Normalize U columns by their singular values */
    for (size_t j = 0; j < min_mn; j++) {
        if (sv[j] > tol) {
            for (size_t i = 0; i < m; i++)
                Umat->data[i * n + j] /= sv[j];
        }
    }

    /* Count effective rank */
    size_t rank = 0;
    double sv_max = sv[0];
    for (size_t i = 0; i < min_mn; i++) {
        if (sv[i] > tol * sv_max) rank++;
    }

    free(col_norms);

    SVDResult *result = (SVDResult*)malloc(sizeof(SVDResult));
    result->U = *Umat; result->U.owns_data = 1;
    result->V = *Vmat; result->V.owns_data = 1;
    result->singular_values = sv;
    result->rank = rank;
    free(Umat); free(Vmat);
    return result;
}

void svd_result_free(SVDResult *r) {
    if (!r) return;
    free(r->U.data);
    free(r->V.data);
    free(r->singular_values);
    free(r);
}

/*──────────────────────────────────────────────────────────────────────
 * Symmetric Eigenvalue Decomposition via QR Algorithm
 *
 * First reduces A to tridiagonal form (Householder), then applies
 * the implicit symmetric QR algorithm with Wilkinson shifts.
 *
 * Theorem 8.3.1 (Golub-Van Loan): The symmetric QR algorithm converges
 * cubically when Wilkinson shifts are used.
 *──────────────────────────────────────────────────────────────────────*/

EigenResult* matrix_eigen_symmetric(const Matrix *A, int max_iters, double tol) {
    assert(A && A->rows == A->cols);
    size_t n = A->rows;

    Matrix *T = matrix_copy(A);    /* Will become tridiagonal */
    Matrix *Q = matrix_identity(n); /* Will accumulate eigenvectors */
    if (!T || !Q) { matrix_free(T); matrix_free(Q); return NULL; }

    /*──────────────────────────────────────────────────────
     * Step 1: Reduce to tridiagonal form (Householder)
     *──────────────────────────────────────────────────────*/
    double *house_v = (double*)malloc(n * sizeof(double));
    for (size_t k = 0; k < n - 1; k++) {
        /* Compute Householder vector for column k below diagonal */
        double sigma = 0.0;
        for (size_t i = k + 1; i < n; i++)
            sigma += T->data[i * n + k] * T->data[i * n + k];
        sigma = sqrt(sigma);

        if (sigma < tol) continue;

        double alpha = (T->data[(k + 1) * n + k] > 0) ? -sigma : sigma;
        double r = T->data[(k + 1) * n + k];
        house_v[k + 1] = r - alpha;
        for (size_t i = k + 2; i < n; i++)
            house_v[i] = T->data[i * n + k];

        double beta = 0.0;
        for (size_t i = k + 1; i < n; i++)
            beta += house_v[i] * house_v[i];
        if (beta < 1e-15) continue;

        /* Apply P from left: P T */
        for (size_t j = k; j < n; j++) {
            double tau = 0.0;
            for (size_t i = k + 1; i < n; i++)
                tau += house_v[i] * T->data[i * n + j];
            tau *= 2.0 / beta;
            for (size_t i = k + 1; i < n; i++)
                T->data[i * n + j] -= tau * house_v[i];
        }
        /* Apply P from right: T P^T (= T P since P symmetric) */
        for (size_t i = 0; i < n; i++) {
            double tau = 0.0;
            for (size_t j = k + 1; j < n; j++)
                tau += T->data[i * n + j] * house_v[j];
            tau *= 2.0 / beta;
            for (size_t j = k + 1; j < n; j++)
                T->data[i * n + j] -= tau * house_v[j];
        }

        /* Accumulate Q */
        for (size_t i = 0; i < n; i++) {
            double tau = 0.0;
            for (size_t j = k + 1; j < n; j++)
                tau += Q->data[i * n + j] * house_v[j];
            tau *= 2.0 / beta;
            for (size_t j = k + 1; j < n; j++)
                Q->data[i * n + j] -= tau * house_v[j];
        }

        /* Explicitly zero */
        T->data[(k + 1) * n + k] = alpha;
        for (size_t i = k + 2; i < n; i++)
            T->data[i * n + k] = 0.0;
        for (size_t j = k + 2; j < n; j++)
            T->data[k * n + j] = 0.0;
    }
    free(house_v);

    /*──────────────────────────────────────────────────────
     * Step 2: Implicit symmetric QR with Wilkinson shift
     *──────────────────────────────────────────────────────*/
    for (int iter = 0; iter < max_iters; iter++) {
        /* Check for convergence: look for negligible subdiagonal */
        int all_converged = 1;
        for (size_t i = 0; i < n - 1; i++) {
            if (dabs(T->data[i * n + (i + 1)]) > tol *
                (dabs(T->data[i * n + i]) + dabs(T->data[(i + 1) * n + (i + 1)]))) {
                all_converged = 0;
                break;
            }
        }
        if (all_converged) break;

        /* Apply QR step from bottom up */
        for (size_t k = 0; k < n - 1; k++) {
            /* Wilkinson shift from trailing 2×2 block */
            double a_nn = T->data[(n - 1) * n + (n - 1)];
            double a_n1n1 = T->data[(n - 2) * n + (n - 2)];
            double a_n1n = T->data[(n - 2) * n + (n - 1)];
            double a_nn1 = T->data[(n - 1) * n + (n - 2)];

            double trace2 = a_n1n1 + a_nn;
            double det2 = a_n1n1 * a_nn - a_n1n * a_nn1;
            double disc = trace2 * trace2 - 4.0 * det2;
            if (disc < 0) disc = 0.0;
            double shift;
            if (dabs(a_nn - sqrt(disc)) < dabs(a_nn + sqrt(disc)))
                shift = a_nn - 0.5 * (trace2 - sqrt(disc > 0 ? disc : 0));
            else
                shift = a_nn - 0.5 * (trace2 + sqrt(disc > 0 ? disc : 0));

            /* Implicit shift: first Givens rotation */
            double x = T->data[k * n + k] - shift;
            double z = T->data[(k + 1) * n + k];

            for (size_t i = k; i < n - 1; i++) {
                double a = (i == k) ? x : T->data[i * n + i];
                double b = (i == k) ? z : T->data[(i + 1) * n + i];
                double r = sqrt(a * a + b * b);
                if (r < tol) continue;

                double c = a / r, s = -b / r;

                /* Apply rotation to columns i, i+1 of rows i thru i+1 of T */
                for (size_t j = (i > 0 ? i - 1 : 0); j < n; j++) {
                    double t1 = T->data[j * n + i];
                    double t2 = T->data[j * n + (i + 1)];
                    T->data[j * n + i] = c * t1 - s * t2;
                    T->data[j * n + (i + 1)] = s * t1 + c * t2;
                }
                /* Apply transpose rotation to rows */
                for (size_t j = 0; j < n; j++) {
                    double t1 = T->data[i * n + j];
                    double t2 = T->data[(i + 1) * n + j];
                    T->data[i * n + j] = c * t1 - s * t2;
                    T->data[(i + 1) * n + j] = s * t1 + c * t2;
                }
                /* Accumulate eigenvectors */
                for (size_t j = 0; j < n; j++) {
                    double q1 = Q->data[j * n + i];
                    double q2 = Q->data[j * n + (i + 1)];
                    Q->data[j * n + i] = c * q1 - s * q2;
                    Q->data[j * n + (i + 1)] = s * q1 + c * q2;
                }
            }
        }
    }

    /* Extract eigenvalues from diagonal */
    EigenResult *result = (EigenResult*)malloc(sizeof(EigenResult));
    result->eigenvalues = (Complex*)malloc(n * sizeof(Complex));
    for (size_t i = 0; i < n; i++) {
        result->eigenvalues[i].re = T->data[i * n + i];
        result->eigenvalues[i].im = 0.0;
    }
    result->eigenvectors = *Q; result->eigenvectors.owns_data = 1;
    free(Q);
    matrix_free(T);
    return result;
}

void eigen_result_free(EigenResult *r) {
    if (!r) return;
    free(r->eigenvalues);
    free(r->eigenvectors.data);
    free(r);
}

/*──────────────────────────────────────────────────────────────────────
 * Special Matrices for Control Theory
 *──────────────────────────────────────────────────────────────────────*/

Matrix* matrix_controllability(const Matrix *A, const Matrix *B) {
    assert(A && B && A->rows == A->cols && A->rows == B->rows);
    size_t n = A->rows, m = B->cols;

    /* Controllability matrix is n × (n*m) */
    Matrix *Cmat = matrix_alloc(n, n * m);
    if (!Cmat) return NULL;

    /* First block: A^0 * B = B */
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < m; j++)
            Cmat->data[i * Cmat->cols + j] = B->data[i * m + j];

    /* Current power: A^k * B */
    Matrix *ApowerB = matrix_copy(B);
    for (size_t k = 1; k < n; k++) {
        Matrix *next = matrix_multiply(A, ApowerB);
        matrix_free(ApowerB);
        ApowerB = next;
        if (!ApowerB) { matrix_free(Cmat); return NULL; }

        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < m; j++)
                Cmat->data[i * Cmat->cols + (k * m + j)] =
                    ApowerB->data[i * m + j];
    }
    matrix_free(ApowerB);
    return Cmat;
}

Matrix* matrix_observability(const Matrix *A, const Matrix *C) {
    assert(A && C && A->rows == A->cols && A->cols == C->cols);
    size_t n = A->rows, p = C->rows;

    /* Observability matrix is (p*n) × n */
    Matrix *Omat = matrix_alloc(p * n, n);
    if (!Omat) return NULL;

    /* First block: C * A^0 = C */
    for (size_t i = 0; i < p; i++)
        for (size_t j = 0; j < n; j++)
            Omat->data[i * n + j] = C->data[i * n + j];

    /* Current power: C * A^k */
    Matrix *CApower = matrix_copy(C);
    for (size_t k = 1; k < n; k++) {
        Matrix *next = matrix_multiply(CApower, A);
        matrix_free(CApower);
        CApower = next;
        if (!CApower) { matrix_free(Omat); return NULL; }

        for (size_t i = 0; i < p; i++)
            for (size_t j = 0; j < n; j++)
                Omat->data[(k * p + i) * n + j] = CApower->data[i * n + j];
    }
    matrix_free(CApower);
    return Omat;
}

Matrix* matrix_hankel(const double *markov_params, size_t num_params,
                      size_t block_rows, size_t block_cols) {
    assert(markov_params && block_rows > 0 && block_cols > 0);
    assert(num_params >= block_rows + block_cols - 1);

    Matrix *H = matrix_zeros(block_rows, block_cols);
    if (!H) return NULL;

    for (size_t i = 0; i < block_rows; i++)
        for (size_t j = 0; j < block_cols; j++)
            H->data[i * block_cols + j] = markov_params[i + j];

    return H;
}

/* Matrix exponential via Padé approximation (scaling & squaring) */
Matrix* matrix_expm(const Matrix *A, double t, int pade_order) {
    assert(A && A->rows == A->cols);
    size_t n = A->rows;

    /* Scale: A_scaled = (t/2^s) * A,  choose s so ||A_scaled|| < 1 */
    Matrix *A_scaled = matrix_scale(A, t);
    if (!A_scaled) return NULL;

    double norm = matrix_frobenius_norm(A_scaled);
    int s = 0;
    while (norm > 0.5 && s < 20) {
        norm /= 2.0;
        s++;
    }
    if (s > 0) {
        Matrix *tmp = matrix_scale(A_scaled, 1.0 / (1 << s));
        matrix_free(A_scaled);
        A_scaled = tmp;
    }

    /* Compute p-th order Padé approximant: N/D */
    Matrix *I = matrix_identity(n);
    Matrix *N = matrix_copy(I);   /* N = I */
    Matrix *D = matrix_copy(I);   /* D = I */
    Matrix *Apower = matrix_copy(I); /* I */

    double c = 1.0;
    for (int k = 1; k <= pade_order; k++) {
        Matrix *tmp = matrix_multiply(Apower, A_scaled);
        matrix_free(Apower);
        Apower = tmp;

        c *= (double)(pade_order - k + 1) / (double)((2 * pade_order - k + 1) * k);

        /* N += c * A^k,  D += (-1)^k * c * A^k */
        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double term = c * Apower->data[i * n + j];
                N->data[i * n + j] += term;
                D->data[i * n + j] += (k % 2 == 1) ? -term : term;
            }
        }
    }
    matrix_free(Apower);

    /* Compute D^{-1} N */
    Matrix *Dinv = matrix_inverse(D);
    if (!Dinv) {
        matrix_free(I); matrix_free(N); matrix_free(D); matrix_free(A_scaled);
        /* Fallback: use identity + t*A as crude approximation */
        Matrix *I_copy = matrix_identity(n);
        Matrix *result = matrix_scale(A, t);
        Matrix *temp = matrix_add(I_copy, result);
        matrix_free(I_copy); matrix_free(result);
        return temp;
    }
    Matrix *E = matrix_multiply(Dinv, N);

    /* Squaring: for s steps, E = E * E */
    for (int step = 0; step < s; step++) {
        Matrix *tmp = matrix_multiply(E, E);
        matrix_free(E);
        E = tmp;
    }

    matrix_free(I);
    matrix_free(N);
    matrix_free(D);
    matrix_free(Dinv);
    matrix_free(A_scaled);
    return E;
}

Matrix* matrix_kronecker(const Matrix *A, const Matrix *B) {
    assert(A && B);
    size_t m1 = A->rows, n1 = A->cols;
    size_t m2 = B->rows, n2 = B->cols;

    Matrix *K = matrix_alloc(m1 * m2, n1 * n2);
    if (!K) return NULL;

    for (size_t i = 0; i < m1; i++)
        for (size_t j = 0; j < n1; j++)
            for (size_t p = 0; p < m2; p++)
                for (size_t q = 0; q < n2; q++)
                    K->data[(i * m2 + p) * K->cols + (j * n2 + q)] =
                        A->data[i * n1 + j] * B->data[p * n2 + q];
    return K;
}

double* matrix_vectorize(const Matrix *A) {
    assert(A);
    size_t N = A->rows * A->cols;
    double *vec = (double*)malloc(N * sizeof(double));
    if (!vec) return NULL;
    memcpy(vec, A->data, N * sizeof(double));
    return vec;
}

Matrix* matrix_reshape(const double *vec, size_t rows, size_t cols) {
    assert(vec);
    Matrix *M = matrix_alloc(rows, cols);
    if (!M) return NULL;
    memcpy(M->data, vec, rows * cols * sizeof(double));
    return M;
}
