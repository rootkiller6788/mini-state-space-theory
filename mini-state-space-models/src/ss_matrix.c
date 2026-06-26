/**
 * @file ss_matrix.c
 * @brief Complete matrix operations for state-space control theory (L1-L5)
 *
 * Implements: memory management, arithmetic, norms, determinants,
 * LU/QR/Cholesky decompositions, eigenvalues via QR algorithm,
 * matrix exponential (scaling-and-squaring Pade), Kronecker products,
 * Lyapunov equation solvers, Gramians.
 *
 * References: Golub & Van Loan (2013), Higham (2005, 2009), Chen (1999)
 */

#include "ss_model.h"
#include "ss_matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==========================================================================
 * Memory Management (L1)
 * ========================================================================== */

Matrix matrix_alloc(int rows, int cols) {
    Matrix mat;
    mat.rows = rows;
    mat.cols = cols;
    mat.owner = 1;
    if (rows > 0 && cols > 0) {
        mat.data = (double*)calloc((size_t)rows * cols, sizeof(double));
        if (!mat.data) { mat.rows = 0; mat.cols = 0; mat.owner = 0; }
    } else {
        mat.data = NULL;
        mat.owner = 0;
    }
    return mat;
}

Matrix matrix_view(double *data, int rows, int cols) {
    Matrix mat;
    mat.data = data;
    mat.rows = rows;
    mat.cols = cols;
    mat.owner = 0;
    return mat;
}

void matrix_free(Matrix *mat) {
    if (mat && mat->owner && mat->data) {
        free(mat->data);
        mat->data = NULL;
        mat->rows = 0;
        mat->cols = 0;
        mat->owner = 0;
    }
}

Matrix matrix_copy(const Matrix *mat) {
    Matrix c = matrix_alloc(mat->rows, mat->cols);
    if (c.data && mat->data) {
        memcpy(c.data, mat->data, (size_t)mat->rows * mat->cols * sizeof(double));
    }
    return c;
}

void matrix_zero(Matrix *mat) {
    if (mat && mat->data) {
        memset(mat->data, 0, (size_t)mat->rows * mat->cols * sizeof(double));
    }
}

void matrix_eye(Matrix *mat) {
    if (!mat || !mat->data || mat->rows != mat->cols) return;
    matrix_zero(mat);
    for (int i = 0; i < mat->rows; i++) {
        mat->data[i * mat->cols + i] = 1.0;
    }
}

void matrix_fill(Matrix *mat, double val) {
    if (!mat || !mat->data) return;
    int n = mat->rows * mat->cols;
    for (int i = 0; i < n; i++) mat->data[i] = val;
}

/* ==========================================================================
 * Matrix Arithmetic (L2)
 * ========================================================================== */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C || !A->data || !B->data || !C->data) return -1;
    if (A->rows != B->rows || A->cols != B->cols ||
        A->rows != C->rows || A->cols != C->cols) return -1;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) C->data[i] = A->data[i] + B->data[i];
    return 0;
}

int matrix_sub(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C || !A->data || !B->data || !C->data) return -1;
    if (A->rows != B->rows || A->cols != B->cols ||
        A->rows != C->rows || A->cols != C->cols) return -1;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) C->data[i] = A->data[i] - B->data[i];
    return 0;
}

int matrix_mul(const Matrix *A, const Matrix *B, Matrix *C) {
    if (!A || !B || !C || !A->data || !B->data || !C->data) return -1;
    if (A->cols != B->rows) return -1;
    if (C->rows != A->rows || C->cols != B->cols) return -1;
    int m = A->rows, k = A->cols, n = B->cols;
    matrix_zero(C);
    for (int i = 0; i < m; i++) {
        for (int p = 0; p < k; p++) {
            double a_ip = A->data[i * k + p];
            if (fabs(a_ip) < 1e-30) continue;
            for (int j = 0; j < n; j++) {
                C->data[i * n + j] += a_ip * B->data[p * n + j];
            }
        }
    }
    return 0;
}

void matrix_scale(const Matrix *A, double alpha, Matrix *B) {
    if (!A || !B || !A->data || !B->data) return;
    if (A->rows != B->rows || A->cols != B->cols) return;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) B->data[i] = alpha * A->data[i];
}

int matrix_mul_add(const Matrix *A, const Matrix *B, double beta, Matrix *C) {
    if (!A || !B || !C || !A->data || !B->data || !C->data) return -1;
    if (A->cols != B->rows) return -1;
    int m = A->rows, k = A->cols, n = B->cols;
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                sum += A->data[i * k + p] * B->data[p * n + j];
            }
            C->data[i * n + j] = sum + beta * C->data[i * n + j];
        }
    }
    return 0;
}

void matrix_transpose(const Matrix *A, Matrix *B) {
    if (!A || !B || !A->data || !B->data) return;
    if (B->rows != A->cols || B->cols != A->rows) return;
    for (int i = 0; i < A->rows; i++) {
        for (int j = 0; j < A->cols; j++) {
            B->data[j * A->rows + i] = A->data[i * A->cols + j];
        }
    }
}

/* ==========================================================================
 * Matrix Norms (L3)
 * ========================================================================== */

double matrix_norm_fro(const Matrix *A) {
    if (!A || !A->data) return 0.0;
    double sum = 0.0;
    int n = A->rows * A->cols;
    for (int i = 0; i < n; i++) sum += A->data[i] * A->data[i];
    return sqrt(sum);
}

double matrix_norm_inf(const Matrix *A) {
    if (!A || !A->data) return 0.0;
    double max_sum = 0.0;
    for (int i = 0; i < A->rows; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < A->cols; j++)
            row_sum += fabs(A->data[i * A->cols + j]);
        if (row_sum > max_sum) max_sum = row_sum;
    }
    return max_sum;
}

double matrix_norm_1(const Matrix *A) {
    if (!A || !A->data) return 0.0;
    double max_sum = 0.0;
    for (int j = 0; j < A->cols; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < A->rows; i++)
            col_sum += fabs(A->data[i * A->cols + j]);
        if (col_sum > max_sum) max_sum = col_sum;
    }
    return max_sum;
}

double matrix_trace(const Matrix *A) {
    if (!A || !A->data || A->rows != A->cols) return 0.0;
    double tr = 0.0;
    for (int i = 0; i < A->rows; i++) tr += A->data[i * A->cols + i];
    return tr;
}

/* ==========================================================================
 * Determinant (L4)
 * ========================================================================== */

double matrix_det(const Matrix *A) {
    if (!A || !A->data || A->rows != A->cols) return 0.0;
    int n = A->rows;
    if (n == 0) return 1.0;
    if (n == 1) return A->data[0];
    if (n == 2) return A->data[0]*A->data[3] - A->data[1]*A->data[2];
    if (n == 3) {
        double *a = A->data;
        return a[0]*(a[4]*a[8]-a[5]*a[7]) - a[1]*(a[3]*a[8]-a[5]*a[6])
             + a[2]*(a[3]*a[7]-a[4]*a[6]);
    }
    if (n == 4) {
        double *a = A->data;
        return a[0]*a[5]*a[10]*a[15] - a[0]*a[5]*a[11]*a[14]
             + a[0]*a[6]*a[11]*a[13] - a[0]*a[6]*a[9]*a[15]
             + a[0]*a[7]*a[9]*a[14] - a[0]*a[7]*a[10]*a[13]
             - a[1]*a[4]*a[10]*a[15] + a[1]*a[4]*a[11]*a[14]
             - a[1]*a[6]*a[11]*a[12] + a[1]*a[6]*a[8]*a[15]
             - a[1]*a[7]*a[8]*a[14] + a[1]*a[7]*a[10]*a[12]
             + a[2]*a[4]*a[9]*a[15] - a[2]*a[4]*a[11]*a[13]
             + a[2]*a[5]*a[11]*a[12] - a[2]*a[5]*a[8]*a[15]
             + a[2]*a[7]*a[8]*a[13] - a[2]*a[7]*a[9]*a[12]
             - a[3]*a[4]*a[9]*a[14] + a[3]*a[4]*a[10]*a[13]
             - a[3]*a[5]*a[10]*a[12] + a[3]*a[5]*a[8]*a[14]
             - a[3]*a[6]*a[8]*a[13] + a[3]*a[6]*a[9]*a[12];
    }
    Matrix LU = matrix_copy(A);
    int *piv = (int*)malloc((size_t)n * sizeof(int));
    if (!piv) { matrix_free(&LU); return 0.0; }
    if (matrix_lu(&LU, piv) != 0) { free(piv); matrix_free(&LU); return 0.0; }
    double det = 1.0; int sign = 1;
    for (int i = 0; i < n; i++) {
        det *= LU.data[i*n+i];
        if (piv[i] != i) sign = -sign;
    }
    free(piv); matrix_free(&LU);
    return sign * det;
}

int matrix_rank(const Matrix *A, double tol) {
    if (!A || !A->data) return 0;
    if (tol <= 0.0) tol = 1e-10;
    Matrix U = matrix_copy(A);
    int m = U.rows, n = U.cols, rank = 0;
    for (int col = 0; col < n && rank < m; col++) {
        int prow = -1; double mv = tol;
        for (int row = rank; row < m; row++) {
            double v = fabs(U.data[row*n+col]);
            if (v > mv) { mv = v; prow = row; }
        }
        if (prow < 0) continue;
        if (prow != rank) {
            for (int j = 0; j < n; j++) {
                double t = U.data[rank*n+j];
                U.data[rank*n+j] = U.data[prow*n+j];
                U.data[prow*n+j] = t;
            }
        }
        double pv = U.data[rank*n+col];
        for (int row = rank+1; row < m; row++) {
            double f = U.data[row*n+col]/pv;
            if (fabs(f) < 1e-15) continue;
            U.data[row*n+col] = 0.0;
            for (int j = col+1; j < n; j++)
                U.data[row*n+j] -= f * U.data[rank*n+j];
        }
        rank++;
    }
    matrix_free(&U);
    return rank;
}

/* ==========================================================================
 * LU Decomposition with Partial Pivoting (L3)
 *   Golub & Van Loan, "Matrix Computations", Algorithm 3.4.1
 * ========================================================================== */

int matrix_lu(Matrix *A, int *pivot) {
    if (!A || !A->data || A->rows != A->cols) return -1;
    int n = A->rows;
    if (n == 0) return -1;
    for (int i = 0; i < n; i++) pivot[i] = i;
    for (int k = 0; k < n; k++) {
        double max_val = 0.0;
        int max_row = k;
        for (int i = k; i < n; i++) {
            double val = fabs(A->data[i * n + k]);
            if (val > max_val) { max_val = val; max_row = i; }
        }
        if (max_val < 1e-15) return -1;
        if (max_row != k) {
            int tmp_p = pivot[k];
            pivot[k] = pivot[max_row];
            pivot[max_row] = tmp_p;
            for (int j = 0; j < n; j++) {
                double tmp = A->data[k * n + j];
                A->data[k * n + j] = A->data[max_row * n + j];
                A->data[max_row * n + j] = tmp;
            }
        }
        double piv = A->data[k * n + k];
        for (int i = k + 1; i < n; i++) {
            A->data[i * n + k] /= piv;
            double lik = A->data[i * n + k];
            for (int j = k + 1; j < n; j++)
                A->data[i * n + j] -= lik * A->data[k * n + j];
        }
    }
    return 0;
}

void matrix_lu_solve(const Matrix *LU, const int *pivot, double *b, int n) {
    for (int i = 0; i < n; i++) {
        int pi = pivot[i];
        double tmp = b[pi];
        b[pi] = b[i];
        for (int j = 0; j < i; j++)
            tmp -= LU->data[i * n + j] * b[j];
        b[i] = tmp;
    }
    for (int i = n - 1; i >= 0; i--) {
        double sum = b[i];
        for (int j = i + 1; j < n; j++)
            sum -= LU->data[i * n + j] * b[j];
        b[i] = sum / LU->data[i * n + i];
    }
}

int matrix_solve(const Matrix *A, const double *b, double *x) {
    if (!A || !A->data || !b || !x || A->rows != A->cols) return -1;
    int n = A->rows;
    Matrix LU = matrix_copy(A);
    int *piv = (int*)malloc((size_t)n * sizeof(int));
    if (!piv) { matrix_free(&LU); return -1; }
    if (matrix_lu(&LU, piv) != 0) { free(piv); matrix_free(&LU); return -1; }
    for (int i = 0; i < n; i++) x[i] = b[i];
    matrix_lu_solve(&LU, piv, x, n);
    free(piv); matrix_free(&LU);
    return 0;
}

int matrix_inv(const Matrix *A, Matrix *A_inv) {
    if (!A || !A_inv || A->rows != A->cols) return -1;
    int n = A->rows;
    Matrix LU = matrix_copy(A);
    int *piv = (int*)malloc((size_t)n * sizeof(int));
    if (!piv) { matrix_free(&LU); return -1; }
    if (matrix_lu(&LU, piv) != 0) { free(piv); matrix_free(&LU); return -1; }
    double *b = (double*)calloc((size_t)n, sizeof(double));
    if (!b) { free(piv); matrix_free(&LU); return -1; }
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) b[i] = 0.0;
        b[j] = 1.0;
        matrix_lu_solve(&LU, piv, b, n);
        for (int i = 0; i < n; i++)
            A_inv->data[i * n + j] = b[i];
    }
    free(b); free(piv); matrix_free(&LU);
    return 0;
}

/* ==========================================================================
 * Matrix Polynomial (L5)
 *   P(A) = c0*I + c1*A + c2*A^2 + ... + ck*A^k
 * ========================================================================== */

void matrix_poly(const Matrix *A, const double *coeffs, int k, Matrix *result) {
    if (!A || !coeffs || !result || A->rows != A->cols) return;
    int n = A->rows;
    matrix_zero(result);
    for (int i = 0; i < n; i++) result->data[i*n+i] = coeffs[0];
    if (k == 0) return;
    Matrix Ap = matrix_alloc(n, n), At = matrix_alloc(n, n);
    matrix_eye(&Ap);
    for (int p = 1; p <= k; p++) {
        matrix_mul(&Ap, A, &At);
        { Matrix tmp = Ap; Ap = At; At = tmp; }
        double cp = coeffs[p];
        if (fabs(cp) > 1e-30)
            for (int i = 0; i < n*n; i++) result->data[i] += cp * Ap.data[i];
    }
    matrix_free(&Ap); matrix_free(&At);
}

/* ==========================================================================
 * Matrix Exponential: Scaling & Squaring with Pade (6,6) (L5)
 *
 * Computes exp(A) via:
 *   1. Scale: B = A / 2^s  so ||B|| < 0.5
 *   2. Pade approximant: exp(B) approx N(B)/D(B)  (degree 6)
 *   3. Square: exp(A) = (exp(B))^{2^s}
 *
 * Pade coefficients for (6,6):
 *   c_j = (12-j)! * 6! / (12! * j! * (6-j)!)
 *
 * Reference: Higham (2005) "The Scaling and Squaring Method for the
 *   Matrix Exponential Revisited." SIAM J. Matrix Anal. Appl. 26(4):1179-1193.
 *   Higham (2009) SIAM Review 51(4):747-764.
 * ========================================================================== */

/* Forward declaration */
static void expm_taylor_forward(const Matrix *A, Matrix *expA, int terms);

/* Forward declaration */
void expm_taylor(const Matrix *A, Matrix *expA, int terms);

static const double pade6_c[7] = {
    1.0, 0.5,
    5.0 / 44.0,        /* c2 = 0.113636... */
    1.0 / 66.0,        /* c3 = 0.0151515... */
    1.0 / 792.0,       /* c4 = 0.0012626... */
    1.0 / 15840.0,     /* c5 = 6.313e-5 */
    1.0 / 665280.0     /* c6 = 1.503e-6 */
};

void matrix_exp(const Matrix *A, Matrix *expA) {
    if (!A || !expA || A->rows != A->cols) return;
    int n = A->rows;
    if (n == 0) return;

    /* Step 1: Scaling */
    double normA = matrix_norm_inf(A);
    int s = 0;
    if (normA > 0.5) {
        s = (int)ceil(log2(normA / 0.5));
        if (s < 0) s = 0;
        if (s > 60) s = 60;
    }
    double scale_factor = 1.0 / (double)(1ULL << s);

    Matrix As = matrix_alloc(n, n);
    matrix_scale(A, scale_factor, &As);

    /* Step 2: Build powers As^i for i=1..6 */
    Matrix As2 = matrix_alloc(n, n); matrix_mul(&As, &As, &As2);
    Matrix As3 = matrix_alloc(n, n); matrix_mul(&As2, &As, &As3);
    Matrix As4 = matrix_alloc(n, n); matrix_mul(&As2, &As2, &As4);
    Matrix As5 = matrix_alloc(n, n); matrix_mul(&As4, &As, &As5);
    Matrix As6 = matrix_alloc(n, n); matrix_mul(&As3, &As3, &As6);

    /* Step 3: Form N(As) and D(As) */
    Matrix I = matrix_alloc(n, n); matrix_eye(&I);
    Matrix Nmat = matrix_alloc(n, n); matrix_zero(&Nmat);
    Matrix Dmat = matrix_alloc(n, n); matrix_zero(&Dmat);
    Matrix *powers[7] = {&I, &As, &As2, &As3, &As4, &As5, &As6};

    int sign = 1;
    for (int j = 0; j <= 6; j++) {
        double c = pade6_c[j];
        for (int i = 0; i < n * n; i++) {
            Nmat.data[i] += c * powers[j]->data[i];
            Dmat.data[i] += sign * c * powers[j]->data[i];
        }
        sign = -sign;
    }

    /* Step 4: Solve D(As) * exp(As) = N(As) */
    Matrix Dinv = matrix_alloc(n, n);
    if (matrix_inv(&Dmat, &Dinv) != 0) {
        /* Fallback to Taylor series for ill-conditioned D */
        expm_taylor_forward(A, expA, 20);
        goto mat_exp_cleanup;
    }
    matrix_mul(&Dinv, &Nmat, expA);

    /* Step 5: Squaring phase */
    Matrix Tmp = matrix_alloc(n, n);
    for (int si = 0; si < s; si++) {
        matrix_mul(expA, expA, &Tmp);
        memcpy(expA->data, Tmp.data, (size_t)n * n * sizeof(double));
    }
    matrix_free(&Tmp);

mat_exp_cleanup:
    matrix_free(&As);  matrix_free(&As2); matrix_free(&As3);
    matrix_free(&As4); matrix_free(&As5); matrix_free(&As6);
    matrix_free(&I);   matrix_free(&Nmat);
    matrix_free(&Dmat); matrix_free(&Dinv);
}

/* Taylor series fallback for matrix exponential:
 *   exp(A) = sum_{k=0}^{terms} A^k / k! */
void expm_taylor_forward(const Matrix *A, Matrix *expA, int terms) {
    if (terms <= 0) terms = 20;
    int n = A->rows;
    matrix_eye(expA);

    Matrix Ak = matrix_alloc(n, n);
    Matrix Akn = matrix_alloc(n, n);
    matrix_eye(&Ak);

    double factorial = 1.0;
    for (int k = 1; k <= terms; k++) {
        factorial *= (double)k;
        matrix_mul(&Ak, A, &Akn);
        { Matrix t = Ak; Ak = Akn; Akn = t; }
        for (int i = 0; i < n * n; i++)
            expA->data[i] += Ak.data[i] / factorial;
    }
    matrix_free(&Ak); matrix_free(&Akn);
}

/* exp(A*t) * v via Krylov subspace (Arnoldi) approximation.
 *   Builds orthonormal basis V (n x m) and Hessenberg H (m x m),
 *   then approximates exp(A*t)*v approx V * exp(t*H) * e1 * ||v||.
 *   Efficient when only the action of the matrix exponential on a
 *   single vector is needed. */
void matrix_exp_mul_vec(const Matrix *A, double t, const double *v,
                        double *w, int n) {
    int m = 10;
    if (m > n) m = n;

    double *V = (double*)calloc((size_t)n * m, sizeof(double));
    double *H = (double*)calloc((size_t)m * m, sizeof(double));
    double *ws = (double*)calloc((size_t)n, sizeof(double));
    if (!V || !H || !ws) { free(V); free(H); free(ws); return; }

    /* Normalize v */
    double beta = 0.0;
    for (int i = 0; i < n; i++) beta += v[i] * v[i];
    beta = sqrt(beta);
    if (beta < 1e-15) {
        for (int i = 0; i < n; i++) w[i] = 0.0;
        free(V); free(H); free(ws); return;
    }
    for (int i = 0; i < n; i++) V[i] = v[i] / beta;

    /* Arnoldi iteration: Modified Gram-Schmidt */
    for (int j = 0; j < m - 1; j++) {
        double *vj = &V[j * n];

        /* w = A * v_j */
        for (int i = 0; i < n; i++) ws[i] = 0.0;
        for (int row = 0; row < n; row++)
            for (int col = 0; col < n; col++)
                ws[row] += A->data[row * n + col] * vj[col];

        for (int i = 0; i <= j; i++) {
            double *vi = &V[i * n];
            double dot = 0.0;
            for (int k = 0; k < n; k++) dot += ws[k] * vi[k];
            H[i * m + j] = dot;
            for (int k = 0; k < n; k++) ws[k] -= dot * vi[k];
        }

        double nw = 0.0;
        for (int k = 0; k < n; k++) nw += ws[k] * ws[k];
        nw = sqrt(nw);
        H[(j + 1) * m + j] = nw;

        if (nw > 1e-15)
            for (int k = 0; k < n; k++)
                V[(j + 1) * n + k] = ws[k] / nw;
    }

    /* Compute exp(t*H) * e1 * beta */
    Matrix Hmat = matrix_alloc(m, m);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            Hmat.data[i * m + j] = t * H[i * m + j];

    Matrix expH = matrix_alloc(m, m);
    matrix_exp(&Hmat, &expH);

    double *e1 = (double*)calloc((size_t)m, sizeof(double));
    for (int i = 0; i < m; i++)
        e1[i] = expH.data[i * m + 0] * beta;

    /* w = V * expH_e1 */
    for (int i = 0; i < n; i++) {
        w[i] = 0.0;
        for (int j = 0; j < m; j++)
            w[i] += V[j * n + i] * e1[j];
    }

    free(V); free(H); free(ws); free(e1);
    matrix_free(&Hmat); matrix_free(&expH);
}

/* ==========================================================================
 * QR Decomposition via Householder Reflections (L3)
 *
 * Decomposes A = Q * R where Q (m x m) is orthogonal and
 * R (m x n) is upper triangular.
 * Householder vector v = x - ||x|| * e1, then
 * H = I - 2*v*v^T / (v^T*v).
 *
 * Reference: Golub & Van Loan, Algorithm 5.2.1
 * ========================================================================== */

int matrix_qr(const Matrix *A, Matrix *Q, Matrix *R) {
    if (!A || !Q || !R) return -1;
    int m = A->rows, n = A->cols;

    /* Copy A into R */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            R->data[i * n + j] = A->data[i * n + j];

    /* Initialize Q = I_m */
    matrix_eye(Q);

    double *v = (double*)malloc((size_t)m * sizeof(double));
    if (!v) return -1;

    for (int k = 0; k < n && k < m; k++) {
        /* Compute norm of column k below diagonal */
        double xn = 0.0;
        for (int i = k; i < m; i++)
            xn += R->data[i * n + k] * R->data[i * n + k];
        xn = sqrt(xn);
        if (xn < 1e-15) continue;

        /* Choose sign for numerical stability */
        double alpha = (R->data[k * n + k] > 0) ? -xn : xn;

        /* Form Householder vector v */
        for (int i = 0; i < k; i++) v[i] = 0.0;
        v[k] = R->data[k * n + k] - alpha;
        for (int i = k + 1; i < m; i++)
            v[i] = R->data[i * n + k];
        R->data[k * n + k] = alpha;

        double vn2 = 0.0;
        for (int i = k; i < m; i++) vn2 += v[i] * v[i];
        if (vn2 < 1e-15) continue;

        /* Apply Householder to remaining columns of R */
        for (int j = k + 1; j < n; j++) {
            double dot = 0.0;
            for (int i = k; i < m; i++)
                dot += v[i] * R->data[i * n + j];
            double tau = dot / vn2;
            for (int i = k; i < m; i++)
                R->data[i * n + j] -= 2.0 * tau * v[i];
        }

        /* Apply Householder to Q (from left, transpose) */
        for (int j = 0; j < m; j++) {
            double dot = 0.0;
            for (int i = k; i < m; i++)
                dot += v[i] * Q->data[i * m + j];
            double tau = dot / vn2;
            for (int i = k; i < m; i++)
                Q->data[i * m + j] -= 2.0 * tau * v[i];
        }
    }

    free(v);
    return 0;
}

/* Solve least squares min||A*x - b||_2 via QR.
 *   A is m x n (m >= n), b is m-vector, x is n-vector.
 *   Compute QR, then solve R(1:n,1:n) * x = (Q^T * b)(1:n) by
 *   back substitution. */
int matrix_qr_ls(const Matrix *A, const double *b, double *x) {
    if (!A || !b || !x) return -1;
    int m = A->rows, n = A->cols;

    Matrix Q = matrix_alloc(m, m);
    Matrix R = matrix_alloc(m, n);
    if (matrix_qr(A, &Q, &R) != 0) {
        matrix_free(&Q); matrix_free(&R);
        return -1;
    }

    /* y = Q^T * b */
    double *y = (double*)calloc((size_t)m, sizeof(double));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            y[i] += Q.data[j * m + i] * b[j];

    /* Back substitution on R(1:n, 1:n) */
    for (int i = n - 1; i >= 0; i--) {
        double sum = y[i];
        for (int j = i + 1; j < n; j++)
            sum -= R.data[i * n + j] * x[j];
        x[i] = (fabs(R.data[i * n + i]) < 1e-15)
               ? 0.0 : sum / R.data[i * n + i];
    }

    free(y);
    matrix_free(&Q); matrix_free(&R);
    return 0;
}

/* ==========================================================================
 * Cholesky Decomposition (L3)
 *
 * For symmetric positive definite A: A = L * L^T
 * where L is lower triangular with positive diagonal.
 * Reference: Golub & Van Loan, Algorithm 4.2.1
 * ========================================================================== */

int matrix_cholesky(const Matrix *A, Matrix *L) {
    if (!A || !L || A->rows != A->cols) return -1;
    int n = A->rows;
    matrix_zero(L);

    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++)
            sum += L->data[j * n + k] * L->data[j * n + k];
        double diag = A->data[j * n + j] - sum;
        if (diag <= 1e-15) return -1;  /* not positive definite */
        L->data[j * n + j] = sqrt(diag);

        for (int i = j + 1; i < n; i++) {
            sum = 0.0;
            for (int k = 0; k < j; k++)
                sum += L->data[i * n + k] * L->data[j * n + k];
            L->data[i * n + j] =
                (A->data[i * n + j] - sum) / L->data[j * n + j];
        }
    }
    return 0;
}

void matrix_cholesky_solve(const Matrix *L, const double *b, double *x) {
    int n = L->rows;

    /* Forward substitution: L * y = b */
    for (int i = 0; i < n; i++) {
        double sum = b[i];
        for (int j = 0; j < i; j++)
            sum -= L->data[i * n + j] * x[j];
        x[i] = sum / L->data[i * n + i];
    }

    /* Back substitution: L^T * x = y */
    for (int i = n - 1; i >= 0; i--) {
        double sum = x[i];
        for (int j = i + 1; j < n; j++)
            sum -= L->data[j * n + i] * x[j];
        x[i] = sum / L->data[i * n + i];
    }
}

/* ==========================================================================
 * Singular Values (L3)
 *
 * Computes singular values via eigenvalues of the augmented matrix:
 *   M = [0, A; A^T, 0]
 * The eigenvalues of M are +/- sigma_i, where sigma_i are
 * the singular values of A.
 * ========================================================================== */

int matrix_singular_values(const Matrix *A, double *sv, double tol) {
    if (!A || !sv) return -1;
    if (tol <= 0.0) tol = 1e-10;

    int m = A->rows, n = A->cols;
    int min_mn = (m < n) ? m : n;
    int N = m + n;

    Matrix M = matrix_alloc(N, N);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            M.data[i * N + (m + j)] = A->data[i * n + j];
            M.data[(m + j) * N + i] = A->data[i * n + j];
        }

    EigenDecomp ed = eigen_decomp(&M);
    int count = 0;
    for (int i = 0; i < N && count < min_mn; i++)
        if (ed.values[i].re > tol)
            sv[count++] = ed.values[i].re;

    eigen_free(&ed);
    matrix_free(&M);
    return count;
}

double matrix_cond(const Matrix *A) {
    int min_mn = (A->rows < A->cols) ? A->rows : A->cols;
    double *sv = (double*)calloc((size_t)min_mn, sizeof(double));
    if (!sv) return INFINITY;

    int count = matrix_singular_values(A, sv, 1e-10);
    if (count < 2 || sv[count-1] < 1e-15) {
        free(sv);
        return INFINITY;
    }
    double cond = sv[count-1] / sv[0];
    free(sv);
    return cond;
}


/* ==========================================================================
 * Kronecker Product and Vectorization (L3)
 * ========================================================================== */

void matrix_kron(const Matrix *A, const Matrix *B, Matrix *C) {
    int ma = A->rows, na = A->cols;
    int mb = B->rows, nb = B->cols;
    for (int i = 0; i < ma; i++)
        for (int j = 0; j < na; j++) {
            double aij = A->data[i * na + j];
            for (int k = 0; k < mb; k++)
                for (int l = 0; l < nb; l++)
                    C->data[(i*mb+k)*(na*nb)+(j*nb+l)] = aij * B->data[k*nb+l];
        }
}

void matrix_vec(const Matrix *A, double *v) {
    for (int j = 0; j < A->cols; j++)
        for (int i = 0; i < A->rows; i++)
            v[j*A->rows+i] = A->data[i*A->cols+j];
}

void matrix_unvec(const double *v, int rows, int cols, Matrix *A) {
    for (int j = 0; j < cols; j++)
        for (int i = 0; i < rows; i++)
            A->data[i*cols+j] = v[j*rows+i];
}

/* ==========================================================================
 * Matrix Logarithm (L8) - inverse scaling-and-squaring
 * ========================================================================== */

int matrix_log(const Matrix *A, Matrix *logA) {
    if (!A || !logA || A->rows != A->cols) return -1;
    int n = A->rows; if (n <= 0) return -1;
    Matrix Ak = matrix_copy(A);
    Matrix I = matrix_alloc(n, n); matrix_eye(&I);
    Matrix diff = matrix_alloc(n, n);
    int s = 0;
    matrix_sub(&Ak, &I, &diff);
    double ndiff = matrix_norm_fro(&diff);
    while (ndiff > 0.5 && s < 20) {
        matrix_sqrt(&Ak, &diff);
        memcpy(Ak.data, diff.data, (size_t)n*n*sizeof(double));
        matrix_sub(&Ak, &I, &diff);
        ndiff = matrix_norm_fro(&diff);
        s++;
    }
    matrix_sub(&Ak, &I, &diff);
    memcpy(logA->data, diff.data, (size_t)n*n*sizeof(double));
    Matrix powM = matrix_copy(&diff);
    Matrix tmp = matrix_alloc(n, n);
    for (int k = 2; k <= 15; k++) {
        matrix_mul(&powM, &diff, &tmp);
        memcpy(powM.data, tmp.data, (size_t)n*n*sizeof(double));
        double coeff = (k%2==0) ? -1.0/k : 1.0/k;
        for (int i = 0; i < n*n; i++) logA->data[i] += coeff * powM.data[i];
        if (matrix_norm_fro(&powM) < 1e-15) break;
    }
    double sc = (double)(1ULL << s);
    for (int i = 0; i < n*n; i++) logA->data[i] *= sc;
    matrix_free(&Ak); matrix_free(&I); matrix_free(&diff);
    matrix_free(&powM); matrix_free(&tmp);
    return 0;
}

/* ==========================================================================
 * Matrix Square Root (L8) - Denman-Beavers iteration
 * ========================================================================== */

int matrix_sqrt(const Matrix *A, Matrix *sqrtA) {
    if (!A || !sqrtA || A->rows != A->cols) return -1;
    int n = A->rows;
    Matrix Y = matrix_copy(A), Z = matrix_alloc(n, n); matrix_eye(&Z);
    Matrix Yi=matrix_alloc(n,n), Zi=matrix_alloc(n,n), Yn=matrix_alloc(n,n), Zn=matrix_alloc(n,n);
    Matrix T1=matrix_alloc(n,n), T2=matrix_alloc(n,n);
    for (int iter=0; iter<15; iter++) {
        if (matrix_inv(&Y,&Yi)!=0 || matrix_inv(&Z,&Zi)!=0) break;
        matrix_add(&Y,&Zi,&T1); matrix_scale(&T1,0.5,&Yn);
        matrix_add(&Z,&Yi,&T2); matrix_scale(&T2,0.5,&Zn);
        memcpy(Y.data,Yn.data,(size_t)n*n*sizeof(double));
        memcpy(Z.data,Zn.data,(size_t)n*n*sizeof(double));
    }
    memcpy(sqrtA->data,Y.data,(size_t)n*n*sizeof(double));
    matrix_free(&Y);matrix_free(&Z);matrix_free(&Yi);matrix_free(&Zi);
    matrix_free(&Yn);matrix_free(&Zn);matrix_free(&T1);matrix_free(&T2);
    return 0;
}

/* ==========================================================================
 * Sylvester Equation Solver (L5)
 * ========================================================================== */

int matrix_sylvester(const Matrix *A, const Matrix *B, const Matrix *C, Matrix *X) {
    if (!A||!B||!C||!X) return -1;
    int m=A->rows, n=B->rows;
    if (A->cols!=m||B->cols!=n||C->rows!=m||C->cols!=n) return -1;
    Matrix In=matrix_alloc(n,n);matrix_eye(&In);
    Matrix Im=matrix_alloc(m,m);matrix_eye(&Im);
    Matrix K1=matrix_alloc(m*n,m*n);matrix_kron(&In,A,&K1);
    Matrix BT=matrix_alloc(n,n);matrix_transpose(B,&BT);
    Matrix K2=matrix_alloc(m*n,m*n);matrix_kron(&BT,&Im,&K2);
    Matrix K=matrix_alloc(m*n,m*n);matrix_add(&K1,&K2,&K);
    double *cv=(double*)calloc((size_t)m*n,sizeof(double));
    double *xv=(double*)calloc((size_t)m*n,sizeof(double));
    matrix_vec(C,cv);
    int ok=matrix_solve(&K,cv,xv);
    if(ok==0)matrix_unvec(xv,m,n,X);
    free(cv);free(xv);
    matrix_free(&In);matrix_free(&Im);matrix_free(&K1);
    matrix_free(&K2);matrix_free(&K);matrix_free(&BT);
    return ok;
}

/* ==========================================================================
 * Schur Decomposition (L3)
 * ========================================================================== */

int matrix_schur(const Matrix *A, Matrix *Q, Matrix *T) {
    if (!A||!Q||!T||A->rows!=A->cols) return -1;
    int n=A->rows;
    for(int i=0;i<n*n;i++)T->data[i]=A->data[i];
    matrix_eye(Q);
    Matrix QR=matrix_alloc(n,n),Rm=matrix_alloc(n,n);
    for(int iter=0;iter<100;iter++){
        if(matrix_qr(T,&QR,&Rm)!=0)break;
        matrix_mul(&Rm,&QR,T);
        Matrix Qn=matrix_alloc(n,n);matrix_mul(Q,&QR,&Qn);
        memcpy(Q->data,Qn.data,(size_t)n*n*sizeof(double));matrix_free(&Qn);
        int conv=1;
        for(int i=2;i<n;i++)for(int j=0;j<i-1;j++)
            if(fabs(T->data[i*n+j])>1e-10){conv=0;break;}
        if(conv)break;
    }
    matrix_free(&QR);matrix_free(&Rm);
    return 0;
}

/* ==========================================================================
 * Gramians

/* ==========================================================================
 * Gramians (L5)
 *
 * Controllability Gramian Wc: A*Wc + Wc*A^T + B*B^T = 0 (CT)
 * Observability Gramian Wo:  A^T*Wo + Wo*A + C^T*C = 0 (CT)
 *
 * Gramians quantify how much energy is needed to control a state
 * (controllability) or how much output energy a state produces
 * (observability). They are essential for balanced realization
 * and model reduction.
 * ========================================================================== */

int gram_controllability_ct(const Matrix *A, const Matrix *B, Matrix *Wc) {
    if (!A || !B || !Wc) return -1;
    int n = A->rows;

    Matrix BT = matrix_alloc(B->cols, B->rows);
    matrix_transpose(B, &BT);
    Matrix Q = matrix_alloc(n, n);
    matrix_mul(B, &BT, &Q);

    int result = ss_lyapunov_ct(A, &Q, Wc);

    matrix_free(&BT); matrix_free(&Q);
    return result;
}

int gram_observability_ct(const Matrix *A, const Matrix *C, Matrix *Wo) {
    if (!A || !C || !Wo) return -1;
    int n = A->rows;

    Matrix CT = matrix_alloc(C->cols, C->rows);
    matrix_transpose(C, &CT);
    Matrix Q = matrix_alloc(n, n);
    matrix_mul(&CT, C, &Q);

    int result = ss_lyapunov_ct(A, &Q, Wo);

    matrix_free(&CT); matrix_free(&Q);
    return result;
}

int gram_controllability_dt(const Matrix *A, const Matrix *B, Matrix *Wc) {
    if (!A || !B || !Wc) return -1;
    int n = A->rows;

    Matrix BT = matrix_alloc(B->cols, B->rows);
    matrix_transpose(B, &BT);
    Matrix Q = matrix_alloc(n, n);
    matrix_mul(B, &BT, &Q);

    int result = ss_lyapunov_dt(A, &Q, Wc);

    matrix_free(&BT); matrix_free(&Q);
    return result;
}

int gram_observability_dt(const Matrix *A, const Matrix *C, Matrix *Wo) {
    if (!A || !C || !Wo) return -1;
    int n = A->rows;

    Matrix CT = matrix_alloc(C->cols, C->rows);
    matrix_transpose(C, &CT);
    Matrix Q = matrix_alloc(n, n);
    matrix_mul(&CT, C, &Q);

    Matrix AT = matrix_alloc(n, n);
    matrix_transpose(A, &AT);

    int result = ss_lyapunov_dt(&AT, &Q, Wo);

    matrix_free(&CT); matrix_free(&Q); matrix_free(&AT);
    return result;
}

/* ==========================================================================
 * Hankel Matrix (L5)
 *
 * Builds the block Hankel matrix from Markov parameters:
 *   H_ij = C * A^{i+j-1} * B  (Markov parameter h_{i+j})
 *
 * Used in realization theory (Ho-Kalman algorithm) and system
 * identification. The rank of the Hankel matrix equals the
 * McMillan degree of the system.
 * ========================================================================== */

void build_hankel_matrix(const double *markov, int p, int m,
                         int alpha, int beta, Matrix *H) {
    for (int i = 0; i < alpha; i++)
        for (int j = 0; j < beta; j++) {
            int k = i + j;  /* Markov parameter index */
            for (int pi = 0; pi < p; pi++)
                for (int mj = 0; mj < m; mj++)
                    H->data[(i*p + pi) * (beta*m) + (j*m + mj)] =
                        markov[k * p * m + pi * m + mj];
        }
}

/* ==========================================================================
 * Eigenvalue Computation via QR Algorithm (L4)
 *
 * Implements the Francis QR algorithm for real matrices:
 *   1. Reduce to upper Hessenberg form via Householder reflections.
 *   2. Apply implicit QR iterations with Wilkinson shifts.
 *   3. Extract eigenvalues from the quasi-triangular Schur form.
 *
 * The QR algorithm (Francis 1961) is the standard method for
 * computing all eigenvalues of a dense nonsymmetric matrix.
 * Convergence is typically cubic for symmetric and quadratic
 * for nonsymmetric matrices with Wilkinson shifts.
 *
 * Reference: Watkins, "Fundamentals of Matrix Computations" (2010)
 *            Golub & Van Loan, Chapter 7 (2013)
 * ========================================================================== */

/* Direct formula for 2x2 eigenvalue problem */
static void eigen_2x2(const Matrix *A, ComplexEigenvalue *ev) {
    double a = A->data[0], b = A->data[1];
    double c = A->data[2], d = A->data[3];
    double trace = a + d;
    double det = a * d - b * c;
    double disc = trace * trace - 4.0 * det;

    if (disc >= 0.0) {
        double sd = sqrt(disc);
        ev[0].re = (trace + sd) / 2.0; ev[0].im = 0.0;
        ev[1].re = (trace - sd) / 2.0; ev[1].im = 0.0;
    } else {
        ev[0].re = trace / 2.0; ev[0].im =  sqrt(-disc) / 2.0;
        ev[1].re = trace / 2.0; ev[1].im = -sqrt(-disc) / 2.0;
    }
}

/* Reduce matrix to upper Hessenberg form using Householder reflections.
 * H = P_{n-2} * ... * P_1 * A * P_1 * ... * P_{n-2}
 * Each P_k zeros elements below the subdiagonal in column k. */
static void hessenberg_reduce(const Matrix *A, Matrix *H) {
    int n = A->rows;
    memcpy(H->data, A->data, (size_t)n * n * sizeof(double));

    double *v = (double*)malloc((size_t)n * sizeof(double));

    for (int k = 0; k < n - 2; k++) {
        /* Compute sigma = norm of subdiagonal part of column k */
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++)
            sigma += H->data[i * n + k] * H->data[i * n + k];
        if (sigma < 1e-30) continue;

        sigma = sqrt(sigma);
        double xk1 = H->data[(k + 1) * n + k];
        double alpha = (xk1 > 0) ? -sigma : sigma;

        /* Form Householder vector v */
        for (int i = 0; i <= k; i++) v[i] = 0.0;
        v[k + 1] = xk1 - alpha;
        for (int i = k + 2; i < n; i++)
            v[i] = H->data[i * n + k];
        H->data[(k + 1) * n + k] = alpha;

        double vn2 = 0.0;
        for (int i = k + 1; i < n; i++) vn2 += v[i] * v[i];
        if (vn2 < 1e-30) continue;

        /* Apply P from left: H = (I - 2*v*v^T/vn2) * H */
        for (int j = k; j < n; j++) {
            double dot = 0.0;
            for (int i = k + 1; i < n; i++)
                dot += v[i] * H->data[i * n + j];
            double tau = 2.0 * dot / vn2;
            for (int i = k + 1; i < n; i++)
                H->data[i * n + j] -= tau * v[i];
        }

        /* Apply P from right: H = H * (I - 2*v*v^T/vn2) */
        for (int i = 0; i < n; i++) {
            double dot = 0.0;
            for (int j = k + 1; j < n; j++)
                dot += H->data[i * n + j] * v[j];
            double tau = 2.0 * dot / vn2;
            for (int j = k + 1; j < n; j++)
                H->data[i * n + j] -= tau * v[j];
        }
    }
    free(v);
}

/* Implicit QR iteration with Wilkinson shifts on upper Hessenberg matrix.
 * Extracts eigenvalues one by one (or in 2x2 blocks for complex pairs)
 * via deflation. */
static void qr_iteration_eigen(Matrix *H, ComplexEigenvalue *ev) {
    int n = H->rows;
    int k = n - 1;

    for (int iter = 0; iter < 200; iter++) {
        /* Look for small subdiagonal elements to deflate */
        for (int i = 0; i < k; i++) {
            double s = fabs(H->data[i * n + i]) + fabs(H->data[(i + 1) * n + (i + 1)]);
            if (fabs(H->data[(i + 1) * n + i]) < 1e-12 * s)
                H->data[(i + 1) * n + i] = 0.0;
        }

        /* Find the range of unconverged eigenvalues */
        while (k >= 0) {
            if (k == 0) {
                ev[k].re = H->data[0]; ev[k].im = 0.0;
                k--; break;
            }
            if (fabs(H->data[k * n + (k - 1)]) < 1e-12) {
                ev[k].re = H->data[k * n + k]; ev[k].im = 0.0;
                k--; break;
            }
            /* Check for 2x2 block */
            if (k >= 2 && fabs(H->data[(k - 1) * n + (k - 2)]) < 1e-12) {
                double blk[4] = {
                    H->data[(k-1)*n + (k-1)], H->data[(k-1)*n + k],
                    H->data[k*n + (k-1)],       H->data[k*n + k]
                };
                Matrix b2; b2.data = blk; b2.rows = 2; b2.cols = 2; b2.owner = 0;
                ComplexEigenvalue ev2[2];
                eigen_2x2(&b2, ev2);
                ev[k-1] = ev2[0]; ev[k] = ev2[1];
                k -= 2; break;
            }
            /* Active submatrix is 0..k; apply QR step */
            goto apply_qr_step;
        }
        if (k < 0) break;
        continue;

    apply_qr_step:
        {
            int m = k;
            /* Wilkinson shift: eigenvalue of trailing 2x2 closest to H[m,m] */
            double a = H->data[(m-1)*n + (m-1)], b = H->data[(m-1)*n + m];
            double c = H->data[m*n + (m-1)],     d = H->data[m*n + m];
            double tr = a + d, dt = a*d - b*c;
            double disc = tr*tr - 4.0*dt;
            if (disc < 0.0) disc = 0.0;
            double r1 = (tr + sqrt(disc)) / 2.0;
            double r2 = (tr - sqrt(disc)) / 2.0;
            double shift = (fabs(r1 - d) < fabs(r2 - d)) ? r1 : r2;

            /* Implicit shifted QR step via Givens rotations */
            double x = H->data[0] - shift;
            double y = H->data[n + 0];  /* subdiagonal [1,0] */

            for (int i = 0; i < m; i++) {
                double r = hypot(x, y);
                if (r < 1e-15) { x = r; y = 0.0; continue; }
                double cg = x / r, sg = -y / r;

                /* Apply rotation to columns i and i+1 */
                for (int j = (i > 0 ? i - 1 : 0); j < n; j++) {
                    double h1 = H->data[i * n + j];
                    double h2 = H->data[(i + 1) * n + j];
                    H->data[i * n + j]       = cg * h1 - sg * h2;
                    H->data[(i + 1) * n + j] = sg * h1 + cg * h2;
                }

                /* Apply transpose to rows i and i+1 */
                for (int j = 0; j <= i + 1 && j < n; j++) {
                    double h1 = H->data[j * n + i];
                    double h2 = H->data[j * n + (i + 1)];
                    H->data[j * n + i]       = cg * h1 - sg * h2;
                    H->data[j * n + (i + 1)] = sg * h1 + cg * h2;
                }

                if (i < m - 1) {
                    x = H->data[(i + 1) * n + i];
                    y = H->data[(i + 2) * n + i];
                }
            }
        }
    }
}

EigenDecomp eigen_decomp(const Matrix *A) {
    EigenDecomp ed;
    ed.n = A->rows;
    ed.values = NULL;
    ed.vectors = NULL;

    if (ed.n == 0 || A->rows != A->cols) return ed;

    ed.values = (ComplexEigenvalue*)calloc((size_t)ed.n,
                                            sizeof(ComplexEigenvalue));
    if (!ed.values) return ed;

    if (ed.n == 1) {
        ed.values[0].re = A->data[0];
        ed.values[0].im = 0.0;
        return ed;
    }

    if (ed.n == 2) {
        eigen_2x2(A, ed.values);
        return ed;
    }

    /* For n > 2: Hessenberg reduction + QR iteration */
    Matrix H = matrix_alloc(ed.n, ed.n);
    hessenberg_reduce(A, &H);
    qr_iteration_eigen(&H, ed.values);
    matrix_free(&H);

    return ed;
}

void eigen_free(EigenDecomp *ed) {
    if (ed) {
        free(ed->values);
        ed->values = NULL;
        if (ed->vectors) {
            matrix_free(ed->vectors);
            free(ed->vectors);
            ed->vectors = NULL;
        }
        ed->n = 0;
    }
}

/* Check continuous-time stability: all Re(lambda) < -margin */
int eigen_all_stable_ct(const EigenDecomp *ed, double margin) {
    if (!ed || !ed->values) return 0;
    for (int i = 0; i < ed->n; i++)
        if (ed->values[i].re >= -margin) return 0;
    return 1;
}

/* Check discrete-time stability: all |lambda| < 1 - margin */
int eigen_all_stable_dt(const EigenDecomp *ed, double margin) {
    if (!ed || !ed->values) return 0;
    for (int i = 0; i < ed->n; i++) {
        double mag = sqrt(ed->values[i].re * ed->values[i].re +
                          ed->values[i].im * ed->values[i].im);
        if (mag >= 1.0 - margin) return 0;
    }
    return 1;
}

/* Spectral radius: rho(A) = max_i |lambda_i| */
double eigen_spectral_radius(const EigenDecomp *ed) {
    if (!ed || !ed->values) return 0.0;
    double max_radius = 0.0;
    for (int i = 0; i < ed->n; i++) {
        double r = sqrt(ed->values[i].re * ed->values[i].re +
                        ed->values[i].im * ed->values[i].im);
        if (r > max_radius) max_radius = r;
    }
    return max_radius;
}

/* Spectral abscissa: alpha(A) = max_i Re(lambda_i) */
double eigen_spectral_abscissa(const EigenDecomp *ed) {
    if (!ed || !ed->values) return 0.0;
    double max_re = -INFINITY;
    for (int i = 0; i < ed->n; i++)
        if (ed->values[i].re > max_re) max_re = ed->values[i].re;
    return max_re;
}

/* ==========================================================================
 * Utility Print Functions
 * ========================================================================== */

void matrix_print(const Matrix *mat, const char *name) {
    if (!mat || !mat->data) {
        printf("%s = NULL\n", name ? name : "?");
        return;
    }
    printf("%s (%dx%d):\n", name ? name : "matrix", mat->rows, mat->cols);
    for (int i = 0; i < mat->rows; i++) {
        printf("  ");
        for (int j = 0; j < mat->cols; j++)
            printf("%12.6f ", mat->data[i * mat->cols + j]);
        printf("\n");
    }
}

void eigen_print(const EigenDecomp *ed) {
    if (!ed || !ed->values) {
        printf("Eigenvalues = NULL\n");
        return;
    }
    printf("Eigenvalues (%d):\n", ed->n);
    for (int i = 0; i < ed->n; i++) {
        if (fabs(ed->values[i].im) < 1e-12) {
            printf("  lambda[%d] = %12.6f\n", i, ed->values[i].re);
        } else {
            printf("  lambda[%d] = %12.6f %c %12.6fi\n", i,
                   ed->values[i].re,
                   (ed->values[i].im >= 0) ? '+' : '-',
                   fabs(ed->values[i].im));
        }
    }
}

/* ==========================================================================
 * Lyapunov Equation Solvers (L4)
 *
 * Continuous-time Lyapunov equation:
 *   A * P + P * A^T + Q = 0   (Lyapunov, 1892)
 *
 * Discrete-time Lyapunov equation (Stein equation):
 *   A * P * A^T - P + Q = 0
 *
 * Solved via Kronecker product:
 *   (I (x) A + A (x) I) * vec(P) = -vec(Q)     [CT]
 *   (A (x) A - I (x) I) * vec(P) = -vec(Q)     [DT]
 *
 * Lyapunov's direct method: if A is Hurwitz (CT) or Schur (DT)
 * and Q > 0, then the solution P > 0 is unique and V(x) = x^T*P*x
 * is a Lyapunov function proving asymptotic stability.
 *
 * Reference: Lyapunov, "The General Problem of the Stability of
 *   Motion" (1892); Chen (1999), Section 3.5.
 * ========================================================================== */

int ss_lyapunov_ct(const Matrix *A, const Matrix *Q, Matrix *P) {
    if (!A || !Q || !P) return -1;
    int n = A->rows;
    if (A->cols != n || Q->rows != n || Q->cols != n ||
        P->rows != n || P->cols != n) return -1;

    /* (I (x) A + A (x) I) * vec(P) = -vec(Q) */
    Matrix I = matrix_alloc(n, n); matrix_eye(&I);

    Matrix K1 = matrix_alloc(n * n, n * n);
    matrix_kron(&I, A, &K1);

    Matrix K2 = matrix_alloc(n * n, n * n);
    matrix_kron(A, &I, &K2);

    Matrix K = matrix_alloc(n * n, n * n);
    matrix_add(&K1, &K2, &K);

    double *qv = (double*)calloc((size_t)n * n, sizeof(double));
    double *pv = (double*)calloc((size_t)n * n, sizeof(double));
    matrix_vec(Q, qv);
    for (int i = 0; i < n * n; i++) qv[i] = -qv[i];

    int result = matrix_solve(&K, qv, pv);
    if (result == 0) matrix_unvec(pv, n, n, P);

    free(qv); free(pv);
    matrix_free(&I); matrix_free(&K1); matrix_free(&K2); matrix_free(&K);
    return result;
}

int ss_lyapunov_dt(const Matrix *A, const Matrix *Q, Matrix *P) {
    if (!A || !Q || !P) return -1;
    int n = A->rows;
    if (A->cols != n || Q->rows != n || Q->cols != n ||
        P->rows != n || P->cols != n) return -1;

    /* (A (x) A - I (x) I) * vec(P) = -vec(Q) */
    Matrix In2 = matrix_alloc(n * n, n * n); matrix_eye(&In2);

    Matrix K = matrix_alloc(n * n, n * n);
    matrix_kron(A, A, &K);

    /* Subtract I */
    for (int i = 0; i < n * n; i++)
        K.data[i * (n * n) + i] -= 1.0;

    double *qv = (double*)calloc((size_t)n * n, sizeof(double));
    double *pv = (double*)calloc((size_t)n * n, sizeof(double));
    matrix_vec(Q, qv);
    for (int i = 0; i < n * n; i++) qv[i] = -qv[i];

    int result = matrix_solve(&K, qv, pv);
    if (result == 0) matrix_unvec(pv, n, n, P);

    free(qv); free(pv);
    matrix_free(&In2); matrix_free(&K);
    return result;
}
