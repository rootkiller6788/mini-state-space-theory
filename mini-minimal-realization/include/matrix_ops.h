/**
 * @file matrix_ops.h
 * @brief Linear Algebra Operations for Minimal Realization Theory
 *
 * Implements core matrix operations needed across all realization algorithms.
 * Each function maps to a specific mathematical operation from linear algebra
 * (L3: Mathematical Structures).
 *
 * Reference: Golub & Van Loan, "Matrix Computations", 4th Ed, 2013
 *            Horn & Johnson, "Matrix Analysis", 2nd Ed, 2012
 *
 * Course mapping: MIT 6.241 (Dynamic Systems), Stanford ENGR207B (Linear)
 *
 * @knowledge L3: vector spaces, linear maps, matrix factorizations
 */

#ifndef MINI_MATRIX_OPS_H
#define MINI_MATRIX_OPS_H

#include <stddef.h>   /* size_t */

/*──────────────────────────────────────────────────────────────────────
 * Data Structures
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Dense real matrix stored in row-major order.
 *
 * Represents a linear map R^n → R^m (or a vector in R^{m×n}).
 * Memory layout: A(i,j) = data[i * cols + j].
 *
 * Theorem 3.2.1 (Horn&Johnson): The set of m×n real matrices
 * forms a vector space of dimension m·n over R.
 */
typedef struct {
    double *data;      /**< row-major storage, size = rows*cols */
    size_t  rows;      /**< number of rows (output dimension) */
    size_t  cols;      /**< number of columns (input dimension) */
    int     owns_data; /**< 1 if this struct should free(data) */
} Matrix;

/**
 * @brief Complex number for eigenvalue computations.
 */
typedef struct {
    double re;
    double im;
} Complex;

/**
 * @brief SVD decomposition result U * Sigma * V^T.
 *
 * U: m×m orthogonal, Sigma: m×n diagonal, V: n×n orthogonal.
 *
 * Theorem (Golub-Van Loan §2.5): Every real m×n matrix A
 * admits a singular value decomposition A = U Σ V^T.
 */
typedef struct {
    Matrix U;
    Matrix V;
    double *singular_values; /**< length = min(m,n) */
    size_t  rank;
} SVDResult;

/**
 * @brief QR decomposition A = Q * R.
 *
 * Q: m×m orthogonal, R: m×n upper triangular.
 */
typedef struct {
    Matrix Q;
    Matrix R;
} QRResult;

/**
 * @brief Eigenvalue decomposition result.
 */
typedef struct {
    Complex *eigenvalues;  /**< length = n */
    Matrix   eigenvectors; /**< n×n, columns are eigenvectors */
} EigenResult;

/*──────────────────────────────────────────────────────────────────────
 * Matrix Lifecycle (L3: Vector Space Operations)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Allocate a new matrix (uninitialized data).
 * Complexity: O(rows·cols)
 */
Matrix* matrix_alloc(size_t rows, size_t cols);

/**
 * @brief Deep copy a matrix.
 * Complexity: O(rows·cols)
 */
Matrix* matrix_copy(const Matrix *A);

/**
 * @brief Free a matrix and its data.
 * Complexity: O(1)
 */
void matrix_free(Matrix *A);

/**
 * @brief Create an identity matrix of size n×n.
 * Complexity: O(n²)
 */
Matrix* matrix_identity(size_t n);

/**
 * @brief Create a zero matrix.
 * Complexity: O(rows·cols)
 */
Matrix* matrix_zeros(size_t rows, size_t cols);

/**
 * @brief Create a diagonal matrix from a vector.
 * Complexity: O(n²)
 */
Matrix* matrix_diag(const double *diag_vals, size_t n);

/*──────────────────────────────────────────────────────────────────────
 * Matrix Access & Inspection
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Get element A(i,j). Row i (0-based), col j (0-based).
 * Complexity: O(1)
 */
double matrix_get(const Matrix *A, size_t i, size_t j);

/**
 * @brief Set element A(i,j).
 * Complexity: O(1)
 */
void matrix_set(Matrix *A, size_t i, size_t j, double val);

/**
 * @brief Print matrix to stdout (for debugging/examples).
 * Complexity: O(rows·cols)
 */
void matrix_print(const Matrix *A, const char *name);

/**
 * @brief Extract a submatrix A[r0:r1, c0:c1].
 * Complexity: O((r1-r0)·(c1-c0))
 */
Matrix* matrix_submatrix(const Matrix *A,
                         size_t r0, size_t r1,
                         size_t c0, size_t c1);

/**
 * @brief Extract column j as a column vector.
 * Complexity: O(rows)
 */
Matrix* matrix_column(const Matrix *A, size_t j);

/**
 * @brief Set column j from a vector.
 * Complexity: O(rows)
 */
void matrix_set_column(Matrix *A, size_t j, const double *col_data);

/*──────────────────────────────────────────────────────────────────────
 * Matrix Arithmetic (L3: Linear Map Operations)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief C = A + B.
 * Theorem: Matrix addition is commutative and associative (vector space axiom).
 * Complexity: O(rows·cols)
 */
Matrix* matrix_add(const Matrix *A, const Matrix *B);

/**
 * @brief C = A - B.
 * Complexity: O(rows·cols)
 */
Matrix* matrix_subtract(const Matrix *A, const Matrix *B);

/**
 * @brief C = A * B.  Standard matrix multiplication.
 * A: m×k, B: k×n → C: m×n.
 *
 * Theorem: Matrix multiplication corresponds to composition of linear maps.
 * Complexity: O(m·k·n)
 */
Matrix* matrix_multiply(const Matrix *A, const Matrix *B);

/**
 * @brief C = scalar * A.
 * Complexity: O(rows·cols)
 */
Matrix* matrix_scale(const Matrix *A, double scalar);

/**
 * @brief Compute A^T (transpose).
 * Complexity: O(rows·cols)
 */
Matrix* matrix_transpose(const Matrix *A);

/**
 * @brief Frobenius norm ||A||_F = sqrt(Σ a_ij²).
 * Complexity: O(rows·cols)
 */
double matrix_frobenius_norm(const Matrix *A);

/**
 * @brief Trace of a square matrix.
 * Complexity: O(n)
 */
double matrix_trace(const Matrix *A);

/**
 * @brief Compute A^T * A.
 * Complexity: O(m·n²) for m×n matrix
 */
Matrix* matrix_ata(const Matrix *A);

/**
 * @brief Compute A * A^T.
 * Complexity: O(m²·n) for m×n matrix
 */
Matrix* matrix_aat(const Matrix *A);

/*──────────────────────────────────────────────────────────────────────
 * Linear Systems and Inverses
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Solve A x = b via Gaussian elimination with partial pivoting.
 *
 * Theorem 3.1.1: A unique solution exists iff det(A) ≠ 0.
 *
 * @param A  n×n coefficient matrix (modified in-place!)
 * @param b  n-vector right-hand side (modified in-place to solution!)
 * @return   0 on success, -1 if singular
 *
 * Complexity: O(n³)
 */
int matrix_solve_inplace(Matrix *A, double *b, size_t n);

/**
 * @brief Compute matrix inverse via Gauss-Jordan elimination.
 * Complexity: O(n³)
 */
Matrix* matrix_inverse(const Matrix *A);

/**
 * @brief Compute matrix rank via Gaussian elimination.
 * Complexity: O(m·n·min(m,n))
 */
size_t matrix_rank(const Matrix *A);

/**
 * @brief Compute determinant via Gaussian elimination with pivoting.
 * Complexity: O(n³)
 */
double matrix_determinant(const Matrix *A);

/**
 * @brief Compute condition number (2-norm estimate via power iteration).
 * Complexity: O(k·n²) where k = iteration count
 */
double matrix_condition_number(const Matrix *A, int max_iters);

/*──────────────────────────────────────────────────────────────────────
 * Matrix Factorizations (L3: Structure Theorems)
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief QR decomposition via Householder reflections.
 *
 * Theorem 5.2.1 (Golub-Van Loan): Every m×n matrix A (m≥n)
 * can be factored as A = Q R where Q is orthogonal and R
 * is upper triangular.
 *
 * Complexity: O(m·n²)
 */
QRResult* matrix_qr(const Matrix *A);

/**
 * @brief SVD via one-sided Jacobi algorithm.
 *
 * For the matrix A (m×n), computes A = U Σ V^T.
 *
 * Theorem 2.5.2 (Eckart-Young): The best rank-k approximation
 * to A in Frobenius norm is A_k = Σ_{i=1}^k σ_i u_i v_i^T.
 *
 * Complexity: O(m·n·min(m,n)) per sweep
 */
SVDResult* matrix_svd(const Matrix *A, int max_sweeps, double tol);

/**
 * @brief Free SVD result.
 */
void svd_result_free(SVDResult *r);

/**
 * @brief Free QR result.
 */
void qr_result_free(QRResult *r);

/**
 * @brief Compute eigenvalues of a real symmetric matrix via QR algorithm.
 *
 * Theorem (Spectral Theorem): A real symmetric matrix has real
 * eigenvalues and an orthonormal basis of eigenvectors.
 *
 * Complexity: O(n³)
 */
EigenResult* matrix_eigen_symmetric(const Matrix *A, int max_iters, double tol);

/**
 * @brief Free eigenvalue result.
 */
void eigen_result_free(EigenResult *r);

/*──────────────────────────────────────────────────────────────────────
 * Special Matrices for Control Theory
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Build controllability matrix C = [B AB A²B ... A^{n-1}B].
 *
 * Theorem (Kalman 1960): System is controllable iff rank(C) = n.
 *
 * Complexity: O(n³·m) for A: n×n, B: n×m
 */
Matrix* matrix_controllability(const Matrix *A, const Matrix *B);

/**
 * @brief Build observability matrix O = [C; CA; CA²; ...; CA^{n-1}].
 *
 * Theorem (Kalman 1960): System is observable iff rank(O) = n.
 *
 * Complexity: O(n³·p) for A: n×n, C: p×n
 */
Matrix* matrix_observability(const Matrix *A, const Matrix *C);

/**
 * @brief Build Hankel matrix from Markov parameters.
 *
 * A Hankel matrix H has constant values along anti-diagonals:
 * H_{ij} = h_{i+j-1} where h_k are Markov parameters h_k = C A^{k-1} B.
 *
 * Theorem (Ho-Kalman 1966): The rank of the infinite Hankel matrix
 * equals the McMillan degree (order of minimal realization).
 *
 * Complexity: O(rows·cols)
 */
Matrix* matrix_hankel(const double *markov_params, size_t num_params,
                      size_t block_rows, size_t block_cols);

/**
 * @brief Compute the matrix exponential e^{At} via Padé approximation.
 * Used for discretization and transition matrix computation.
 *
 * Theorem: Φ(t) = e^{At} is the state transition matrix of ẋ = A x.
 *
 * Complexity: O(n³) per evaluation
 */
Matrix* matrix_expm(const Matrix *A, double t, int pade_order);

/**
 * @brief Kronecker product A ⊗ B.
 *
 * Used in Lyapunov equation solution and system interconnections.
 *
 * Complexity: O((m₁·n₁)·(m₂·n₂))
 */
Matrix* matrix_kronecker(const Matrix *A, const Matrix *B);

/**
 * @brief Vectorize a matrix (stack columns).
 * Complexity: O(rows·cols)
 */
double* matrix_vectorize(const Matrix *A);

/**
 * @brief Reshape a vector to a matrix (un-vectorize).
 * @param vec  flat array
 * @param rows target rows
 * @param cols target cols
 * Complexity: O(rows·cols)
 */
Matrix* matrix_reshape(const double *vec, size_t rows, size_t cols);

#endif /* MINI_MATRIX_OPS_H */
