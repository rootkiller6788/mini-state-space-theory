/**
 * @file canonical_matrix.h
 * @brief Extended matrix operations and linear algebra types
 *
 * Additional matrix types and operations beyond those in canonical_forms.h.
 * Includes sparse matrix support, complex matrix operations, and
 * specialized matrix forms (Toeplitz, Hankel, circulant).
 */
#ifndef CANONICAL_MATRIX_H
#define CANONICAL_MATRIX_H

#include "canonical_forms.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---- Specialized Matrix Types ---- */

/** Sparse matrix in COO (coordinate) format */
typedef struct {
    size_t  *rows;
    size_t  *cols;
    double  *values;
    size_t   nnz;
    size_t   nrows;
    size_t   ncols;
} sparse_matrix_t;

/** Complex number (simple representation) */
typedef struct {
    double real;
    double imag;
} complex_double_t;

/** Complex matrix (real and imaginary parts stored separately) */
typedef struct {
    matrix_t *real_part;
    matrix_t *imag_part;
} complex_matrix_t;

/** Toeplitz matrix (constant along diagonals) */
typedef struct {
    double  *col;     /* first column elements */
    double  *row;     /* first row elements (row[0] = col[0]) */
    size_t   n;
} toeplitz_matrix_t;

/** Hankel matrix (constant along anti-diagonals) */
typedef struct {
    double  *entries; /* generating sequence */
    size_t   n;
} hankel_matrix_t;

/* ---- Sparse Matrix Operations ---- */

sparse_matrix_t *sparse_alloc(size_t nrows, size_t ncols, size_t nnz_max);
void sparse_free(sparse_matrix_t *s);
void sparse_set(sparse_matrix_t *s, size_t idx, size_t row, size_t col, double value);
matrix_t *sparse_to_dense(const sparse_matrix_t *s);
sparse_matrix_t *dense_to_sparse(const matrix_t *m, double tol);

/* ---- Complex Matrix Operations ---- */

complex_matrix_t *complex_matrix_alloc(size_t nrows, size_t ncols);
void complex_matrix_free(complex_matrix_t *cm);
void complex_matrix_eigenvalues(const matrix_t *A,
                                 complex_double_t *eigenvalues);

/* ---- Toeplitz Matrix Operations ---- */

toeplitz_matrix_t *toeplitz_alloc(size_t n);
void toeplitz_free(toeplitz_matrix_t *t);
matrix_t *toeplitz_to_dense(const toeplitz_matrix_t *t);
matrix_t *toeplitz_solve(const toeplitz_matrix_t *T, const matrix_t *b);

/* ---- Hankel Matrix Operations ---- */

hankel_matrix_t *hankel_alloc(size_t n);
void hankel_free(hankel_matrix_t *h);
matrix_t *hankel_to_dense(const hankel_matrix_t *h);
void hankel_svd(const hankel_matrix_t *h, double *singular_values);

/* ---- Matrix Decompositions (Extended) ---- */

/** Singular Value Decomposition: A = U * Sigma * V^T.
 *  U is m x m, Sigma is m x n (diagonal), V is n x n.
 *  O(m n^2) for m >= n. Ref: Golub & Van Loan Ch.8.6 */
int matrix_svd(const matrix_t *A,
               matrix_t **U, double **sigma, matrix_t **VT);

/** LU decomposition with explicit L and U output.
 *  PA = LU where P is a permutation. */
int matrix_lu_decompose(const matrix_t *A,
                        matrix_t **L, matrix_t **U, size_t **p);

/** Cholesky decomposition: A = L * L^T for symmetric positive definite A.
 *  O(n^3/3). Returns lower triangular L. */
matrix_t *matrix_cholesky(const matrix_t *A);

/** Compute the pseudoinverse A^+ via SVD. */
matrix_t *matrix_pinv(const matrix_t *A, double tolerance);

/** Compute the condition number: cond(A) = ||A|| * ||A^{-1}||.
 *  Uses Frobenius norm. Returns INFINITY if singular. */
double matrix_condition(const matrix_t *A);

/** Solve the discrete-time algebraic Riccati equation (DARE):
 *  X = A^T X A - A^T X B (R + B^T X B)^{-1} B^T X A + Q.
 *  O(n^3). Ref: Laub, IEEE TAC 1979 */
matrix_t *dare_solve(const matrix_t *A, const matrix_t *B,
                     const matrix_t *Q, const matrix_t *R);

/** Solve the continuous-time algebraic Riccati equation (CARE):
 *  A^T X + X A - X B R^{-1} B^T X + Q = 0.
 *  O(n^3). Ref: Laub, IEEE TAC 1979 */
matrix_t *care_solve(const matrix_t *A, const matrix_t *B,
                     const matrix_t *Q, const matrix_t *R);

/** Compute the matrix logarithm (principal branch) via
 *  inverse scaling-and-squaring. O(n^3). */
matrix_t *matrix_logm(const matrix_t *A);

/** Compute A raised to power p: A^p = exp(p * log(A)).
 *  O(n^3). p can be fractional. */
matrix_t *matrix_pow(const matrix_t *A, double p);

/** Kronecker product: A ⊗ B (size (ma*mb) x (na*nb)).
 *  O((ma*na)*(mb*nb)). */
matrix_t *matrix_kron(const matrix_t *A, const matrix_t *B);

/** Vectorize (column-major stacking) of matrix. m*n x 1 column vector. */
matrix_t *matrix_vec(const matrix_t *A);

#ifdef __cplusplus
}
#endif

#endif /* CANONICAL_MATRIX_H */
