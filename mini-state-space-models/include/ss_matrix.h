/**
 * @file ss_matrix.h
 * @brief Advanced matrix algorithms for state-space computation
 *
 * L3 Mathematical Structures: QR decomposition, Schur form, SVD,
 * Kronecker product, matrix functions.
 * L5 Computational Methods: Efficient implementations for control.
 */

#ifndef SS_MATRIX_H
#define SS_MATRIX_H

#include "ss_model.h"

/* ==========================================================================
 * L3: QR Decomposition (Householder reflections)
 * ========================================================================== */

/** QR decomposition: A = Q*R where Q is orthogonal (m x m) and R is
 *  upper triangular (m x n). For an m x n matrix.
 *  Q and R must be pre-allocated. Returns 0 on success. */
int matrix_qr(const Matrix *A, Matrix *Q, Matrix *R);

/** Solve least squares min||A*x - b||_2 using QR decomposition.
 *  For overdetermined systems (m > n). x must be pre-allocated (n). */
int matrix_qr_ls(const Matrix *A, const double *b, double *x);

/* ==========================================================================
 * L3: Singular Value Decomposition (Golub-Reinsch algorithm)
 * ========================================================================== */

/** Compute singular values of matrix A. sv must be pre-allocated
 *  with min(rows, cols) entries. Returns number of non-zero singular
 *  values (above tolerance). */
int matrix_singular_values(const Matrix *A, double *sv, double tol);

/** Condition number (ratio of largest to smallest singular value) */
double matrix_cond(const Matrix *A);

/* ==========================================================================
 * L3: Schur Decomposition
 * ========================================================================== */

/** Real Schur decomposition: A = Q*T*Q^T where Q is orthogonal and
 *  T is quasi-upper-triangular (real Schur form).
 *  Q and T must be pre-allocated (n x n). Returns 0 on success. */
int matrix_schur(const Matrix *A, Matrix *Q, Matrix *T);

/* ==========================================================================
 * L3: Cholesky Decomposition (for symmetric positive definite matrices)
 * ========================================================================== */

/** Cholesky decomposition: A = L*L^T where L is lower triangular.
 *  A must be symmetric positive definite. L must be pre-allocated.
 *  Only the lower triangle of A is read. Returns 0 on success, -1 if
 *  not positive definite. */
int matrix_cholesky(const Matrix *A, Matrix *L);

/** Solve A*x = b where A is SPD, given its Cholesky factor L.
 *  Forward and back substitution. x must be pre-allocated (n). */
void matrix_cholesky_solve(const Matrix *L, const double *b, double *x);

/* ==========================================================================
 * L3: Kronecker Product and Vectorization
 * ========================================================================== */

/** Kronecker product: C = A ⊗ B. C is (m*p) x (n*q) for A (m x n), B (p x q).
 *  C must be pre-allocated. Used in Lyapunov equation solutions. */
void matrix_kron(const Matrix *A, const Matrix *B, Matrix *C);

/** Vectorization: stack columns of A into a single vector v.
 *  v must be pre-allocated with size rows*cols. */
void matrix_vec(const Matrix *A, double *v);

/** Inverse vectorization: reshape vector v into matrix A (column-major).
 *  A must be pre-allocated. */
void matrix_unvec(const double *v, int rows, int cols, Matrix *A);

/* ==========================================================================
 * L3: Matrix Functions for Control
 * ========================================================================== */

/** Matrix logarithm (principal): log(A) using inverse scaling-and-squaring.
 *  Required for discrete-to-continuous conversion.
 *  logA must be pre-allocated (n x n). Returns 0 on success. */
int matrix_log(const Matrix *A, Matrix *logA);

/** Matrix square root (principal): sqrt(A) using Denman-Beavers iteration.
 *  sqrtA must be pre-allocated (n x n). Returns 0 on success. */
int matrix_sqrt(const Matrix *A, Matrix *sqrtA);

/** Solve Sylvester equation: A*X + X*B = C.
 *  Bartels-Stewart algorithm via Schur decomposition.
 *  X must be pre-allocated (m x n) for A (m x m), B (n x n). */
int matrix_sylvester(const Matrix *A, const Matrix *B, const Matrix *C, Matrix *X);

/* ==========================================================================
 * L5: Gramians (Controllability and Observability)
 * ========================================================================== */

/** Compute controllability Gramian by solving Lyapunov equation:
 *  A*Wc + Wc*A^T + B*B^T = 0 (continuous-time).
 *  Wc must be pre-allocated (n x n). */
int gram_controllability_ct(const Matrix *A, const Matrix *B, Matrix *Wc);

/** Compute observability Gramian:
 *  A^T*Wo + Wo*A + C^T*C = 0 (continuous-time).
 *  Wo must be pre-allocated (n x n). */
int gram_observability_ct(const Matrix *A, const Matrix *C, Matrix *Wo);

/** Compute discrete-time controllability Gramian:
 *  A*Wc*A^T - Wc + B*B^T = 0.
 *  Wc must be pre-allocated (n x n). */
int gram_controllability_dt(const Matrix *A, const Matrix *B, Matrix *Wc);

/** Compute discrete-time observability Gramian:
 *  A^T*Wo*A - Wo + C^T*C = 0.
 *  Wo must be pre-allocated (n x n). */
int gram_observability_dt(const Matrix *A, const Matrix *C, Matrix *Wo);

/* ==========================================================================
 * L5: Hankel Matrix
 * ========================================================================== */

/** Build Hankel matrix from Markov parameters.
 *  Markov parameters: h_k = C*A^{k-1}*B for k = 1, 2, ...
 *  H is (p*alpha) x (m*beta) where alpha = number of block-rows,
 *  beta = number of block-columns. Used in realization theory. */
void build_hankel_matrix(const double *markov, int p, int m,
                         int alpha, int beta, Matrix *H);

#endif /* SS_MATRIX_H */
