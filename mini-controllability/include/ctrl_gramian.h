#ifndef CTRL_GRAMIAN_H
#define CTRL_GRAMIAN_H

/**
 * ctrl_gramian.h - Controllability Gramian theory and computation
 *
 * Implements the controllability Gramian for continuous and discrete-time
 * LTI systems, including finite/infinite horizon computation and the
 * associated Lyapunov equation solvers.
 *
 * L1: Controllability Gramian definition (continuous & discrete)
 * L3: Lyapunov equation structure, spectral decomposition
 * L4: Gramian positive definiteness theorem (controllability equivalence)
 * L5: Bartels-Stewart algorithm for Lyapunov equation, matrix exponential
 *
 * Theorem (Gramian test): (A,B) controllable iff Wc(T) > 0 for any T > 0.
 * For stable A, the infinite-horizon Gramian is the unique solution to
 * the continuous Lyapunov equation A Wc + Wc A^T + B B^T = 0.
 */

/* Types from mini-controllability.h (included first) */

#define CTRL_GRAMIAN_MAX_ITER 2000
#define CTRL_GRAMIAN_DEFAULT_T 10.0

/* L3: Compute matrix exponential exp(A*t) via Pade approximation with scaling.
 * Complexity: O(n^3) for n x n matrix. */
int ctrl_expm(const double *A, int n, double t, double *result);

/* L3: Compute matrix-matrix product C = A * B where A is m x k, B is k x n.
 * All matrices stored row-major. */
void ctrl_matmul(const double *A, const double *B, double *C,
                  int m, int k, int n);

/* L3: Compute matrix transpose. */
void ctrl_transpose(const double *A, int rows, int cols, double *AT);

/* L3: Compute eigenvalues of symmetric matrix via Jacobi method.
 * Used for checking Gramian positive definiteness. */
int ctrl_symeig(const double *A, int n, double *eigenvalues);

/* L5: Solve continuous Lyapunov equation via Bartels-Stewart algorithm.
 *   A * X + X * A^T + Q = 0
 * Requires A to be in real Schur form (block upper triangular).
 * Complexity: O(n^3). */
int ctrl_bartels_stewart(const double *A, int n, const double *Q, double *X);

/* L5: Compute real Schur decomposition of a matrix.
 *   A = U * T * U^T  where T is quasi-upper triangular.
 * Implemented via the QR algorithm with Francis double shifts. */
int ctrl_schur_decompose(double *A, int n, double *U, double *wr, double *wi);

/* L3: Check if a symmetric matrix is positive definite.
 * Uses Cholesky decomposition attempt (fails if not PD)
 * and eigenvalue check via Gershgorin circle theorem. */
bool ctrl_is_positive_definite(const double *M, int n, double tol);

/* L3: Compute Cholesky decomposition L * L^T of symmetric positive definite A.
 * Returns 0 on success, -1 if not positive definite. */
int ctrl_cholesky(const double *A, int n, double *L);

/* L5: Solve linear system A x = b via LU decomposition with partial pivoting.
 * A is n x n, b is n x 1, result stored in x.
 * Returns 0 on success, -1 if singular. */
int ctrl_lu_solve(double *A, int n, const double *b, double *x);

#endif /* CTRL_GRAMIAN_H */
