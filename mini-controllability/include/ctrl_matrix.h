#ifndef CTRL_MATRIX_H
#define CTRL_MATRIX_H

/**
 * ctrl_matrix.h - Controllability matrix construction and rank analysis
 *
 * Implements Kalman's controllability matrix construction and the rank
 * condition for LTI systems.  Provides multiple rank computation methods
 * (SVD and QR) with configurable numerical tolerances.
 *
 * L1: Controllability matrix definition Ctr=[B,AB,...,A^{n-1}B]
 * L4: Kalman rank condition theorem
 * L5: Rank computation via SVD and QR decomposition
 */

/* Types from mini-controllability.h (included first) */

/* L4: Kalman Rank Condition Theorem
 *
 * The pair (A,B) is controllable if and only if the controllability matrix
 *   Ctr = [B, AB, A^2 B, ..., A^{n-1} B]
 * has full row rank n.
 *
 * Proof sketch: By Cayley-Hamilton, any higher power A^k (k>=n) can be
 * expressed as a linear combination of {I, A, ..., A^{n-1}}.  Therefore
 * the reachability subspace is exactly the column space of Ctr.
 *
 * Reference: Kalman (1960), "On the General Theory of Control Systems"
 */

/* L5: Build controllability matrix in one pass using iterative multiplication.
 * Complexity: O(n^3 * m) time, O(n^2 * m) space. */
ctrl_result_t ctrl_matrix_build(const ctrl_system_t *sys, ctrl_matrix_t *ctrb);

/* L4: Kalman rank test with numerical safeguards.
 * Returns CTRL_RESULT_CONTROLLABLE iff rank(Ctr) == n. */
ctrl_result_t ctrl_rank_test(const ctrl_system_t *sys, ctrl_matrix_t *ctrb);

/* L5: Compute rank via Householder QR with column pivoting.
 * This is the recommended method for large systems. */
int ctrl_rank_via_qr(double *M, int rows, int cols, double tol);

/* L5: Compute rank via Singular Value Decomposition (Golub-Reinsch).
 * More accurate but O(n^3) -- use for small to medium systems. */
int ctrl_rank_via_svd(double *M, int rows, int cols, double tol);

/* L5: Compute SVD of a general m x n matrix.
 * Returns the singular values in 's' (size min(m,n)). */
int ctrl_svd_decompose(double *A, int m, int n,
                        double *U, double *S, double *Vt);

/* L5: QR decomposition with column pivoting (Householder reflections).
 * Q is stored implicitly in the lower triangular part + tau vector. */
int ctrl_qr_pivot(double *A, int m, int n, double *tau, int *pivot);

#endif /* CTRL_MATRIX_H */
