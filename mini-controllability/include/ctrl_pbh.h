#ifndef CTRL_PBH_H
#define CTRL_PBH_H

/**
 * ctrl_pbh.h - Popov-Belevitch-Hautus (PBH) controllability tests
 *
 * Implements the PBH eigenvector test and the PBH rank test, providing
 * an eigenvalue-based characterisation of controllability complementary
 * to the Kalman rank condition.
 *
 * L1: PBH test definition
 * L4: PBH theorem (both eigenvector and rank forms)
 * L5: Eigenvalue computation, rank of complex augmented matrices
 *
 * PBH Eigenvector Theorem (Hautus, 1969):
 *   (A,B) is NOT controllable iff there exists a left eigenvector v != 0
 *   of A (i.e., v^T A = lambda v^T) such that v^T B = 0.
 *
 * PBH Rank Theorem:
 *   (A,B) is controllable iff rank([lambda I - A, B]) = n
 *   for all eigenvalues lambda of A.
 *
 * The rank test extends to ALL complex s: for s NOT an eigenvalue,
 * rank([sI - A, B]) = n automatically since sI - A is invertible.
 * Therefore only eigenvalues need to be checked.
 */

/* Types from mini-controllability.h (included first) */

/* L4: PBH eigenvector test.
 * For each eigenvalue, check if any left eigenvector is orthogonal to B.
 * Equivalent to checking rank([lambda*I - A^T; B^T]) < n. */
ctrl_result_t ctrl_pbh_eigenvector_test(const ctrl_system_t *sys,
                                         ctrl_pbh_result_t *result);

/* L4: PBH rank test.
 * For each eigenvalue lambda, form [lambda*I - A, B] and compute its rank.
 * System controllable iff all these augmented matrices have full row rank n. */
ctrl_result_t ctrl_pbh_rank_test(const ctrl_system_t *sys,
                                  ctrl_pbh_result_t *result);

/* L4: PBH test at a specific complex frequency s = lambda_real + j*lambda_imag.
 * Forms the n x (n+m) matrix [sI - A, B] and computes rank deficiency. */
ctrl_result_t ctrl_pbh_test_at_eigenvalue(const ctrl_system_t *sys,
                                           double lambda_real,
                                           double lambda_imag,
                                           int *rank_deficiency);

/* L5: Compute rank of complex matrix [Re(M); Im(M)] via real SVD.
 * For complex matrix Z = X + jY, rank(Z) = rank([X, -Y; Y, X]). */
int ctrl_complex_rank(const double *real_part, const double *imag_part,
                       int rows, int cols, double tol);

/* L5: Compute left eigenvectors of a matrix.
 * Left eigenvectors v satisfy v^T A = lambda v^T,
 * i.e., v is a right eigenvector of A^T. */
int ctrl_left_eigenvectors(const double *A, int n,
                            double *left_eigvecs_real,
                            double *left_eigvecs_imag);

/* L5: Compute nullspace basis of a matrix via SVD.
 * Returns the dimension of the nullspace. */
int ctrl_nullspace(const double *M, int rows, int cols, double tol,
                    double *nullspace_basis);

/* L5: Compute singular values of a matrix via Golub-Kahan bidiagonalisation.
 * Returns number of converged singular values. */
int ctrl_singular_values(const double *M, int rows, int cols,
                          double *sigma);

#endif /* CTRL_PBH_H */
