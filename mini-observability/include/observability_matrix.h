#ifndef OBSERVABILITY_MATRIX_H
#define OBSERVABILITY_MATRIX_H

/**
 * mini-observability — Observability Matrix Computation
 * ======================================================
 *
 * L1: Observability matrix definition
 * L4: Kalman rank condition for observability
 * L5: Numerical computation with rank detection
 *
 * The observability matrix O ∈ R^{(p·n)×n}:
 *   O = [C^T, (CA)^T, (CA^2)^T, ..., (CA^{n-1})^T]^T
 *
 * Kalman Observability Rank Condition (1960):
 *   The pair (A, C) is observable iff rank(O) = n.
 *
 * Reference: R.E. Kalman, "On the General Theory of Control Systems", 1960
 *            C.T. Chen, "Linear System Theory and Design", 1999
 */

#include "observability_core.h"

/* ================================================================
 * L5: Observability Matrix Construction
 * ================================================================ */

/**
 * Build the observability matrix O for system (A, C).
 * O has dimensions (p*n) × n, stored row-major.
 *
 * Algorithm:
 *   O[0:p-1, :] = C
 *   for k = 1 .. n-1:
 *     O[k*p:(k+1)*p-1, :] = C * A^k
 *
 * @param ss  State-space system
 * @param om  Pre-allocated ObsvMatrix (call obsv_matrix_alloc first)
 * @return    0 on success, -1 on error
 *
 * Complexity: O(p * n^3)
 */
int obsv_matrix_build(const StateSpace *ss, ObsvMatrix *om);

/**
 * Check observability via rank test of the observability matrix.
 *
 * This implements the classical Kalman rank condition:
 *   rank([C; CA; ...; CA^{n-1}]) == n  ⇔  observable
 *
 * @param ss  State-space system
 * @return    1 if observable, 0 if not
 *
 * Theorem (Kalman 1960): (A,C) is observable iff the observability
 * matrix has full column rank n.
 */
int obsv_check_kalman_rank(const StateSpace *ss);

/**
 * Compute the rank of the observability matrix with tolerance.
 * Uses QR with column pivoting for numerical stability.
 *
 * @param ss       State-space system
 * @param rank_out Output: rank of observability matrix
 * @return         0 on success
 */
int obsv_matrix_rank(const StateSpace *ss, int *rank_out);

/**
 * Compute the unobservable subspace via nullspace of O.
 * The unobservable subspace = { x ∈ R^n | O x = 0 }
 *
 * For any initial state x0 in the unobservable subspace,
 * the output y(t) ≡ 0 for zero input.
 *
 * @param ss  State-space system
 * @param om  Pre-allocated, will be filled with nullspace basis
 * @return    dimension of unobservable subspace (0 = fully observable)
 */
int obsv_unobservable_subspace(const StateSpace *ss, ObsvMatrix *om);

/**
 * Compute observability matrix for a specific state subset.
 * O_k = [C; CA; ...; CA^{k-1}], k ≤ n
 *
 * @param ss   State-space system
 * @param k    Number of block rows (k ≤ n)
 * @param O_k  Output matrix, p*k × n (row-major), pre-allocated
 * @return     0 on success
 */
int obsv_matrix_partial(const StateSpace *ss, int k, double *O_k);

/**
 * Compute the observability index: the smallest k such that
 * rank([C; CA; ...; CA^{k-1}]) = n.
 *
 * @param ss        State-space system
 * @param index_out Output: observability index (1 ≤ ν ≤ n)
 * @return          0 on success, -1 if system is unobservable
 */
int obsv_index(const StateSpace *ss, int *index_out);

/* ================================================================
 * L4: Duality with Controllability
 * ================================================================ */

/**
 * Observability-Controllability Duality Theorem:
 *   (A, C) is observable ⇔ (A^T, C^T) is controllable
 *
 * This function verifies the duality by computing both rank conditions.
 *
 * @param ss              State-space system
 * @param obs_rank_out    Rank of observability matrix
 * @param ctr_rank_out    Rank of controllability matrix of (A^T, C^T)
 * @param ranks_match     Output: 1 if ranks match dual expectation
 * @return                0 on success
 */
int obsv_duality_verify(const StateSpace *ss,
                        int *obs_rank_out, int *ctr_rank_out,
                        int *ranks_match);

/**
 * Build the observability matrix using the staircase algorithm.
 * This is numerically more stable than the direct power iteration.
 *
 * Implements the "Van Dooren" staircase form for observability.
 *
 * @param ss        State-space system
 * @param om        Output: observability matrix (row-major)
 * @param stair     Output: staircase indices (size n+1)
 * @return          0 on success
 */
int obsv_staircase(const StateSpace *ss, ObsvMatrix *om, int *stair);

/**
 * Extract the observable subsystem from the observability matrix.
 * Uses QR decomposition of O to find observable subspace coordinates.
 *
 * @param ss           State-space system
 * @param kd           Output: Kalman decomposition with observable part
 * @return             0 on success
 */
int obsv_extract_observable_subspace(const StateSpace *ss, KalmanDecomp *kd);

#endif /* OBSERVABILITY_MATRIX_H */
