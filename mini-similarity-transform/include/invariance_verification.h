/**
 * @file invariance_verification.h
 * @brief Verification of Invariance Properties Under Similarity Transform
 *
 * L1 — Definitions: System invariants — quantities unchanged by
 *      similarity transformation x = T z
 * L2 — Core Concepts: Coordinate-independence of physical system
 *      properties (stability, I/O behavior, poles, zeros)
 * L4 — Fundamental Laws: Invariance of eigenvalues, transfer function,
 *      controllability, observability, Markov parameters,
 *      system norms (H2, Hankel, H∞)
 * L5 — Computational Methods: Numerical verification via
 *      comparison of original and transformed systems
 *
 * Course alignment:
 *   MIT 6.241 — Invariant properties of linear systems
 *   Stanford ENGR207B — System equivalence
 *   Berkeley EE221A — Algebraic equivalence of realizations
 *   Caltech CDS 110 — Invariance principles
 *   Cambridge 3F2 — Coordinate-free system theory
 *   Tsinghua — 现代控制理论 (系统不变量)
 *
 * Text: Kailath §2.4, Chen §3.4, Antsaklis §3.5
 */

#ifndef INVARIANCE_VERIFICATION_H
#define INVARIANCE_VERIFICATION_H

#include "similarity_transform.h"

/* =========================================================================
 * L2/L4: Invariance Verification Functions
 * ========================================================================= */

/** Verify that eigenvalues are preserved.
 *  Theorem: det(sI - A) = det(sI - TAT^{-1}) for any nonsingular T.
 *  @return Maximum absolute difference between eigenvalues */
double verify_eigenvalue_invariance(const SSModel *orig, const SSModel *transformed,
                                     int max_iter, double tol);

/** Verify transfer function invariance at sample frequencies.
 *  G(s) = C(sI-A)^{-1}B + D should equal C~(sI-A~)^{-1}B~ + D~ for all s.
 *  Evaluates at K logarithmically spaced frequencies and returns
 *  the maximum element-wise difference.
 *  @return Maximum |G_{ij}(s_k) - G~_{ij}(s_k)| */
double verify_transfer_function_at_frequencies(const SSModel *orig,
                                                const SSModel *transformed,
                                                const double *freqs, int K);

/** Verify Markov parameter invariance.
 *  h_k = C A^{k-1} B (discrete-time Markov parameters) are invariant.
 *  @return Maximum element-wise difference at any k */
double verify_markov_invariance(const SSModel *orig, const SSModel *transformed,
                                 int K);

/** Verify controllability matrix rank invariance.
 *  Theorem: rank[Ctrb] is invariant under similarity transform.
 *  Compares the rank of controllability matrices.
 *  @return 1 if ranks match (within tolerance), 0 otherwise */
int verify_controllability_rank(const SSModel *orig, const SSModel *transformed,
                                 double tol);

/** Verify observability matrix rank invariance.
 *  @return 1 if ranks match, 0 otherwise */
int verify_observability_rank(const SSModel *orig, const SSModel *transformed,
                               double tol);

/** Verify that characteristic polynomial coefficients are invariant.
 *  The characteristic polynomial det(sI - A) = s^n + a_{n-1}s^{n-1} + ... + a_0
 *  is invariant under similarity transformation.
 *  @return Maximum absolute difference between coefficients */
double verify_characteristic_polynomial(const SSModel *orig,
                                         const SSModel *transformed);

/* =========================================================================
 * L4: Invariance of System Norms
 * ========================================================================= */

/** Verify H2 norm invariance.
 *  The H2 norm ||G||_2 = sqrt(trace(C W_c C^T)) is invariant.
 *  @return Relative difference | ||G||_2 - ||G~||_2 | / ||G||_2 */
double verify_h2_norm(const SSModel *orig, const SSModel *transformed);

/** Compute the H2 norm of a stable system.
 *  ||G||_2 = sqrt(trace(C W_c C^T)) where W_c solves A W_c + W_c A^T + B B^T = 0.
 *  Also equals sqrt(trace(B^T W_o B)) where W_o solves A^T W_o + W_o A + C^T C = 0. */
double compute_h2_norm(const SSModel *sys);

/* =========================================================================
 * L4: Invariance of Transmission Zeros
 * ========================================================================= */

/** Verify transmission zeros are invariant.
 *  Transmission zeros are values s where the Rosenbrock system matrix
 *  [sI-A  -B;  C   D] loses rank.
 *  For SISO systems with D=0, zeros are roots of C·adj(sI-A)·B = 0.
 *  @return Maximum difference in zero locations */
double verify_transmission_zeros(const SSModel *orig, const SSModel *transformed,
                                  double tol);

/* =========================================================================
 * L5: Comprehensive Invariance Report
 * ========================================================================= */

/** Run all invariance tests and print a report.
 *  Each test either PASSES (difference < tolerance) or FAILS.
 *  @param sys          Original system
 *  @param T            Transformation matrix to test
 *  @param report_tol   Tolerance for passing individual tests
 *  @return             Number of failed tests (0 = all passed) */
int run_full_invariance_report(const SSModel *sys, const Matrix *T,
                                double report_tol);

#endif /* INVARIANCE_VERIFICATION_H */
