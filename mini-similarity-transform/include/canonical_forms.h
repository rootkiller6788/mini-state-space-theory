/**
 * @file canonical_forms.h
 * @brief Canonical Forms via Similarity Transformation
 *
 * L1 — Definitions: Controller canonical form (phase-variable),
 *      observer canonical form, controllable canonical form
 * L2 — Core Concepts: Every controllable system can be transformed
 *      to controller canonical form via similarity transform
 * L4 — Fundamental Laws: Popov-Belevitch-Hautus (PBH) test,
 *      controllability rank condition
 * L5 — Computational Methods: Constructing transformation matrices,
 *      companion matrix forms, canonical decomposition
 *
 * Course alignment:
 *   MIT 6.241 — Canonical forms and state transformations
 *   Stanford ENGR207B — Kalman decomposition, canonical realizations
 *   Berkeley EE221A — Controller/observer canonical forms
 *   Caltech CDS 110 — Canonical realizations
 *   Tsinghua — 能控标准型和能观标准型
 *
 * Text: Kailath §2.4, Chen §4.3-4.5, Brogan §9
 */

#ifndef CANONICAL_FORMS_H
#define CANONICAL_FORMS_H

#include "similarity_transform.h"

/* =========================================================================
 * L1/L2: Canonical Form Types
 * ========================================================================= */

/** Canonical form type enumeration */
typedef enum {
    CANONICAL_CONTROLLER,    /**< Controller (phase-variable) canonical form */
    CANONICAL_OBSERVER,      /**< Observer canonical form */
    CANONICAL_CONTROLLABILITY, /**< Controllability staircase form */
    CANONICAL_OBSERVABILITY,   /**< Observability staircase form */
    CANONICAL_MODAL,         /**< Modal (diagonal/Jordan) canonical form */
    CANONICAL_BALANCED       /**< Balanced realization */
} CanonicalFormType;

/* =========================================================================
 * L1: Canonical Form Result
 * ========================================================================= */

/** Result of a canonical form computation:
 *  transformed system + the transformation matrix itself */
typedef struct {
    SSModel *sys;       /**< System in canonical coordinates */
    Matrix  *T;         /**< Transformation matrix: x_canonical = T x_original */
    Matrix  *T_inv;     /**< Inverse transformation */
    double   cond_T;    /**< Condition number of T (indicates numerical quality) */
} CanonicalResult;

void canonical_result_destroy(CanonicalResult *cr);

/* =========================================================================
 * L2/L5: Controller Canonical Form
 * ========================================================================= */

/** Transform a SISO controllable system to controller canonical form.
 *
 *  Controller canonical form (phase-variable form):
 *    A_c = [0     1     0   ... 0   ]
 *          [0     0     1   ... 0   ]
 *          [...
 *          [-a_0  -a_1  -a_2 ... -a_{n-1}]
 *    B_c = [0  0  ...  0  1]^T
 *  where a_0,...,a_{n-1} are coefficients of the characteristic polynomial
 *  det(sI - A) = s^n + a_{n-1} s^{n-1} + ... + a_1 s + a_0.
 *
 *  Theorem (Chen §4.3): If (A,B) is controllable, there exists a nonsingular
 *  T such that (A_c, B_c) = (TAT^{-1}, TB) is in controller canonical form.
 *
 *  @param sys  Original SISO state-space model (must be controllable)
 *  @return     CanonicalResult with transformed system, or NULL if not SISO or not controllable
 */
CanonicalResult* canonical_controller_form(const SSModel *sys);

/* =========================================================================
 * L2/L5: Observer Canonical Form
 * ========================================================================= */

/** Transform a SISO observable system to observer canonical form.
 *
 *  Observer canonical form:
 *    A_o = A_c^T (transpose of controller canonical A)
 *    C_o = [0  0  ...  0  1]
 *
 *  @param sys  Original SISO state-space model (must be observable)
 *  @return     CanonicalResult with transformed system
 */
CanonicalResult* canonical_observer_form(const SSModel *sys);

/* =========================================================================
 * L4: Staircase Forms (Controllability/Observability)
 * ========================================================================= */

/** Compute the controllability staircase form via orthogonal transformation.
 *
 *  Decomposes the system into controllable and uncontrollable subspaces:
 *    A_tilde = [A_c   A_12]
 *              [0     A_uc]
 *    B_tilde = [B_c]
 *              [0  ]
 *  where (A_c, B_c) is controllable and A_uc corresponds to uncontrollable modes.
 *
 *  Uses controllability matrix rank to determine decomposition.
 *  @return CanonicalResult with staircase-transformed system
 */
CanonicalResult* canonical_controllability_staircase(const SSModel *sys, double tol);

/** Compute the observability staircase form via orthogonal transformation.
 *
 *  Decomposes into observable and unobservable subspaces:
 *    A_tilde = [A_o   0   ]
 *              [A_21  A_uo]
 *    C_tilde = [C_o   0   ]
 *
 *  @return CanonicalResult with staircase-transformed system
 */
CanonicalResult* canonical_observability_staircase(const SSModel *sys, double tol);

/* =========================================================================
 * L4/L5: PBH Tests (Popov-Belevitch-Hautus)
 * ========================================================================= */

/** PBH controllability test: Check that rank([sI-A, B]) = n for all s.
 *  Tested at each eigenvalue of A (PBH eigenvector test).
 *  @return  1 if controllable, 0 otherwise */
int pbh_controllability_test(const SSModel *sys, double tol);

/** PBH observability test: Check that rank([sI-A; C]) = n for all s.
 *  @return  1 if observable, 0 otherwise */
int pbh_observability_test(const SSModel *sys, double tol);

/* =========================================================================
 * L5: Conversion Between Canonical Forms
 * ========================================================================= */

/** Convert from controller to observer canonical form. */
CanonicalResult* canonical_controller_to_observer(const SSModel *sys);

/** Compute the Kalman canonical decomposition into four subsystems:
 *  controllable+observable, controllable+unobservable,
 *  uncontrollable+observable, uncontrollable+unobservable.
 *  @return CanonicalResult with Kalman-decomposed system */
CanonicalResult* canonical_kalman_decomposition(const SSModel *sys, double tol);

/* =========================================================================
 * L5: Companion Matrix Construction
 * ========================================================================= */

/** Build the companion matrix from characteristic polynomial coefficients.
 *  For poly: s^n + c[n-1]*s^{n-1} + ... + c[1]*s + c[0]
 *  The companion matrix A has the bottom row = [-c[0], -c[1], ..., -c[n-1]].
 *  @param coeffs   Coefficient array [c_0, c_1, ..., c_{n-1}]
 *  @param n        System order
 *  @return         n×n companion matrix */
Matrix* companion_matrix_from_poly(const double *coeffs, int n);

/** Extract the characteristic polynomial coefficients from a matrix.
 *  Uses the Faddeev-LeVerrier algorithm. O(n^4).
 *  @param A       Input matrix
 *  @param coeffs  Output array of length n (coeffs[0] = a_0, ..., coeffs[n-1] = a_{n-1})
 *  @return        0 on success, -1 on failure */
int characteristic_polynomial(const Matrix *A, double *coeffs);

#endif /* CANONICAL_FORMS_H */
