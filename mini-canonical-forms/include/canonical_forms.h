
/*
 * MODULE: mini-canonical-forms
 *
 * This module provides a complete implementation of state-space
 * canonical forms, the foundational tool for modern control theory.
 *
 * Knowledge Coverage (L1-L9):
 *   L1 - Definitions: state_space_t, transfer_function_t, matrix_t,
 *        all canonical form enums, Jordan blocks, decomposition structs
 *   L2 - Core Concepts: controllability, observability, similarity
 *        transformation invariance, minimal realization, duality
 *   L3 - Math Structures: companion matrices, Jordan blocks, Kronecker
 *        invariants, controllability/observability indices, Gramians
 *   L4 - Fundamental Laws: Kalman rank condition, PBH test, Kalman
 *        decomposition theorem, similarity invariance theorem,
 *        Lyapunov stability theorem
 *   L5 - Computational Methods: CCF/OCF construction, diagonalization,
 *        Jordan decomposition, balanced realization, Lyapunov equation
 *        solving (Bartels-Stewart), QR eigenvalue algorithm, matrix
 *        exponential (scaling-and-squaring Pade), model reduction
 *   L6 - Canonical Systems: DC motor, inverted pendulum, mass-spring-
 *        damper, RLC circuit (in examples/)
 *   L7 - Applications: pole placement design, observer design, system
 *        identification, bandwidth estimation, frequency response
 *   L8 - Advanced Topics: balanced truncation, eigenvalue sensitivity,
 *        Henrici departure-from-normality measure, model reduction
 *   L9 - Research Frontiers: structural decompositions for CPS,
 *        documented in course-tree.md
 *
 * Supported Canonical Forms:
 *   1. Controllable Canonical Form (CCF) - phase-variable form
 *   2. Observable Canonical Form (OCF) - dual of CCF
 *   3. Diagonal Canonical Form - distinct real eigenvalues
 *   4. Modal Canonical Form - real block-diagonal for complex eigenvalues
 *   5. Jordan Canonical Form - general eigenstructure
 *   6. Controller Canonical Form (MIMO) - Luenberger (1967)
 *   7. Observer Canonical Form (MIMO) - dual controller form
 *   8. Reachability Canonical Form - Wonham (1979)
 *   9. Balanced Realization - Moore (1981), Laub et al. (1987)
 *  10. Kalman Canonical Decomposition - Kalman (1962)
 *
 * School Alignment:
 *   MIT 6.241/6.302, Stanford ENGR207B/210B, Berkeley ME232/EE221A,
 *   Caltech CDS 212/240, ETH 151-0555/0563, Cambridge 3F2/4F2,
 *   Georgia Tech ECE6550/AE6530, Purdue ECE602/ME675, Tsinghua
 */

#ifndef CANONICAL_FORMS_H
#define CANONICAL_FORMS_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ======================================================================
 * L1 — Core Type Definitions
 * ====================================================================== */

/** Opaque handle to a dense double matrix (row-major storage) */
typedef struct matrix_t matrix_t;

/** State-space quadruple {A, B, C, D}.
 *
 *  Continuous-time:  dx/dt = A x + B u
 *                     y     = C x + D u
 *
 *  Discrete-time:    x[k+1] = A x[k] + B u[k]
 *                     y[k]   = C x[k] + D u[k]
 */
typedef struct {
    matrix_t *A;  /* n x n system matrix                    */
    matrix_t *B;  /* n x m input matrix                     */
    matrix_t *C;  /* p x n output matrix                    */
    matrix_t *D;  /* p x m feedthrough matrix (may be NULL) */
    size_t    n;  /* state dimension                        */
    size_t    m;  /* input dimension                        */
    size_t    p;  /* output dimension                       */
} state_space_t;

/** Single-input single-output transfer function:
 *      G(s) = (b0 + b1 s + ... + bm s^m) / (a0 + a1 s + ... + an s^n)
 *  with leading denominator coefficient an = 1 (monic) by convention.
 */
typedef struct {
    double  *num;       /* numerator coefficients   [b0, b1, ..., bm]  */
    double  *den;       /* denominator coefficients [a0, a1, ..., an]  */
    size_t   num_order; /* m — numerator degree                        */
    size_t   den_order; /* n — denominator degree                      */
} transfer_function_t;

/** Canonical form enum */
typedef enum {
    CANONICAL_FORM_CONTROLLABLE  = 0,
    CANONICAL_FORM_OBSERVABLE    = 1,
    CANONICAL_FORM_JORDAN        = 2,
    CANONICAL_FORM_DIAGONAL      = 3,
    CANONICAL_FORM_CONTROLLER    = 4,
    CANONICAL_FORM_OBSERVER      = 5,
    CANONICAL_FORM_REACHABILITY  = 6,
    CANONICAL_FORM_MODAL         = 7,
    CANONICAL_FORM_BALANCED      = 8,
    CANONICAL_FORM_KALMAN_DECOMP = 9,
    CANONICAL_FORM_NONE          = 10
} canonical_form_type_t;

/** Companion matrix orientation */
typedef enum {
    COMPANION_RIGHT  = 0,
    COMPANION_LEFT   = 1,
    COMPANION_TOP    = 2,
    COMPANION_BOTTOM = 3
} companion_orientation_t;

/** Single Jordan block for eigenvalue lambda */
typedef struct {
    double  lambda;
    double  lambda_imag;
    size_t  block_size;
} jordan_block_t;

/** Full Jordan decomposition */
typedef struct {
    jordan_block_t *blocks;
    size_t          num_blocks;
    size_t          total_dim;
    matrix_t       *T;
} jordan_decomposition_t;

/** Controllability test result */
typedef struct {
    bool     is_controllable;
    size_t   rank;
    matrix_t *ctrl_matrix;
} controllability_result_t;

/** Observability test result */
typedef struct {
    bool     is_observable;
    size_t   rank;
    matrix_t *obs_matrix;
} observability_result_t;

/** Kalman canonical decomposition sub-block dimensions */
typedef struct {
    size_t n_co;
    size_t n_co_;
    size_t n_c_o;
    size_t n_c_o_;
    matrix_t *T;
} kalman_decomposition_t;

/* ======================================================================
 * L2 — Core Concept: Matrix Operations
 * ====================================================================== */

matrix_t *matrix_alloc(size_t nrows, size_t ncols);
void matrix_free(matrix_t *m);
double matrix_get(const matrix_t *m, size_t row, size_t col);
void matrix_set(matrix_t *m, size_t row, size_t col, double value);
size_t matrix_rows(const matrix_t *m);
size_t matrix_cols(const matrix_t *m);
matrix_t *matrix_copy(const matrix_t *m);
matrix_t *matrix_add(const matrix_t *A, const matrix_t *B);
matrix_t *matrix_sub(const matrix_t *A, const matrix_t *B);
matrix_t *matrix_mul(const matrix_t *A, const matrix_t *B);
int matrix_scale(matrix_t *A, double alpha);
matrix_t *matrix_transpose(const matrix_t *A);
matrix_t *matrix_identity(size_t n);
void matrix_fill(matrix_t *m, double value);
matrix_t *matrix_get_column(const matrix_t *m, size_t j);
int matrix_set_column(matrix_t *m, size_t j, const matrix_t *v);
matrix_t *matrix_submatrix(const matrix_t *m, size_t r0, size_t r1, size_t c0, size_t c1);

/** Solve Ax = b via Gaussian elimination with partial pivoting. O(n^3). */
matrix_t *matrix_solve(const matrix_t *A, const matrix_t *b);

/** Compute determinant via LU decomposition. O(n^3). */
double matrix_det(const matrix_t *A);

/** Compute rank via Gaussian elimination with tolerance. O(n^3). */
size_t matrix_rank(const matrix_t *m, double tolerance);

/** Matrix exponential e^{At} via scaling-and-squaring Pade. O(n^3 log). */
matrix_t *matrix_expm(const matrix_t *A, double t);

/** Characteristic polynomial coefficients via Faddeev-LeVerrier.
 *  Returns n+1 doubles [c0, c1, ..., c_{n-1}, 1.0]. Caller frees. */
double *matrix_charpoly(const matrix_t *A, size_t *coeff_count);

/** Eigenvalues via QR algorithm (Francis, 1961). real/imag pre-allocated. */
int matrix_eigenvalues(const matrix_t *A, double *real, double *imag, size_t max_iter);

/** Compute matrix inverse via LU decomposition. Returns NULL if singular. */
matrix_t *matrix_inverse(const matrix_t *A);

/** Frobenius norm sqrt(sum a_ij^2). */
double matrix_norm_fro(const matrix_t *A);

/** Check whether matrix is upper-triangular. */
bool matrix_is_upper_triangular(const matrix_t *A);

/** QR decomposition: A = Q R (Q orthogonal, R upper-triangular).
 *  Q and R are newly allocated. Returns 0 on success. */
int matrix_qr_decompose(const matrix_t *A, matrix_t **Q, matrix_t **R);

/** Compute Schur decomposition A = U T U^T via QR iteration.
 *  T is quasi-upper-triangular (real Schur form). O(n^3). */
int matrix_schur_decompose(const matrix_t *A, matrix_t **U, matrix_t **T);

/** Check definiteness: +1 pos-def, -1 neg-def, 0 indefinite, 2 semi-def. */
int matrix_definiteness(const matrix_t *A);

/* ======================================================================
 * L3 — State-Space Object Lifecycle
 * ====================================================================== */

state_space_t *ss_alloc(size_t n, size_t m, size_t p);
void ss_free(state_space_t *ss);
state_space_t *ss_copy(const state_space_t *ss);

/* ======================================================================
 * L4 — Fundamental Laws: Similarity Transformation
 *
 * Theorem (Similarity invariance): Let T in GL(n,R) be invertible.
 * The system (A,B,C,D) is algebraically equivalent to
 *     A_tilde = T^{-1} A T,  B_tilde = T^{-1} B,  C_tilde = C T
 * under the change of coordinates x_tilde = T^{-1} x.
 * The transfer function G(s) = C(sI-A)^{-1}B + D is invariant.
 * ====================================================================== */

state_space_t *ss_similarity_transform(const state_space_t *ss, const matrix_t *T);

/* ======================================================================
 * L5 — Construction of Canonical Forms
 *
 * Theorem (CCF existence - SISO): If (A,B) controllable and B is single
 * column, there exists a unique similarity transform to CCF with
 * companion matrix in bottom rows.
 *
 * Theorem (OCF existence - SISO): If (A,C) observable and C is single
 * row, dual construction yields OCF.
 *
 * Theorem (Jordan): Every matrix A in R^{n x n} is similar to a Jordan
 * canonical form over C, or a real Jordan canonical form over R.
 * ====================================================================== */

/** Controllable Canonical Form (SISO).
 *  Produces A_tilde with companion bottom row, B_tilde = [0,...,0,1]^T.
 *  Returns NULL if uncontrollable. O(n^3).
 *  Ref: Kailath Ch.2.4, Chen Ch.4.4, Ogata Ch.10.4 */
state_space_t *ss_to_controllable_canonical(const state_space_t *ss, matrix_t **T_out);

/** Observable Canonical Form (SISO).
 *  Produces A_tilde with companion right column, C_tilde = [0,...,0,1].
 *  Returns NULL if unobservable. O(n^3).
 *  Ref: Kailath Ch.2.4.3, Ogata Ch.10.5 */
state_space_t *ss_to_observable_canonical(const state_space_t *ss, matrix_t **T_out);

/** Diagonal Canonical Form (distinct eigenvalues).
 *  T^{-1} A T = diag(lambda_1, ..., lambda_n).
 *  Ref: Chen Ch.3.8, Ogata Ch.10.3 */
state_space_t *ss_to_diagonal_canonical(const state_space_t *ss, matrix_t **T_out);

/** Modal Canonical Form (real block-diagonal for complex eigenvalues).
 *  Each complex pair sigma +/- j omega becomes 2x2 block [sigma, omega; -omega, sigma].
 *  Ref: Kailath Ch.2.4.4 */
state_space_t *ss_to_modal_canonical(const state_space_t *ss, matrix_t **T_out);

/** Jordan Canonical Form decomposition.
 *  Ref: Golub & Van Loan Ch.7.6; Kailath Ch.2.4 */
jordan_decomposition_t *ss_jordan_decomposition(const state_space_t *ss);
void jordan_decomposition_free(jordan_decomposition_t *jd);

/** Controller Canonical Form - MIMO (Luenberger, 1967).
 *  Uses controllability indices mu_1,...,mu_m (Kronecker invariants).
 *  Ref: Luenberger, IEEE TAC 1967; Chen Ch.5.4 */
state_space_t *ss_to_controller_canonical(const state_space_t *ss, matrix_t **T_out,
                                          size_t *controllability_indices);

/** Observer Canonical Form - MIMO (dual of controller form).
 *  Uses observability indices nu_1,...,nu_p.
 *  Ref: Chen Ch.5.5 */
state_space_t *ss_to_observer_canonical(const state_space_t *ss, matrix_t **T_out,
                                        size_t *observability_indices);

/** Reachability Canonical Form (Wonham, 1979).
 *  Block-companion decomposition of reachable subspace.
 *  Ref: Wonham, "Linear Multivariable Control" Ch.1.3 */
state_space_t *ss_to_reachability_canonical(const state_space_t *ss, matrix_t **T_out);

/** Balanced Realization via square-root method (Laub et al., 1987).
 *  Wc = Wo = diag(sigma_1,...,sigma_n) with Hankel singular values.
 *  Ref: Laub et al., IEEE TAC 1987; Moore, IEEE TAC 1981 */
state_space_t *ss_to_balanced_realization(const state_space_t *ss, matrix_t **T_out,
                                          double *hankel_singular_values);

/* ======================================================================
 * L5 — Transfer Function <-> State-Space Realization
 * ====================================================================== */

/** CCF realization from transfer function. O(n^2). Ref: Chen Ch.4.3 */
state_space_t *tf_to_controllable_canonical(const transfer_function_t *tf);

/** OCF realization from transfer function. O(n^2). Ref: Chen Ch.4.3 */
state_space_t *tf_to_observable_canonical(const transfer_function_t *tf);

/** Diagonal canonical realization (partial fraction, distinct poles).
 *  O(n^3). Ref: Chen Ch.4.3.2 */
state_space_t *tf_to_diagonal_canonical(const transfer_function_t *tf);

/** Jordan canonical realization (partial fraction, repeated poles).
 *  O(n^3). Ref: Chen Ch.4.3.3 */
state_space_t *tf_to_jordan_canonical(const transfer_function_t *tf);

/* ======================================================================
 * L5 — Controllability and Observability Analysis
 * ====================================================================== */

/** Controllability matrix C = [B, AB, A^2 B, ..., A^{n-1} B].
 *  Size: n x (n*m). O(n^2 m). */
matrix_t *controllability_matrix(const state_space_t *ss);

/** Test controllability (Kalman rank condition, 1960). */
controllability_result_t *ss_test_controllability(const state_space_t *ss);
void controllability_result_free(controllability_result_t *cr);

/** Observability matrix O = [C; CA; CA^2; ...; CA^{n-1}].
 *  Size: (n*p) x n. O(n^2 p). */
matrix_t *observability_matrix(const state_space_t *ss);

/** Test observability (dual Kalman rank condition, 1960). */
observability_result_t *ss_test_observability(const state_space_t *ss);
void observability_result_free(observability_result_t *or_);

/** Popov-Belevitch-Hautus (PBH) test for controllability.
 *  rank([lambda*I - A, B]) = n for all eigenvalues lambda.
 *  Ref: Kailath Ch.2.4.1 */
bool ss_pbh_controllable(const state_space_t *ss);

/** PBH test for observability.
 *  rank([lambda*I - A; C]) = n for all eigenvalues lambda. */
bool ss_pbh_observable(const state_space_t *ss);

/** Compute the controllable subspace basis (image of C).
 *  Returns matrix whose columns span the controllable subspace. */
matrix_t *ss_controllable_subspace(const state_space_t *ss);

/** Compute the unobservable subspace basis (kernel of O). */
matrix_t *ss_unobservable_subspace(const state_space_t *ss);

/* ======================================================================
 * L4 — Kalman Canonical Decomposition
 *
 * Theorem (Kalman, 1962): Every LTI system can be decomposed into
 * four subsystems: controllable+observable, controllable+unobservable,
 * uncontrollable+observable, uncontrollable+unobservable.
 * Ref: Kalman, Proc. NAS, 1962; Chen Ch.5.2
 * ====================================================================== */

kalman_decomposition_t *ss_kalman_decomposition(const state_space_t *ss);
void kalman_decomposition_free(kalman_decomposition_t *kd);
state_space_t *kalman_extract_minimal(const kalman_decomposition_t *kd,
                                      const state_space_t *transformed_ss);

/** Structural decomposition: compute the reachable subspace
 *  and decompose the system accordingly. */
state_space_t *ss_structural_decomposition(const state_space_t *ss);

/* ======================================================================
 * L5 — Transfer Function Utilities
 * ====================================================================== */

transfer_function_t *tf_alloc(size_t num_order, size_t den_order);
void tf_free(transfer_function_t *tf);
void tf_evaluate(const transfer_function_t *tf, double sigma, double omega,
                 double *real_out, double *imag_out);
int tf_poles(const transfer_function_t *tf, double *real, double *imag);
int tf_zeros(const transfer_function_t *tf, double *real, double *imag);
transfer_function_t *ss_to_transfer_function(const state_space_t *ss);

/** Compute the DC gain: G(0) = -C A^{-1} B + D (requires A invertible). */
double ss_dc_gain(const state_space_t *ss);

/** Compute the impulse response energy via the observability Gramian. */
double ss_h2_norm(const state_space_t *ss);

/** Compute the H-infinity norm via bisection on the Hamiltonian matrix.
 *  O(n^3 log(1/eps)). Ref: Zhou, Doyle, Glover Ch.4 */
double ss_hinf_norm(const state_space_t *ss, double tolerance);

/** Discrete-time equivalent via zero-order hold (sampling period T).
 *  A_d = exp(A T), B_d = integral_0^T exp(A tau) dtau * B. O(n^3). */
state_space_t *ss_c2d_zoh(const state_space_t *ss, double T);

/** Discrete-time equivalent via Tustin (bilinear) transform.
 *  O(n^3). */
state_space_t *ss_c2d_tustin(const state_space_t *ss, double T);

/** Compute the step response at time t: y(t) = C e^{At} x0 + ... */
void ss_step_response(const state_space_t *ss, double t, double *y, size_t n_points);

/* ======================================================================
 * L6 — Gramians and Lyapunov Equations
 * ====================================================================== */

/** Solve continuous Lyapunov A X + X A^T + Q = 0 (Bartels-Stewart).
 *  Ref: Bartels & Stewart, CACM 1972 */
matrix_t *lyapunov_solve_ct(const matrix_t *A, const matrix_t *Q);

/** Solve discrete Lyapunov A X A^T - X + Q = 0. */
matrix_t *lyapunov_solve_dt(const matrix_t *A, const matrix_t *Q);

matrix_t *controllability_gramian(const state_space_t *ss);
matrix_t *observability_gramian(const state_space_t *ss);

/** Controllability Gramian for discrete-time systems. */
matrix_t *controllability_gramian_dt(const state_space_t *ss);

/** Observability Gramian for discrete-time systems. */
matrix_t *observability_gramian_dt(const state_space_t *ss);

/** Compute Hankel singular values (sqrt of eigenvalues of Wc * Wo).
 *  Returns array of n values. Caller frees. */
double *hankel_singular_values(const state_space_t *ss);

/* ======================================================================
 * L5 — System Invariants
 * ====================================================================== */

int ss_controllability_indices(const state_space_t *ss, size_t *indices);
int ss_observability_indices(const state_space_t *ss, size_t *indices);
size_t ss_mcmillan_degree(const state_space_t *ss);
bool ss_is_minimal(const state_space_t *ss);

/** Compute the transmission zeros of a MIMO system via QZ algorithm. */
int ss_transmission_zeros(const state_space_t *ss, double *z_real, double *z_imag);

/** Compute the relative degree (difference between den and num degree). */
size_t ss_relative_degree(const state_space_t *ss);

/* ======================================================================
 * L5 — Printing and Diagnostics
 * ====================================================================== */

void matrix_print(const matrix_t *m, const char *name);
void ss_print(const state_space_t *ss, const char *name);
void tf_print(const transfer_function_t *tf, const char *name);
void jordan_decomposition_print(const jordan_decomposition_t *jd);

#ifdef __cplusplus
}
#endif

/* ---- L6/L7 Utility Functions ---- */
bool ss_is_stable_ct(const state_space_t *ss);
bool ss_is_stable_dt(const state_space_t *ss);
double ss_min_damping_ratio(const state_space_t *ss);
double ss_max_natural_frequency(const state_space_t *ss);
double ss_bandwidth(const state_space_t *ss, size_t n_points);
double ss_controllability_condition(const state_space_t *ss);
double ss_observability_condition(const state_space_t *ss);
int ss_poles(const state_space_t *ss, double *pole_r, double *pole_i);
double ss_eigenvalue_sensitivity(const state_space_t *ss);
state_space_t *ss_balanced_truncation(const state_space_t *ss, size_t r);
void ss_frequency_response(const state_space_t *ss, double omega, double *mag, double *phase);
void ss_diagnose(const state_space_t *ss);

#endif /* CANONICAL_FORMS_H */
/* End of canonical_forms.h — mini-canonical-forms module */
