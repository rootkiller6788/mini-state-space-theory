/**
 * @file minimal_realization.h
 * @brief Minimal State-Space Realization Theory — Core Definitions and API
 *
 * Defines the fundamental data structures and algorithms for
 * state-space realization from transfer functions and Markov parameters.
 *
 * A realization {A, B, C, D} is *minimal* iff it is both controllable
 * and observable. The McMillan degree is the minimum state dimension.
 *
 * Key theorems:
 * - Kalman's Realization Theorem (1963): A state-space system is minimal
 *   iff it is both controllable and observable.
 * - Ho-Kalman Algorithm (1966): Construct a minimal realization from
 *   the Hankel matrix of Markov parameters.
 * - Gilbert's Realization (1963): Diagonal-form realization from partial
 *   fraction expansion.
 *
 * References:
 *   Kailath, "Linear Systems", 1980
 *   Antsaklis & Michel, "A Linear Systems Primer", 2007
 *   Chen, "Linear System Theory and Design", 4th Ed, 2012
 *
 * Course mapping:
 *   MIT 6.241 — Dynamic Systems & Control
 *   Stanford ENGR207B — Linear Control Systems
 *   Berkeley ME232 — Advanced Control Systems
 *   Cambridge 3F2 — Systems and Control
 *
 * @knowledge L1: State-space system, transfer function, McMillan degree
 * @knowledge L2: Minimality = controllability + observability
 */

#ifndef MINI_MINIMAL_REALIZATION_H
#define MINI_MINIMAL_REALIZATION_H

#include "matrix_ops.h"
#include <stddef.h>

/*──────────────────────────────────────────────────────────────────────
 * L1 Definitions — Core Data Types
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief State-space system: ẋ = A x + B u,  y = C x + D u
 *
 * Definition 3.1 (Kailath): A finite-dimensional linear time-invariant
 * system is completely characterized by the quadruple {A, B, C, D}.
 *
 *   A ∈ R^{n×n} — state (system) matrix
 *   B ∈ R^{n×m} — input matrix
 *   C ∈ R^{p×n} — output matrix
 *   D ∈ R^{p×m} — feedthrough (direct transmission) matrix
 *   n          — state dimension (order)
 *   m          — number of inputs
 *   p          — number of outputs
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    Matrix *D;
    size_t  n;  /**< state dimension (order) */
    size_t  m;  /**< number of inputs */
    size_t  p;  /**< number of outputs */
} SSSystem;

/**
 * @brief SISO transfer function: G(s) = num(s) / den(s)
 *
 * num(s) = b_0 s^q + b_1 s^{q-1} + ... + b_q
 * den(s) = s^n + a_1 s^{n-1} + ... + a_n  (monic)
 *
 * The transfer function is *proper* if q ≤ n.
 * It is *strictly proper* if q < n (D = 0).
 */
typedef struct {
    double *num;       /**< numerator coefficients, length = num_len */
    double *den;       /**< denominator coefficients (monic), length = den_len */
    size_t  num_len;   /**< degree of numerator + 1 */
    size_t  den_len;   /**< degree of denominator + 1 (= n + 1) */
} TransferFunction;

/**
 * @brief Markov parameters h_k = C A^{k-1} B, k = 1, 2, ...
 *
 * Definition 6.3.1 (Kailath): The sequence {h_k}_{k=1}^∞
 * uniquely determines the impulse response of the system.
 *
 * For MIMO systems, each h_k is a p×m matrix.
 */
typedef struct {
    double *params;      /**< flattened sequence h_1, h_2, ..., h_N */
    size_t  num_params;  /**< number of Markov parameters */
    size_t  m;           /**< input dimension */
    size_t  p;           /**< output dimension */
} MarkovSequence;

/**
 * @brief Result of a minimal realization computation.
 */
typedef struct {
    SSSystem *system;       /**< the minimal realization */
    size_t    order;        /**< McMillan degree */
    int       is_minimal;   /**< 1 if controllable AND observable */
    double    *gram_svd;    /**< singular values for order selection */
} RealizationResult;

/*──────────────────────────────────────────────────────────────────────
 * L2 Core Concepts — System Properties
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Check if a state-space system is controllable.
 *
 * Theorem 5.2 (Kalman 1960): System is controllable iff
 * rank([B, AB, A²B, ..., A^{n-1}B]) = n.
 *
 * Complexity: O(n³·m)
 */
int ss_is_controllable(const SSSystem *sys, double tol);

/**
 * @brief Check if a state-space system is observable.
 *
 * Theorem 5.3 (Kalman 1960): System is observable iff
 * rank([C^T, A^T C^T, (A^T)² C^T, ..., (A^T)^{n-1} C^T]) = n.
 *
 * Complexity: O(n³·p)
 */
int ss_is_observable(const SSSystem *sys, double tol);

/**
 * @brief Check if a realization is minimal.
 *
 * Theorem (Kalman 1963): A realization is minimal iff it is
 * both controllable AND observable.
 */
int ss_is_minimal(const SSSystem *sys, double tol);

/**
 * @brief Compute the McMillan degree of a transfer function.
 *
 * The McMillan degree is the minimum state dimension among
 * all realizations of G(s).
 *
 * For SISO systems with no pole-zero cancellations:
 *   McMillan degree = degree of denominator.
 */
size_t tf_mcmillan_degree(const TransferFunction *tf, double tol);

/**
 * @brief Check for pole-zero cancellations in a transfer function.
 *
 * Returns the number of cancellations (0 = irreducible).
 * Complexity: O(d²) where d = max(deg(num), deg(den))
 */
size_t tf_pole_zero_cancellations(const TransferFunction *tf, double tol);

/*──────────────────────────────────────────────────────────────────────
 * L4 Fundamental Laws — Realization Constructions
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Convert SISO transfer function to state-space (controllable
 *        canonical form).
 *
 * Given G(s) = (b_0 s^{n-1} + ... + b_{n-1}) / (s^n + a_1 s^{n-1} + ... + a_n),
 * produces the controllable canonical form:
 *
 * A = [ -a_1  -a_2  ...  -a_n    ]    B = [ 1 ]
 *     [   1     0   ...    0     ]        [ 0 ]
 *     [   0     1   ...    0     ]        [ . ]
 *     [   .     .   ...    .     ]        [ 0 ]
 *     [   0     0   ...    0     ]
 *
 * C = [b_0  b_1  ...  b_{n-1}],    D = [0] (strictly proper)
 *
 * Theorem 4.3.1 (Chen): The controllable canonical form is always
 * controllable. It is observable iff num(s) and den(s) are coprime.
 *
 * Complexity: O(n²)
 */
SSSystem* tf2ss_controllable_canonical(const TransferFunction *tf);

/**
 * @brief Convert SISO transfer function to state-space (observable
 *        canonical form).
 *
 * Theorem 4.3.2 (Chen): The observable canonical form is always
 * observable. It is controllable iff num(s) and den(s) are coprime.
 *
 * Complexity: O(n²)
 */
SSSystem* tf2ss_observable_canonical(const TransferFunction *tf);

/**
 * @brief Convert SISO state-space to transfer function.
 *
 * G(s) = C (sI - A)^{-1} B + D
 *
 * Uses the Leverrier-Faddeev algorithm for computing
 * (sI - A)^{-1} = adj(sI - A) / det(sI - A).
 *
 * Theorem (Leverrier-Faddeev): The characteristic polynomial
 * and adjugate matrix can be computed simultaneously in O(n⁴).
 *
 * Complexity: O(n⁴)
 */
TransferFunction* ss2tf(const SSSystem *sys);

/**
 * @brief Compute a minimal realization from a transfer function.
 *
 * Algorithm:
 * 1. Find pole-zero cancellations and cancel them
 * 2. Build controllable canonical form from reduced TF
 * 3. Verify observability (which confirms minimality)
 *
 * Theorem (Kalman 1963): Canceling all pole-zero pairs
 * yields the minimal realization.
 *
 * Complexity: O(n⁴)
 */
RealizationResult* tf_minimal_realization(const TransferFunction *tf, double tol);

/**
 * @brief Ho-Kalman algorithm: construct minimal realization from
 *        Markov parameters via Hankel matrix factorization.
 *
 * Algorithm (Ho & Kalman, 1966):
 * 1. Form Hankel matrix H from Markov parameters {h_1, h_2, ...}
 * 2. Compute SVD: H = U Σ V^T
 * 3. Estimate order n from singular value decay
 * 4. Extract A, B, C: B from first block column of Σ^{1/2}V^T,
 *    C from first block row of U Σ^{1/2},
 *    A from shifted Hankel structure.
 *
 * Complexity: O(p·N·m·N) for Hankel, O(N³) for SVD
 */
RealizationResult* ho_kalman_realization(const MarkovSequence *ms,
                                          size_t block_rows,
                                          size_t block_cols,
                                          double tol);

/**
 @brief Construct a minimal realization using Gilbert's diagonal form.
 *
 * For a transfer function with distinct poles λ_i and residues r_i:
 *   G(s) = Σ r_i / (s - λ_i)
 *
 * A = diag(λ_1, ..., λ_n)
 * B = [1, 1, ..., 1]^T
 * C = [r_1, r_2, ..., r_n]
 *
 * This realization is minimal if all residues are nonzero.
 *
 * Complexity: O(n²)
 */
SSSystem* gilbert_diagonal_realization(const double *poles,
                                        const double *residues,
                                        size_t n);

/**
 * @brief Construct a realization from the system's Hankel singular
 *        value decomposition (balanced realization approach).
 *
 * Theorem (Moore 1981): A balanced realization has equal and
 * diagonal controllability and observability Gramians.
 *
 * This function builds a realization whose order is determined
 * by Hankel singular value thresholding.
 *
 * Complexity: O(n³)
 */
RealizationResult* balanced_minimal_realization(const SSSystem *sys,
                                                  double hsv_threshold);

/*──────────────────────────────────────────────────────────────────────
 * System Comparison and Equivalence
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute the impulse response of a state-space system
 *        at time points t = 0, dt, 2dt, ..., (num_samples-1)*dt.
 *
 * h(t) = C e^{At} B (for t>0) with h(0+) = D (in continuous time).
 *
 * Complexity: O(num_samples · n³)
 */
double* ss_impulse_response(const SSSystem *sys, double dt,
                            size_t num_samples);

/**
 * @brief Check if two realizations are equivalent (same transfer function).
 *
 * Two realizations {A₁,B₁,C₁,D₁} and {A₂,B₂,C₂,D₂} are equivalent
 * if their Markov parameters match up to order n₁+n₂.
 *
 * Complexity: O((n₁+n₂)·max(n₁³,n₂³))
 */
int ss_are_equivalent(const SSSystem *sys1, const SSSystem *sys2, double tol);

/**
 * @brief Find a similarity transformation T such that
 *        A₂ = T A₁ T^{-1}, B₂ = T B₁, C₂ = C₁ T^{-1}
 *        if the two systems are equivalent.
 *
 * Theorem (Kailath §6.4): Two minimal realizations are
 * equivalent iff there exists a nonsingular T relating them.
 *
 * Complexity: O(n⁴)
 */
Matrix* ss_similarity_transform(const SSSystem *sys1,
                                 const SSSystem *sys2,
                                 double tol);

/*──────────────────────────────────────────────────────────────────────
 * Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Allocate a new state-space system from given matrices.
 * Takes ownership of A, B, C, D (freed by ss_free).
 */
SSSystem* ss_alloc(Matrix *A, Matrix *B, Matrix *C, Matrix *D);

/**
 * @brief Deep copy a state-space system.
 */
SSSystem* ss_copy(const SSSystem *sys);

/**
 * @brief Free a state-space system and all owned matrices.
 */
void ss_free(SSSystem *sys);

/**
 * @brief Free a transfer function.
 */
void tf_free(TransferFunction *tf);

/**
 * @brief Free a Markov sequence.
 */
void ms_free(MarkovSequence *ms);

/**
 * @brief Free realization result.
 */
void realization_result_free(RealizationResult *rr);

/**
 * @brief Print state-space system matrices.
 */
void ss_print(const SSSystem *sys, const char *name);

/**
 * @brief Print transfer function in rational form.
 */
void tf_print(const TransferFunction *tf, const char *name);

#endif /* MINI_MINIMAL_REALIZATION_H */
