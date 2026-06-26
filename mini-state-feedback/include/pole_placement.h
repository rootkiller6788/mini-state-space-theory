/**
 * @file pole_placement.h
 * @brief Pole Placement by State Feedback (Eigenvalue Assignment)
 *
 * Knowledge Coverage:
 *   L1 — Pole placement problem: given (A,B) controllable and
 *        desired poles {λ₁,...,λₙ}, find K such that
 *        σ(A-BK) = {λ₁,...,λₙ}
 *   L2 — Separation of design: choose poles → compute gain,
 *        independently of observer design (separation principle)
 *   L3 — Controllability canonical form, controllability matrix,
 *        characteristic polynomial arithmetic
 *   L4 — Ackermann's Formula (1972): K = eₙᵀ · C⁻¹ · p(A)
 *        where C is controllability matrix, p(λ) is desired
 *        characteristic polynomial
 *   L5 — Bass-Gura formula, numerical conditioning analysis,
 *        robust pole placement using Schur decomposition
 *
 * Course Alignment:
 *   MIT 6.302 — Pole placement for state feedback (Lec 18-19)
 *   Stanford ENGR 207B — Eigenvalue assignment
 *   Caltech CDS 110 — State-space design
 *   Cambridge 3F2 — Pole placement methods
 */

#ifndef POLE_PLACEMENT_H
#define POLE_PLACEMENT_H

#include "state_feedback.h"

/* ================================================================
 * L1: Desired Pole Specifications
 * ================================================================ */

/**
 * @brief Desired pole specification
 *
 * Poles can be specified as:
 *   - Explicit complex pairs: λ = σ ± jω
 *   - From 2nd-order specs: ωₙ (natural freq), ζ (damping ratio)
 *   - From time-domain specs: t_s (settling time), M_p (overshoot)
 */
typedef struct {
    double *poles_real;   /* n real parts */
    double *poles_imag;   /* n imaginary parts (zero for real poles) */
    int n;                /* number of poles (must equal system order) */
} desired_poles_t;

/**
 * @brief Create desired pole specification from 2nd-order dominant pair
 *
 * For systems with n states, specifies dominant 2nd-order poles:
 *   s = -ζωₙ ± jωₙ√(1-ζ²)
 *
 * Remaining (n-2) poles placed 5-10x further left on real axis.
 *
 * @param wn natural frequency (rad/s)
 * @param zeta damping ratio
 * @param n total number of states
 * @param factor how far left the non-dominant poles go (5-10 typical)
 * @return allocated desired_poles_t
 */
desired_poles_t *desired_poles_from_second_order(double wn, double zeta,
                                                  int n, double factor);

/**
 * @brief Create desired poles from explicit list
 */
desired_poles_t *desired_poles_from_list(const double *reals,
                                          const double *imags, int n);

/**
 * @brief Create desired poles from time-domain specs
 * @param ts settling time (2% criterion: ts ≈ 4/(ζωₙ))
 * @param Mp percent overshoot (Mp = 100·exp(-πζ/√(1-ζ²)))
 * @param n total system order
 */
desired_poles_t *desired_poles_from_time_specs(double ts, double Mp,
                                                int n);

/**
 * @brief Free desired poles structure
 */
void desired_poles_free(desired_poles_t *dp);

/**
 * @brief Print desired pole locations
 */
void desired_poles_print(const desired_poles_t *dp);

/* ================================================================
 * L4: Pole Placement Algorithms
 * ================================================================ */

/**
 * @brief Ackermann's Formula (SISO pole placement)
 *
 * K = eₙᵀ · C(A,B)⁻¹ · p(A)
 *
 * where:
 *   C(A,B) = [B AB A²B ... A^(n-1)B] (controllability matrix)
 *   p(λ) = ∏ᵢ₌₁ⁿ (λ - λ_desᵢ) = λⁿ + α₁λⁿ⁻¹ + ... + αₙ
 *   p(A) = Aⁿ + α₁Aⁿ⁻¹ + ... + αₙI
 *   eₙ = [0, 0, ..., 0, 1]ᵀ (last standard basis vector)
 *
 * Theorem (Ackermann, 1972): For controllable (A,b), K is unique.
 * Result: σ(A-bK) = {λ_des₁,...,λ_desₙ}
 *
 * @param A n×n system matrix
 * @param b n×1 input vector (SISO)
 * @param dp desired pole locations
 * @param K output 1×n feedback gain
 * @param n system order
 * @return 0 on success, -1 if uncontrollable
 *
 * Complexity: O(n³)
 */
int ackermann_siso(const double *A, const double *b,
                   const desired_poles_t *dp,
                   double *K, int n);

/**
 * @brief Bass-Gura Formula (alternative SISO pole placement)
 *
 * Transforms system to controllable canonical form, applies
 * simple gain computation in that basis, then transforms back.
 *
 * Steps:
 *   1. Compute controllability matrix Ctrb
 *   2. Build transformation T = Ctrb · W where W is Hankel matrix
 *      of characteristic polynomial coefficients
 *   3. Compute desired coefficients from pole list
 *   4. K̂ = [α₁-a₁, α₂-a₂, ..., αₙ-aₙ] (gain in canonical form)
 *   5. K = K̂ · T⁻¹ (transform back)
 *
 * @return 0 on success, -1 if uncontrollable
 *
 * Complexity: O(n³)
 * Reference: Bass & Gura (1965), Kailath §4.3
 */
int bass_gura_siso(const double *A, const double *b,
                   const desired_poles_t *dp,
                   double *K, int n);

/**
 * @brief Sylvester equation method for MIMO pole placement
 *
 * For MIMO systems, pole placement is non-unique. This method
 * finds K via the Sylvester equation:
 *
 *   A·X - X·Λ = -B·G
 *
 * where Λ = diag(λ_des₁,...,λ_desₙ) and G is chosen to make X invertible.
 * Then K = G·X⁻¹.
 *
 * The matrix G ∈ R^(m×n) is chosen randomly to ensure X invertible,
 * which succeeds with probability 1 for controllable (A,B).
 *
 * @param A n×n system matrix
 * @param B n×m input matrix
 * @param dp desired poles (n poles)
 * @param K output m×n feedback gain
 * @param n state dimension
 * @param m input dimension
 * @return 0 on success
 *
 * Reference: Bhattacharyya & de Souza (1982)
 */
int mimo_pole_placement(const double *A, const double *B,
                        const desired_poles_t *dp,
                        double *K, int n, int m);

/**
 * @brief Robust pole placement with condition number minimization
 *
 * Places poles while minimizing κ₂(X) — the spectral condition number
 * of the eigenvector matrix X. This improves robustness of pole locations
 * against perturbations in A and B.
 *
 * Uses an iterative algorithm (Kautsky-Nichols-Van Dooren, 1985):
 *   at each step, improves conditioning by rotating eigenvector bases.
 *
 * @param A n×n system matrix
 * @param B n×m input matrix
 * @param dp desired poles
 * @param K output m×n feedback gain (initial guess refined)
 * @param n state dimension
 * @param m input dimension
 * @param max_iters maximum iterations (recommended: 50)
 * @return final condition number (lower is better)
 *
 * Reference: Kautsky, Nichols, Van Dooren (1985)
 */
double robust_pole_placement(const double *A, const double *B,
                             const desired_poles_t *dp,
                             double *K, int n, int m,
                             int max_iters);

/* ================================================================
 * L5: Pole Placement Utilities
 * ================================================================ */

/**
 * @brief Build characteristic polynomial from desired poles
 *
 * p(s) = Πᵢ (s - λᵢ) = sⁿ + coeffs[0]·sⁿ⁻¹ + ... + coeffs[n-1]
 *
 * where coeffs[k] = αₖ₊₁ (coefficient of s^(n-k-1))
 *
 * Complexity: O(n²)
 */
void build_char_poly_from_poles(const double *reals, const double *imags,
                                 int n, double *coeffs);

/**
 * @brief Evaluate polynomial p(A) = Aⁿ + c₁Aⁿ⁻¹ + ... + cₙI
 *
 * @param A n×n input matrix
 * @param coeffs polynomial coefficients [c₁, ..., cₙ]
 * @param pA output n×n matrix p(A)
 * @param n system order
 *
 * Uses Horner's method for matrix polynomials.
 */
void mat_poly_eval(const double *A, const double *coeffs,
                   double *pA, int n);

/**
 * @brief Verify pole placement: check σ(A-BK) ≈ desired poles
 * @param tol tolerance for eigenvalue comparison (typical: 1e-6)
 * @return max absolute error in eigenvalue locations
 */
double verify_pole_placement(const double *A, const double *B,
                             const double *K,
                             const desired_poles_t *dp,
                             int n, int m, double tol);

#endif /* POLE_PLACEMENT_H */
