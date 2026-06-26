/**
 * @file lqr.h
 * @brief Linear Quadratic Regulator — Optimal State Feedback
 *
 * Knowledge Coverage:
 *   L1 — LQR cost functional, Algebraic Riccati Equation (CARE/DARE),
 *        optimal gain K = R⁻¹B'P, value function x'Px
 *   L2 — Optimality principle, Hamilton-Jacobi-Bellman equation
 *        for linear systems, quadratic costs → linear feedback
 *   L3 — Hamiltonian matrix, stable invariant subspace,
 *        positive definite solutions of Riccati equation
 *   L4 — LQR robustness guarantees (Kalman 1964):
 *        • Infinite gain margin (GM = ∞)
 *        • At least 60° phase margin (PM ≥ 60°)
 *        • 50% gain reduction tolerance
 *        • Return difference: |I + L(jω)| ≥ 1
 *   L5 — CARE: Schur vector method (Laub 1979),
 *        Kleinman iteration, matrix sign function
 *        DARE: symplectic pencil, generalized eigenvalue
 *
 * Course Alignment:
 *   MIT 6.241 — LQR and Riccati equation (Ch. 6)
 *   Stanford ENGR 207B — Optimal control
 *   Caltech CDS 240 — Optimal control theory
 *   ETH 151-0567 — MPC and optimal control
 */

#ifndef LQR_H
#define LQR_H

#include "state_feedback.h"

/* ================================================================
 * L1: LQR Problem Definition
 * ================================================================ */

/**
 * @brief LQR Result: solution of the optimal control problem
 *
 * For continuous-time:
 *   minimize  J = ∫₀^∞ (x'Qx + u'Ru) dt
 *   subject to dx/dt = Ax + Bu, x(0) = x₀
 *
 * Solution: u*(t) = -K x(t), K = R⁻¹B'P
 * where P solves the CARE: A'P + PA - PBR⁻¹B'P + Q = 0
 *
 * Optimal cost: J* = x₀'Px₀
 */
typedef struct {
    double *P;       /* n×n solution of Riccati equation */
    double *K;       /* m×n optimal feedback gain K = R⁻¹B'P */
    double *P_iter;  /* n×n iteration history (last) for diagnostics */
    double *A_cl;    /* n×n closed-loop matrix A - B·K */
    int n;           /* state dimension */
    int m;           /* input dimension */
    int iterations;  /* number of iterations for iterative methods */
    double residual; /* final CARE residual ||A'P+PA-PBR⁻¹B'P+Q|| */
    bool converged;  /* whether iterative solver converged */
} lqr_result_t;

/**
 * @brief Allocate LQR result
 */
lqr_result_t *lqr_result_create(int n, int m);

/**
 * @brief Free LQR result
 */
void lqr_result_free(lqr_result_t *res);

/**
 * @brief Compute optimal cost for initial state x0
 * @return J* = x₀'Px₀
 */
double lqr_optimal_cost(const lqr_result_t *res, const double *x0);

/* ================================================================
 * L5: Continuous-Time LQR Solvers
 * ================================================================ */

/**
 * @brief Solve continuous-time LQR via Schur vector method
 *
 * Forms the Hamiltonian matrix:
 *   H = [A    -BR⁻¹B']
 *       [-Q    -A'    ]
 *
 * Computes the stable invariant subspace of H via real Schur form,
 * then extracts P from this subspace.
 *
 * This is the method of choice (Laub, 1979) — numerically stable.
 *
 * @param A n×n system matrix
 * @param B n×m input matrix
 * @param Q n×n state weight (positive semi-definite)
 * @param R m×m control weight (positive definite)
 * @param n state dimension
 * @param m input dimension
 * @return lqr_result_t (caller must free)
 *
 * Reference: Laub, A.J. "A Schur method for solving algebraic
 *   Riccati equations", IEEE TAC, 1979.
 * Complexity: O((2n)³) = O(8n³)
 */
lqr_result_t *lqr_solve_schur(const double *A, const double *B,
                               const double *Q, const double *R,
                               int n, int m);

/**
 * @brief Solve continuous-time LQR via Kleinman iteration
 *
 * Newton-Kleinman iteration for the CARE:
 *   P₀ = initial stabilizing guess (or zero)
 *   Repeat:
 *     Solve (A - BKₖ)'Pₖ₊₁ + Pₖ₊₁(A - BKₖ) + Kₖ'RKₖ + Q = 0
 *     Kₖ₊₁ = R⁻¹B'Pₖ₊₁
 *
 * This Lyapunov iteration converges quadratically from a
 * stabilizing initial K₀.
 *
 * @param max_iters maximum iterations (default: 50)
 * @param tol convergence tolerance (default: 1e-10)
 *
 * Reference: Kleinman, D.L. "On an iterative technique for
 *   Riccati equation computations", IEEE TAC, 1968.
 */
lqr_result_t *lqr_solve_kleinman(const double *A, const double *B,
                                  const double *Q, const double *R,
                                  int n, int m,
                                  int max_iters, double tol);

/**
 * @brief Solve CARE using matrix sign function method
 *
 * P = (Z₂₁)(Z₁₁)⁻¹ where Z = sign(H) and Z₁₁, Z₂₁ are
 * partitions of (I + sign(H))/2.
 *
 * sign(H) = lim_{k→∞} Hₖ, Hₖ₊₁ = (Hₖ + Hₖ⁻¹)/2
 *
 * This method is parallelizable and useful for large-scale problems.
 *
 * Reference: Roberts, J.D. "Linear model reduction and solution
 *   of algebraic Riccati equations", Int. J. Control, 1980.
 */
lqr_result_t *lqr_solve_sign(const double *A, const double *B,
                              const double *Q, const double *R,
                              int n, int m, int max_iters, double tol);

/* ================================================================
 * L5: Discrete-Time LQR
 * ================================================================ */

/**
 * @brief Solve discrete-time LQR (DARE)
 *
 * Problem:
 *   minimize  J = Σ_{k=0}^∞ (xₖ'Qxₖ + uₖ'Ruₖ)
 *   subject to x_{k+1} = A xₖ + B uₖ
 *
 * Solution: uₖ* = -K xₖ, K = (R + B'PB)⁻¹B'PA
 * where P solves the DARE:
 *   P = A'PA - A'PB(R + B'PB)⁻¹B'PA + Q
 *
 * Uses the symplectic pencil method (Pappas-Laub-Sandell, 1980).
 *
 * @param A n×n discrete-time system matrix
 * @param B n×m input matrix
 * @param Q n×n state weight
 * @param R m×m control weight
 * @param n, m dimensions
 * @return lqr_result_t with K and P
 *
 * Reference: Pappas, Laub, Sandell, "On the numerical solution
 *   of the discrete-time ARE", IEEE TAC, 1980.
 */
lqr_result_t *dlqr_solve(const double *A, const double *B,
                          const double *Q, const double *R,
                          int n, int m);

/* ================================================================
 * L4: LQR Robustness Analysis
 * ================================================================ */

/**
 * @brief Compute LQR return difference inequality
 *
 * For continuous-time LQR at frequency ω:
 *   |I + L(jω)| ≥ 1  (return difference ≥ 1)
 *   where L(s) = K(sI - A)⁻¹B
 *
 * This implies:
 *   • Gain margin: (½, ∞) at input, (-∞, ∞) at output
 *   • Phase margin: ≥ 60°
 *
 * @param A, B, K LQR system and gain
 * @param freq_array frequencies to evaluate (rad/s)
 * @param nfreq number of frequencies
 * @param ret_diff output |I + L(jω)| for each frequency
 * @return minimum return difference across all frequencies
 */
double lqr_return_difference(const double *A, const double *B,
                             const double *K, int n, int m,
                             const double *freq_array, int nfreq,
                             double *ret_diff);

/**
 * @brief Verify LQR gain/phase margin guarantees
 *
 * Checks that:
 *   • min singular value of I+L(jω) ≥ 1 for all ω
 *   • Phase margin computation from Nyquist plot
 *
 * @return true if guarantees hold
 */
bool lqr_verify_margins(const double *A, const double *B,
                        const double *K, int n, int m,
                        int nfreq);

/**
 * @brief Compute the Kalman frequency-domain equality
 *
 * [I + R^{1/2}K(-jωI-A)⁻¹B R^{-1/2}]' [I + R^{1/2}K(jωI-A)⁻¹B R^{-1/2}]
 *   = I + R^{-1/2}B'(-jωI-A')⁻¹Q(jωI-A)⁻¹B R^{-1/2} ≥ I
 *
 * This is the mathematical foundation for LQR robustness.
 */
int lqr_kalman_equality(const double *A, const double *B,
                        const double *Q, const double *R,
                        const double *K, int n, int m,
                        double omega, double *result);

/* ================================================================
 * L5: Lyapunov Equation Solver (for LQR and analysis)
 * ================================================================ */

/**
 * @brief Solve continuous Lyapunov equation A'P + PA + Q = 0
 *
 * Uses Bartels-Stewart algorithm via real Schur decomposition:
 *   U'A U = S (quasi-upper triangular)
 *   Then solve S'Y + YS + U'QU = 0 by back-substitution
 *   P = U Y U'
 *
 * @param A n×n stable matrix
 * @param Q n×n symmetric right-hand side
 * @param P output n×n solution (pre-allocated)
 * @param n dimension
 * @return 0 on success
 *
 * Complexity: O(n³)
 * Reference: Bartels & Stewart, "Solution of the matrix equation
 *   AX + XB = C", Comm. ACM, 1972.
 */
int lyapunov_solve(const double *A, const double *Q, double *P, int n);

/**
 * @brief Solve discrete Lyapunov equation P = A'PA + Q
 *
 * Uses doubling algorithm (algebraically equivalent to
 * solving via Schur form but often faster for large n).
 *
 * @param A n×n Schur-stable matrix
 * @param Q n×n symmetric right-hand side
 * @param P output n×n solution
 * @return 0 on success
 */
int dlyapunov_solve(const double *A, const double *Q, double *P, int n);

/* ================================================================
 * L7: Application Utilities
 * ================================================================ */

/**
 * @brief Design LQR with output weighting
 *
 * When only output measurements y = Cx are penalized:
 *   Q = C' Qy C  (output-weighted)
 *
 * This is common in aerospace (e.g., penalize altitude error
 * rather than states directly).
 */
lqr_result_t *lqr_output_weighted(const double *A, const double *B,
                                   const double *C, const double *Qy,
                                   const double *R, int n, int m, int p);

/**
 * @brief Cross-coupled LQR with N ≠ 0
 *
 * J = ∫₀^∞ (x'Qx + 2x'Nu + u'Ru) dt
 *
 * Handles the cross-term via transformation to standard form:
 *   A̅ = A - BR⁻¹N'
 *   Q̅ = Q - NR⁻¹N'
 *   u̅ = u + R⁻¹N'x
 */
lqr_result_t *lqr_cross_coupled(const double *A, const double *B,
                                 const double *Q, const double *N,
                                 const double *R, int n, int m);

#endif /* LQR_H */
