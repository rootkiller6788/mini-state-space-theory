/**
 * @file deadbeat.h
 * @brief Deadbeat Control — Finite-Time Settling via State Feedback
 *
 * Knowledge Coverage:
 *   L1 — Deadbeat control: place all closed-loop poles at z = 0.
 *        For n-th order SISO discrete system, output settles to
 *        reference in exactly n steps (minimum-time response).
 *   L2 — Finite settling time: x(k) = 0 for all k ≥ n
 *        for any initial condition (deadbeat property)
 *   L3 — Controllability canonical form transformation,
 *        Cayley-Hamilton theorem for nilpotent closed-loop matrix
 *   L4 — Controllability index and minimum-time control:
 *        n steps is the minimum for n-th order controllable system.
 *        For MIMO with controllability indices μ₁,...,μₘ,
 *        minimum settling time = max(μᵢ).
 *   L5 — Deadbeat gain computation in canonical coordinates,
 *        MIMO deadbeat design via Silverman's algorithm
 *
 * Course Alignment:
 *   MIT 6.241 — Discrete-time state feedback (Ch. 25-26)
 *   Stanford ENGR 207B — Deadbeat observer/controller
 *   ETH 151-0555 — Discrete-time control design
 *   Berkeley ME 232 — Digital control
 *
 * Reference: Kuo, "Digital Control Systems" (1992);
 *            Åström & Wittenmark, "Computer-Controlled Systems" (1997)
 */

#ifndef DEADBEAT_H
#define DEADBEAT_H

#include "state_feedback.h"

/* ================================================================
 * L1: Deadbeat Problem Definition
 * ================================================================ */

/**
 * @brief Deadbeat design result
 *
 * Places all closed-loop eigenvalues at z = 0:
 *   σ(A - B·K) = {0, 0, ..., 0}
 *
 * Result: (A - B·K)ⁿ = 0 (nilpotent of index n)
 *         x(n) = (A - B·K)ⁿ x(0) = 0 for any x(0)
 */
typedef struct {
    double *K;           /* m×n deadbeat gain */
    double *A_cl;        /* n×n nilpotent closed-loop matrix */
    int n;               /* state dimension */
    int m;               /* input dimension */
    int settling_steps;  /* number of steps to zero (≤ n) */
    double max_control;  /* max control effort |u| for |x₀| = 1 */
} deadbeat_result_t;

/**
 * @brief Allocate deadbeat result
 */
deadbeat_result_t *deadbeat_result_create(int n, int m);

/**
 * @brief Free deadbeat result
 */
void deadbeat_result_free(deadbeat_result_t *db);

/* ================================================================
 * L5: Deadbeat Design Algorithms
 * ================================================================ */

/**
 * @brief SISO deadbeat design via controllable canonical form
 *
 * Transforms to controllable canonical form where:
 *   A_c = companion matrix, B_c = [0,...,0,1]ᵀ
 *   K_c = [a₀, a₁, ..., aₙ₋₁] (coefficients of A's char poly)
 *   Then K = K_c · T⁻¹
 *
 * Result: (A - bK) is shift matrix with all eigenvalues at 0.
 *
 * @param A n×n discrete-time system matrix
 * @param b n vector (SISO input)
 * @param K output 1×n deadbeat gain
 * @param n system order
 * @return 0 on success, -1 if uncontrollable
 *
 * Complexity: O(n³)
 */
int deadbeat_siso(const double *A, const double *b,
                  double *K, int n);

/**
 * @brief MIMO deadbeat design
 *
 * Uses Silverman's structure algorithm to compute the interactor
 * matrix and achieve deadbeat response for MIMO systems.
 *
 * The design exploits the controllability indices to achieve
 * minimum-time settling for each input channel.
 *
 * @param A n×n discrete-time system matrix
 * @param B n×m input matrix
 * @param K output m×n deadbeat gain
 * @param n state dimension, m input dimension
 * @return 0 on success
 *
 * Reference: Silverman, L.M. "Discrete Riccati equations:
 *   Alternative algorithms...", 1976
 */
int deadbeat_mimo(const double *A, const double *B,
                  double *K, int n, int m);

/**
 * @brief Weighted minimum-energy deadbeat control
 *
 * Among all deadbeat gains, find the one that minimizes
 * control energy:
 *   min  Σₖ u(k)'W u(k)
 *   s.t. x(n) = 0  (deadbeat)
 *
 * Reduces to constrained quadratic optimization.
 *
 * @param A, B discrete-time system
 * @param W m×m control weighting
 * @param K output m×n optimal deadbeat gain
 * @return optimal control energy
 */
double deadbeat_minimum_energy(const double *A, const double *B,
                               const double *W,
                               double *K, int n, int m);

/* ================================================================
 * L4: Analysis of Deadbeat Properties
 * ================================================================ */

/**
 * @brief Verify deadbeat property: (A_cl)ⁿ should be zero
 * @return max absolute entry of (A_cl)^n (should be ≈ 0)
 */
double deadbeat_verify(const double *A_cl, int n);

/**
 * @brief Compute controllability indices from (A, B)
 *
 * The controllability indices μ₁,...,μₘ characterize the
 * minimum number of steps needed for each input channel.
 *
 * μᵢ = smallest k such that A^k bᵢ is linearly dependent
 *       on lower-index columns of [B, AB, ..., A^(k-1)B]
 *
 * @param A n×n, B n×m
 * @param indices output m controllability indices
 *
 * Reference: Luenberger, "Canonical forms for linear
 *   multivariable systems", IEEE TAC, 1967.
 */
void controllability_indices(const double *A, const double *B,
                             int n, int m, int *indices);

/**
 * @brief Simulate deadbeat step response
 * @param A_cl nilpotent closed-loop matrix
 * @param B input matrix
 * @param K deadbeat gain
 * @param x0 initial state
 * @param r reference (constant)
 * @param nsteps number of simulation steps
 * @param x_traj output state trajectory (n×nsteps)
 * @param u_traj output control trajectory (m×nsteps)
 */
void deadbeat_simulate(const double *A_cl, const double *B,
                       const double *K, const double *x0,
                       double r, int nsteps,
                       double *x_traj, double *u_traj,
                       int n, int m);

/* ================================================================
 * L5: Advanced Deadbeat Variants
 * ================================================================ */

/**
 * @brief Deadbeat with control constraints
 *
 * Finds deadbeat gain that satisfies |u_i(k)| ≤ u_max for
 * a specified initial condition set.
 *
 * Uses linear programming to enforce constraints.
 *
 * @param u_max m vector of per-channel control limits
 * @return 0 if feasible deadbeat found, -1 if infeasible
 */
int deadbeat_constrained(const double *A, const double *B,
                         const double *u_max,
                         double *K, int n, int m);

/**
 * @brief Robust deadbeat: place poles in a small disk around 0
 *        (|z| ≤ ρ < 1) to improve robustness at cost of
 *        n-step settling
 *
 * @param rho pole radius (0 = pure deadbeat, >0 = robust)
 */
int deadbeat_robust(const double *A, const double *B,
                    double rho, double *K, int n, int m);

#endif /* DEADBEAT_H */
