#ifndef OBSERVABILITY_GRAMIAN_H
#define OBSERVABILITY_GRAMIAN_H

/**
 * mini-observability — Observability Gramian
 * ===========================================
 *
 * L1: Observability Gramian definition
 * L4: Gramian rank = observability rank theorem
 * L5: Lyapunov-based computation, Cholesky factor
 *
 * Observability Gramian:
 *   W_o(t0, t1) = ∫_{t0}^{t1} e^{A^T (τ-t0)} C^T C e^{A (τ-t0)} dτ
 *
 * Infinite-horizon Gramian (for stable A):
 *   W_o = ∫_0^∞ e^{A^T t} C^T C e^{A t} dt
 *
 * Satisfies Lyapunov equation: A^T W_o + W_o A = -C^T C
 *
 * Physical interpretation: W_o measures the "output energy" of each state.
 * ||y||_{L2}^2 = x0^T W_o x0
 *
 * Reference: Moore (1981) "Principal Component Analysis in Linear Systems"
 *            Antoulas (2005) "Approximation of Large-Scale Dynamical Systems"
 */

#include "observability_core.h"

/* ================================================================
 * L5: Gramian Computation
 * ================================================================ */

/**
 * Compute the observability Gramian via Lyapunov equation solution.
 * A^T Wo + Wo A + C^T C = 0
 *
 * Uses the Bartels-Stewart algorithm for the Lyapunov equation.
 * Requires A to be stable (Hurwitz) for the infinite-horizon Gramian.
 *
 * @param ss  State-space system (A must be Hurwitz for infinite-horizon)
 * @param og  Pre-allocated ObsvGramian (output, filled on return)
 * @return    0 on success, -1 if Lyapunov solver fails
 *
 * Theorem: If A is stable, then Wo is the unique solution and
 *   rank(Wo) = rank(O) (observability rank condition).
 *
 * Complexity: O(n^3)
 */
int obsv_gramian_compute(const StateSpace *ss, ObsvGramian *og);

/**
 * Compute finite-horizon observability Gramian over [0, T].
 * Uses matrix exponential integration.
 *
 * @param ss  State-space system
 * @param T   Time horizon
 * @param og  Output: finite-horizon Gramian
 * @return    0 on success
 *
 * Complexity: O(n^3 * N_steps)
 */
int obsv_gramian_finite(const StateSpace *ss, double T, ObsvGramian *og);

/**
 * Compute observability condition number from Gramian.
 * κ = λ_max(Wo) / λ_min(Wo) (for observable systems)
 *
 * A large condition number indicates the system is "nearly unobservable".
 * This is the basis for degree-of-observability analysis.
 *
 * @param og          Computed Gramian
 * @param cond_out    Output: condition number
 * @return            0 on success, -1 if Gramian is singular
 */
int obsv_gramian_cond(const ObsvGramian *og, double *cond_out);

/**
 * Compute the "degree of observability" for each state direction.
 * Defined as the singular values of Wo (or equivalently sqrt of eigenvalues).
 * Larger singular values = more observable state direction.
 *
 * @param og           Computed Gramian
 * @param degree       Output: degree values, size n
 * @return             0 on success
 */
int obsv_degree(const ObsvGramian *og, double *degree);

/**
 * Compute the empirical observability Gramian via simulation.
 * This is useful when A is not stable or for nonlinear systems.
 * Perturbs each state and compares output trajectories.
 *
 * @param ss           State-space system
 * @param T            Simulation time
 * @param dt           Time step
 * @param epsilon      Perturbation magnitude
 * @param og           Output: empirical Gramian
 * @return             0 on success
 */
int obsv_gramian_empirical(const StateSpace *ss,
                           double T, double dt, double epsilon,
                           ObsvGramian *og);

/**
 * Compute observability energy in each state direction.
 * E_i = e_i^T Wo e_i (diagonal elements of Wo).
 * Represents the L2 output norm when starting from unit state e_i.
 *
 * @param og        Gramian
 * @param energy    Output: energy per state, size n
 * @return          0 on success
 */
int obsv_energy_per_state(const ObsvGramian *og, double *energy);

/**
 * Compute the Cholesky factorization Wo = L L^T of the Gramian.
 * Useful for balanced realization / model reduction applications.
 *
 * @param og  Gramian (must be positive definite)
 * @param L   Output: lower triangular Cholesky factor, n×n (column-major)
 * @return    0 on success, -1 if Wo is not positive definite
 */
int obsv_gramian_cholesky(const ObsvGramian *og, double *L);

/**
 * Gramian-based observability check.
 * rank(Wo) = n ⇔ system is observable (for stable A).
 *
 * This provides an alternative to the Kalman rank condition.
 *
 * @param og  Computed Gramian
 * @return    1 if Gramian-based test confirms observability
 */
int obsv_gramian_is_observable(const ObsvGramian *og);

/* ================================================================
 * L4: Gramian Properties and Theorems
 * ================================================================ */

/**
 * Compute the output energy for a given initial state.
 * ||y||_{L2[0,∞)}^2 = x0^T Wo x0
 *
 * @param og      Gramian
 * @param x0      Initial state vector, size n
 * @return        L2 norm squared of output
 */
double obsv_output_energy(const ObsvGramian *og, const double *x0);

/**
 * Find the "most observable" state direction (corresponding to
 * the maximum singular value of Wo).
 *
 * @param og     Gramian
 * @param v_max  Output: most observable direction, size n
 * @return       Corresponding observability degree
 */
double obsv_most_observable_direction(const ObsvGramian *og, double *v_max);

/**
 * Find the "least observable" state direction (corresponding to
 * the minimum singular value of Wo).
 *
 * @param og     Gramian
 * @param v_min  Output: least observable direction, size n
 * @return       Corresponding observability degree
 */
double obsv_least_observable_direction(const ObsvGramian *og, double *v_min);

#endif /* OBSERVABILITY_GRAMIAN_H */
