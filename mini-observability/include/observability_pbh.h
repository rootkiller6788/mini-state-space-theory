#ifndef OBSERVABILITY_PBH_H
#define OBSERVABILITY_PBH_H

/**
 * mini-observability — PBH Test & Detectability
 * ==============================================
 *
 * L1: PBH test definition, detectability definition
 * L4: PBH theorem, duality theorem, detectability theorem
 * L5: Eigenvalue computation, rank tests at each eigenvalue
 *
 * Popov-Belevitch-Hautus (PBH) Test:
 *   (A, C) is observable iff rank([λI - A; C]) = n for all λ ∈ C.
 *
 * Or equivalently (PBH eigenvector test):
 *   There is no nonzero vector v such that A v = λ v and C v = 0.
 *
 * Detectability:
 *   (A, C) is detectable iff all unobservable eigenvalues have Re(λ) < 0.
 *   Equivalent: rank([λI - A; C]) = n for all λ with Re(λ) ≥ 0.
 *
 * Reference: Hautus (1969) "Controllability and Observability Conditions
 *            of Linear Autonomous Systems"
 *            Wonham (1979) "Linear Multivariable Control: A Geometric Approach"
 */

#include "observability_core.h"

/* ================================================================
 * L4: PBH Rank Test
 * ================================================================ */

/**
 * PBH rank test at specified eigenvalues.
 *
 * For each eigenvalue λ_i of A, constructs M_i = [λ_i I - A; C]
 * and checks rank(M_i) == n.
 *
 * Theorem (Hautus 1969): (A,C) is observable iff
 *   rank([λI - A; C]) = n  for all eigenvalues λ of A.
 *
 * @param ss   State-space system
 * @param pbh  Pre-allocated PBHResult, filled on output
 * @return     0 on success
 *
 * Complexity: O(n^3 * n_eigenvalues)
 */
int pbh_test(const StateSpace *ss, PBHResult *pbh);

/**
 * PBH eigenvector test: verify that no eigenvector of A lies in ker(C).
 *
 * For each eigenvalue λ of A with eigenvector v:
 *   C v = 0  ⇒  mode is unobservable.
 *
 * @param ss   State-space system
 * @param pbh  Pre-allocated PBHResult, filled on output
 * @return     0 on success
 */
int pbh_eigenvector_test(const StateSpace *ss, PBHResult *pbh);

/**
 * PBH test for a specific eigenvalue (not necessarily of A).
 * Useful for testing arbitrary complex frequencies.
 *
 * @param ss      State-space system
 * @param lambda  Complex frequency to test
 * @param rank_out Output: rank of [λI - A; C]
 * @return        0 on success
 */
int pbh_test_at_frequency(const StateSpace *ss,
                          double lambda_re, double lambda_im,
                          int *rank_out);

/**
 * Scan frequencies on the imaginary axis for PBH condition.
 * Used to check for unobservable modes on the jω axis (critical for
 * detectability).
 *
 * @param ss       State-space system
 * @param w_start  Start frequency (rad/s)
 * @param w_end    End frequency
 * @param n_steps  Number of frequency samples
 * @param failing  Output array, size n_steps: 1 if PBH fails at that freq
 * @return         0 on success
 */
int pbh_frequency_sweep(const StateSpace *ss,
                        double w_start, double w_end, int n_steps,
                        int *failing);

/* ================================================================
 * L2: Detectability
 * ================================================================ */

/**
 * Check detectability of (A, C).
 *
 * A system is detectable if all unobservable modes are stable
 * (Re(λ) < 0 for all unobservable eigenvalues).
 *
 * Theorem: (A,C) is detectable iff there exists L such that A-LC is stable.
 *
 * @param ss  State-space system
 * @param dr   Pre-allocated DetectabilityResult
 * @return    0 on success
 */
int detectability_check(const StateSpace *ss, DetectabilityResult *dr);

/**
 * Check if system is detectable but not observable.
 * Returns 1 if the system is detectable AND has at least one unobservable mode
 * (all unobservable modes are stable).
 *
 * @param dr  DetectabilityResult from detectability_check()
 * @return    1 if detectable but not observable
 */
int detectable_not_observable(const DetectabilityResult *dr);

/* ================================================================
 * L5: Observer Gain Design via Duality
 * ================================================================ */

/**
 * Design an observer gain L for full-order Luenberger observer.
 *
 * dx̂/dt = A x̂ + B u + L (y - C x̂)
 *
 * The error dynamics: d(x-x̂)/dt = (A - LC)(x - x̂)
 *
 * By duality: (A, C)-observer design ~= (A^T, C^T)-controller design
 *
 * @param ss      State-space system
 * @param poles   Desired observer pole locations (stable, size n)
 * @param og      Pre-allocated ObserverGain, filled on output
 * @return        0 on success
 */
int observer_gain_design(const StateSpace *ss, const double *poles,
                         ObserverGain *og);

/**
 * Verify observer error dynamics are stable.
 *
 * @param og  ObserverGain from observer_gain_design()
 * @return    1 if A - L C is Hurwitz, 0 otherwise
 */
int observer_verify_stability(const ObserverGain *og);

/**
 * Compute observer poles (eigenvalues of A - LC).
 *
 * @param og  ObserverGain
 * @return    0 on success (eigenvalues stored in og->eigs_obs)
 */
int observer_poles(ObserverGain *og);

/* ================================================================
 * L5: Functional Observer Design
 * ================================================================ */

/**
 * Design a reduced-order functional observer.
 *
 * Estimates Kx (linear functional) using a lower-dimensional observer.
 * Conditions (Luenberger):
 *   1. TA - FT = GC
 *   2. H = TB
 *   3. Re(eig(F)) < 0
 *   4. K = T (for full Luenberger) or K ≈ T for functional
 *
 * @param ss  State-space system
 * @param fo  Pre-allocated FunctionalObserver (fo->q = desired order)
 * @return    0 on success, -1 if design conditions fail
 */
int functional_observer_design(const StateSpace *ss, FunctionalObserver *fo);

#endif /* OBSERVABILITY_PBH_H */
