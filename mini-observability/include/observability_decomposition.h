#ifndef OBSERVABILITY_DECOMPOSITION_H
#define OBSERVABILITY_DECOMPOSITION_H

/**
 * mini-observability — Kalman Observability Decomposition
 * =======================================================
 *
 * L1: Kalman canonical decomposition definition
 * L4: Kalman decomposition theorem, Gilbert's realization theory
 * L5: Numerical computation of transformation matrices
 *
 * Kalman Canonical Decomposition (1962):
 * Any LTI system can be decomposed via similarity transformation
 * into observable and unobservable subsystems:
 *
 *   d/dt [x_o]   [A_o   0  ] [x_o]   [B_o]
 *        [x_uo] = [A_21 A_uo] [x_uo] + [B_uo] u
 *
 *   y = [C_o  0] [x_o] + D u
 *
 * where (A_o, C_o) is the observable subsystem.
 *
 * The transfer function depends only on the observable part:
 *   G(s) = C_o (sI - A_o)^{-1} B_o + D
 *
 * Reference: R.E. Kalman, "Canonical Structure of Linear Dynamical Systems", 1962
 *            E.G. Gilbert, "Controllability and Observability in Multivariable
 *            Control Systems", 1963
 */

#include "observability_core.h"

/* ================================================================
 * L5: Kalman Decomposition
 * ================================================================ */

/**
 * Perform Kalman observability canonical decomposition.
 *
 * Algorithm:
 *   1. Build observability matrix O
 *   2. Compute QR decomposition to find nullspace basis
 *   3. Construct transformation T = [T_o | T_uo] where
 *      cols(T_o) = basis for rowspace(O), cols(T_uo) = nullspace(O)
 *   4. Transform system: A' = T^{-1} A T, B' = T^{-1} B, C' = C T
 *
 * @param ss  State-space system
 * @param kd  Pre-allocated KalmanDecomp, filled on output
 * @return    0 on success
 *
 * Complexity: O(n^3)
 */
int kalman_observability_decomp(const StateSpace *ss, KalmanDecomp *kd);

/**
 * Extract the observable subsystem from the Kalman decomposition.
 * The observable subsystem is minimal among all realizations with
 * the same transfer function (for SISO, observable subsystem is minimal
 * if also controllable).
 *
 * @param kd        Kalman decomposition (from kalman_observability_decomp)
 * @param obs_ss    Output: observable subsystem state-space
 * @param is_minimal Output: 1 if observable subsystem is also controllable
 * @return          0 on success
 */
int extract_observable_subsystem(const KalmanDecomp *kd,
                                  StateSpace *obs_ss,
                                  int *is_minimal);

/**
 * Verify Kalman decomposition correctness.
 * Checks that:
 *   1. T * Tinv = I
 *   2. C * T  has zeros in unobservable columns
 *   3. A' has block-triangular structure (A_21 can be non-zero)
 *
 * @param kd  Decomposition to verify
 * @return    1 if decomposition is correct, 0 otherwise
 */
int kalman_decomp_verify(const KalmanDecomp *kd);

/**
 * Compute the transfer function from the observable subsystem.
 *
 * @param kd    Kalman decomposition
 * @param s     Laplace variable (complex frequency)
 * @param num   Output: numerator (transfer function from first input)
 * @param den   Output: denominator
 * @return      0 on success
 */
int obsv_transfer_function(const KalmanDecomp *kd,
                           double s_re, double s_im,
                           double *mag, double *phase);

/* ================================================================
 * L5: Observable Canonical Form
 * ================================================================ */

/**
 * Transform an observable SISO system to observability canonical form.
 *
 * The observability canonical form has:
 *   A = [0 0 ... 0 -a_n; 1 0 ... 0 -a_{n-1}; ...; 0 ... 1 -a_1]
 *   C = [0 0 ... 0 1]
 *
 * This form makes the observability structure explicit.
 *
 * @param ss      SISO state-space (assumed observable)
 * @param obs_cf  Output: observable canonical form, n×n (column-major A)
 * @param c_cf    Output: C in canonical form, size n
 * @return        0 on success, -1 if system is not observable
 */
int observability_canonical_form(const StateSpace *ss,
                                  double *obs_cf_A, double *obs_cf_C);

/**
 * Transform observable canonical form back to original coordinates.
 *
 * @param T     Transformation matrix from canonical form (output, n×n)
 * @param ss    Original system
 * @return      0 on success
 */
int obsv_canonical_transform(const StateSpace *ss, double *T);

/* ================================================================
 * L5: Minimum Realization via Observability
 * ================================================================ */

/**
 * Compute a minimal realization by removing unobservable states.
 *
 * Combined with controllability analysis, this yields a minimal
 * realization of the given system.
 *
 * @param ss            Input system
 * @param minimal_ss    Output: minimal realization
 * @return              order of minimal realization
 */
int minimal_realization_observability(const StateSpace *ss,
                                       StateSpace *minimal_ss);

/**
 * Compute unobservable poles (transmission zeros of the observability
 * pencil).
 *
 * @param ss             State-space system
 * @param unobs_poles_re Output: real parts of unobservable eigenvalues
 * @param unobs_poles_im Output: imaginary parts
 * @return               Number of unobservable poles
 */
int unobservable_poles(const StateSpace *ss,
                        double *unobs_poles_re,
                        double *unobs_poles_im);

#endif /* OBSERVABILITY_DECOMPOSITION_H */
