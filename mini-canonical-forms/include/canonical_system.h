/**
 * @file canonical_system.h
 * @brief System-level operations and interconnections
 *
 * Declares system interconnection operations (series, parallel,
 * feedback), system norms, discretization, and performance
 * analysis functions.
 */
#ifndef CANONICAL_SYSTEM_H
#define CANONICAL_SYSTEM_H

#include "canonical_forms.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---- System Interconnection ---- */

/** Series connection: G = G2 * G1 (G1 output -> G2 input).
 *  Result dimensions: (n1+n2, m1, p2).
 *  O((n1+n2)^3) for assembly. Ref: Zhou, Doyle, Glover Ch.3 */
state_space_t *ss_series(const state_space_t *G1, const state_space_t *G2);

/** Parallel connection: G = G1 + G2 (inputs connected, outputs summed).
 *  Result dimensions: (n1+n2, m, p) where m1=m2, p1=p2.
 *  O((n1+n2)^3). */
state_space_t *ss_parallel(const state_space_t *G1, const state_space_t *G2);

/** Positive feedback interconnection: G = G1 / (I - G1*G2).
 *  Result dimensions: (n1+n2, m1, p1) for compatible G1,G2.
 *  O((n1+n2)^3). */
state_space_t *ss_feedback(const state_space_t *G1,
                            const state_space_t *G2, int sign);

/** Linear Fractional Transformation (lower LFT):
 *  F_l(P, K) = P11 + P12*K*(I-P22*K)^{-1}*P21.
 *  P is partitioned as [P11 P12; P21 P22].
 *  O((np+nk)^3). Ref: Zhou, Doyle, Glover Ch.10 */
state_space_t *ss_lft(const state_space_t *P, const state_space_t *K,
                      size_t n_meas, size_t n_ctrl);

/* ---- System Realization Operations ---- */

/** Minimal realization: remove uncontrollable and unobservable states.
 *  Returns a controllable-and-observable system.
 *  O(n^3). Ref: Chen Ch.5.2 */
state_space_t *ss_minreal(const state_space_t *ss);

/** Controllable staircase form (staircase algorithm).
 *  Reveals controllability indices via orthogonal transformations.
 *  O(n^3). Ref: Van Dooren, IEEE TAC 1981 */
state_space_t *ss_staircase(const state_space_t *ss);

/** Observability staircase form. */
state_space_t *ss_obs_staircase(const state_space_t *ss);

/** Compute the Kronecker canonical form (KCF) for a matrix pencil.
 *  For generalized eigenvalue problem and descriptor systems.
 *  O(n^3). Ref: Van Dooren, IEEE TAC 1979 */
void matrix_pencil_kcf(const matrix_t *A, const matrix_t *E,
                       matrix_t **P, matrix_t **Q,
                       matrix_t **A_kcf, matrix_t **E_kcf);

/* ---- System Properties ---- */

/** Check if the system has a transmission zero at s = z. */
bool ss_has_zero_at(const state_space_t *ss, double z_real, double z_imag);

/** Compute the controllability staircase form indices.
 *  More robust than Kronecker invariants via SVD.
 *  Returns array of size m (caller provides). */
int ss_staircase_indices(const state_space_t *ss, size_t *indices);

/** Compute the invariant zeros of a MIMO system via QZ algorithm.
 *  O(n^3). Ref: Emami-Naeini & Van Dooren, Automatica 1982 */
size_t ss_invariant_zeros(const state_space_t *ss,
                          double *zr, double *zi, size_t max_zeros);

/** Compute singular values of the system at frequency omega.
 *  For MIMO frequency response sigma(G(jw)).
 *  Returns min(n,m) singular values. */
void ss_sigma(const state_space_t *ss, double omega,
              double *singular_values);

/** Gap metric between two systems.
 *  delta_g(P1, P2) = ||(I+P2*P2^*)^{-1/2} (P1-P2) (I+P1*P1^*)^{-1/2}||_inf
 *  Ref: Georgiou & Smith, IEEE TAC 1990 */
double ss_gap_metric(const state_space_t *P1, const state_space_t *P2);

/** Nu-gap metric (Vinnicombe metric).
 *  More suitable for feedback control analysis.
 *  Ref: Vinnicombe, "Uncertainty and Feedback" (2001) */
double ss_nu_gap_metric(const state_space_t *P1, const state_space_t *P2);

/* ---- Gramian-Based Operations ---- */

/** Cross Gramian: W_co satisfies A W_co + W_co A + B C = 0.
 *  For SISO systems, W_co^2 = W_c * W_o.
 *  Ref: Fernando & Nicholson, IEEE TAC 1983 */
matrix_t *cross_gramian(const state_space_t *ss);

/** Empirical Gramians via simulation.
 *  Computes finite-horizon Gramians via numerical integration.
 *  Ref: Lall, Marsden, Glavaski, CDC 1999 */
matrix_t *empirical_gramian_ct(const state_space_t *ss,
                                double T, size_t n_steps);

/** Proper orthogonal decomposition (POD) modes from snapshot data.
 *  Returns matrix whose columns are POD modes.
 *  Ref: Antoulas Ch.9 */
matrix_t *pod_modes(const matrix_t *snapshot_matrix, size_t r);

/* ---- Performance Metrics ---- */

/** Integral of Squared Error (ISE) for step response. */
double ss_ise(const state_space_t *ss);

/** Integral of Time-weighted Absolute Error (ITAE). */
double ss_itae(const state_space_t *ss);

/** Integral of Absolute Error (IAE). */
double ss_iae(const state_space_t *ss);

/** Settling time (time to stay within pct of final value). */
double ss_settling_time(const state_space_t *ss, double pct);

/** Overshoot (percentage) of step response. */
double ss_overshoot(const state_space_t *ss);

/** Rise time (10% to 90% of final value). */
double ss_rise_time(const state_space_t *ss);

/** Compute the frequency response over a range of frequencies.
 *  mag[0..n_pts-1], phase[0..n_pts-1] must be pre-allocated. */
void ss_bode(const state_space_t *ss, const double *omega,
             double *mag, double *phase, size_t n_pts);

/** Nyquist plot data: real[0..n_pts-1], imag[0..n_pts-1]. */
void ss_nyquist(const state_space_t *ss, const double *omega,
                double *real, double *imag, size_t n_pts);

/** Nichols plot data: phase vs magnitude (dB). */
void ss_nichols(const state_space_t *ss, const double *omega,
                double *phase, double *mag_db, size_t n_pts);

#ifdef __cplusplus
}
#endif

#endif /* CANONICAL_SYSTEM_H */
