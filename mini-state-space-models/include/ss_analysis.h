/**
 * @file ss_analysis.h
 * @brief Stability, response, and structural analysis of state-space systems
 *
 * L4 Fundamental Laws: Lyapunov stability theorems, pole analysis,
 * internal vs BIBO stability, structural properties.
 */

#ifndef SS_ANALYSIS_H
#define SS_ANALYSIS_H

#include "ss_model.h"

/* ==========================================================================
 * L4: Stability Analysis
 * ========================================================================== */

/** Check asymptotic stability: all eigenvalues of A have negative real parts.
 *  Continuous-time Lyapunov's indirect method (first method).
 *  Returns 1 if asymptotically stable, 0 otherwise. */
int ss_is_asymptotically_stable(const StateSpace *sys);

/** Check marginal stability: all eigenvalues have non-positive real parts,
 *  and eigenvalues on the imaginary axis are simple.
 *  Returns 1 if marginally stable, 0 otherwise. */
int ss_is_marginally_stable(const StateSpace *sys);

/** Check BIBO (Bounded-Input Bounded-Output) stability.
 *  For LTI systems, BIBO stability <=> all poles of transfer function
 *  have negative real parts. Note: pole-zero cancellations can make
 *  an internally unstable system BIBO stable. */
int ss_is_bibo_stable(const StateSpace *sys);

/** Determine stability type with detailed classification.
 *  Returns: 2=asymptotically stable, 1=marginally stable, 0=unstable,
 *  -1=error. */
int ss_stability_type(const StateSpace *sys);

/** Compute damping ratios for all eigenvalues.
 *  For real eigenvalue lambda: zeta = 1 (critically damped equivalent)
 *  For complex pair sigma +/- j*omega: zeta = -sigma/sqrt(sigma^2 + omega^2)
 *  zetas must be pre-allocated (n). Returns number of complex pairs. */
int ss_damping_ratios(const StateSpace *sys, double *zetas);

/** Compute natural frequencies for all eigenvalues.
 *  omega_n = sqrt(sigma^2 + omega^2) for each eigenvalue.
 *  omegas must be pre-allocated (n). */
void ss_natural_frequencies(const StateSpace *sys, double *omegas);

/** Dominant pole analysis: find the eigenvalue closest to the imaginary axis
 *  (continuous-time) or unit circle (discrete-time). Returns the index. */
int ss_dominant_pole(const StateSpace *sys, ComplexEigenvalue *pole);

/* ==========================================================================
 * L4: Lyapunov Equation and Stability Certification
 * ========================================================================== */

/** Check stability via Lyapunov equation:
 *  Find P = P^T > 0 solving A^T*P + P*A = -Q for arbitrary Q = Q^T > 0.
 *  If such P exists, the system is asymptotically stable (Lyapunov's direct
 *  method). Uses Q = I and attempts to solve for P, then checks positive
 *  definiteness via Cholesky. Returns 1 if stable, 0 otherwise. */
int ss_lyapunov_stability_test(const StateSpace *sys);

/** Compute quadratic Lyapunov function V(x) = x^T*P*x for a given P.
 *  Evaluates V(x) and its derivative dV/dt = x^T*(A^T*P + P*A)*x. */
double ss_lyapunov_function(const Matrix *P, const double *x, int n);
double ss_lyapunov_derivative(const StateSpace *sys, const Matrix *P,
                               const double *x);

/* ==========================================================================
 * L4: Pole-Zero Analysis
 * ========================================================================== */

/** Compute transmission zeros of SISO state-space system.
 *  Zeros are values of s where the system matrix [sI-A, -B; C, D]
 *  loses rank. Uses QZ algorithm approach.
 *  zeros must be pre-allocated (n). Returns number of zeros found. */
int ss_transmission_zeros(const StateSpace *sys, ComplexEigenvalue *zeros);

/** Compute poles of the system (= eigenvalues of A).
 *  poles must be pre-allocated (n). Returns number of poles. */
int ss_poles(const StateSpace *sys, ComplexEigenvalue *poles);

/** Compute DC gain matrix: G(0) = -C*A^{-1}*B + D (CT) or G(1) (DT).
 *  gain must be pre-allocated (p x m). Returns 0 on success. */
int ss_dc_gain_matrix(const StateSpace *sys, Matrix *gain);

/* ==========================================================================
 * L4: Time-Domain Specifications
 * ========================================================================== */

/** Rise time (10%-90%) from step response data.
 *  y is the step response output signal (single channel), npoints = length. */
double response_rise_time(const double *t, const double *y, int npoints);

/** Settling time (within 2% of final value).
 *  Returns the time when response stays within 2% band. */
double response_settling_time(const double *t, const double *y, int npoints,
                               double pct);

/** Overshoot: percentage overshoot = (y_max - y_ss)/y_ss * 100.
 *  Returns -1 if no overshoot. */
double response_overshoot(const double *t, const double *y, int npoints);

/** Steady-state error: e_ss = r - y_ss for reference r. */
double response_steady_state_error(const double *y, int npoints, double reference);

/** Peak time: time at which maximum response value occurs. */
double response_peak_time(const double *t, const double *y, int npoints);

/* ==========================================================================
 * L4: Controllability and Observability Matrices
 * ========================================================================== */

/** Build controllability matrix: C = [B, A*B, A^2*B, ..., A^{n-1}*B]
 *  Size: n x (n*m). Cmat must be pre-allocated. */
void ss_controllability_matrix(const StateSpace *sys, Matrix *Cmat);

/** Build observability matrix: O = [C; C*A; C*A^2; ...; C*A^{n-1}]
 *  Size: (n*p) x n. Omat must be pre-allocated. */
void ss_observability_matrix(const StateSpace *sys, Matrix *Omat);

/** Check controllability via Kalman rank condition:
 *  rank(C) == n where C is the controllability matrix.
 *  Returns 1 if controllable, 0 otherwise. */
int ss_is_controllable(const StateSpace *sys);

/** Check observability via Kalman rank condition:
 *  rank(O) == n where O is the observability matrix.
 *  Returns 1 if observable, 0 otherwise. */
int ss_is_observable(const StateSpace *sys);

/** Popov-Belevitch-Hautus (PBH) test for controllability:
 *  rank([lambda*I - A, B]) == n for all eigenvalues lambda.
 *  Returns 1 if controllable, 0 otherwise. */
int ss_pbh_controllability_test(const StateSpace *sys);

/** PBH test for observability:
 *  rank([lambda*I - A; C]) == n for all eigenvalues lambda. */
int ss_pbh_observability_test(const StateSpace *sys);

/* ==========================================================================
 * L4: Modal Analysis
 * ========================================================================== */

/** Compute participation factors: p_ki = v_ki * w_ki where v_ki is the
 *  k-th entry of i-th right eigenvector and w_ki is the k-th entry of
 *  i-th left eigenvector. Measures relative participation of state k
 *  in mode i. P_mat must be pre-allocated (n x n). */
int ss_participation_factors(const StateSpace *sys, Matrix *P_mat);

/** Compute mode shapes (right eigenvectors) of the system.
 *  Each column of V corresponds to an eigenvector. */
void ss_mode_shapes(const StateSpace *sys, Matrix *V);

/* ==========================================================================
 * L5: Frequency Response Analysis
 * ========================================================================== */

/** Compute bandwidth: frequency where magnitude drops 3dB below DC gain.
 *  Returns bandwidth in rad/s, or -1 if not found. */
double ss_bandwidth(const StateSpace *sys);

/** Compute gain margin and phase margin at crossover frequency.
 *  Uses bisection to find gain crossover (|G(jw)| = 1) and phase crossover.
 *  gm (gain margin in dB), pm (phase margin in degrees). */
void ss_stability_margins(const StateSpace *sys, double *gm, double *pm,
                          double *w_gain, double *w_phase);

/** Compute H-infinity norm via bisection on maximum singular value
 *  of frequency response. Uses Boyd-Balakrishnan-Bruinsma-Steinbuch
 *  algorithm. */
double ss_hinf_norm(const StateSpace *sys, double tol);

/** Compute H2 norm of strictly proper continuous-time system:
 *  ||G||_2^2 = trace(C*Wc*C^T) where Wc is the controllability Gramian. */
double ss_h2_norm(const StateSpace *sys);

#endif /* SS_ANALYSIS_H */
