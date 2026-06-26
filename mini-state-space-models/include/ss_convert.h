/**
 * @file ss_convert.h
 * @brief Conversions between state-space representations, transfer functions,
 *        and discrete/continuous time domains.
 *
 * L5 Computational Methods: Bilinear transform, ZOH discretization,
 * canonical form construction, realization algorithms.
 */

#ifndef SS_CONVERT_H
#define SS_CONVERT_H

#include "ss_model.h"

/* ==========================================================================
 * L5: Continuous ↔ Discrete Conversion Methods
 * ========================================================================== */

/** Forward Euler discretization:
 *   Ad = I + Ts*A,  Bd = Ts*B,  Cd = C,  Dd = D
 *   Simple first-order method. Can map stable CT poles to unstable DT poles. */
StateSpace ss_c2d_euler_forward(const StateSpace *sys_ct, double Ts);

/** Backward Euler discretization:
 *   Ad = (I - Ts*A)^{-1},  Bd = (I - Ts*A)^{-1}*Ts*B
 *   Implicit method, A-stable. */
StateSpace ss_c2d_euler_backward(const StateSpace *sys_ct, double Ts);

/** Zero-Order Hold (exact discretization):
 *   Ad = exp(A*Ts)
 *   Bd = (integral_0^{Ts} exp(A*tau) dtau) * B
 *   Cd = C,  Dd = D
 *   Exact for piecewise-constant inputs. */
StateSpace ss_c2d_zoh_exact(const StateSpace *sys_ct, double Ts);

/** First-Order Hold discretization:
 *   Assumes piecewise-linear inputs between samples.
 *   More accurate than ZOH for smooth inputs. */
StateSpace ss_c2d_foh(const StateSpace *sys_ct, double Ts);

/** Tustin (bilinear) transform discretization:
 *   Maps s-plane to z-plane via s = (2/Ts)*(z-1)/(z+1).
 *   Preserves stability but warps the frequency axis.
 *   Optional prewarping at frequency w0. */
StateSpace ss_c2d_tustin_prewarp(const StateSpace *sys_ct, double Ts, double w0);

/** Matched pole-zero discretization:
 *   Maps poles and zeros individually via z = exp(s*Ts).
 *   Preserves DC gain. */
StateSpace ss_c2d_matched(const StateSpace *sys_ct, double Ts);

/** Impulse-invariant discretization:
 *   Preserves impulse response at sampling instants. */
StateSpace ss_c2d_impulse_invariant(const StateSpace *sys_ct, double Ts);

/** Discrete to continuous via matrix logarithm (exact ZOH inverse). */
StateSpace ss_d2c_exact(const StateSpace *sys_dt, double Ts);

/* ==========================================================================
 * L5: State-Space ↔ Transfer Function Conversion
 * ========================================================================== */

/** Convert state-space model to MIMO transfer matrix.
 *  Each entry G_{ij}(s) is a transfer function.
 *  tf_matrix: array of p*m TransferFunction structs (row-major).
 *  Caller must allocate tf_matrix[p*m] and tf_free each. */
int ss_to_tf_mimo(const StateSpace *sys, TransferFunction *tf_matrix);

/** Convert SISO transfer function to state-space (controller canonical form).
 *  num[num_order+1], den[den_order+1] where den[0] is the leading coefficient.
 *  Normalizes so den[0] = 1. Returns order = den_order. */
StateSpace tf_to_ss_controller(const double *num, int num_order,
                                const double *den, int den_order);

/** Convert SISO transfer function to state-space (observer canonical form). */
StateSpace tf_to_ss_observer(const double *num, int num_order,
                              const double *den, int den_order);

/** Convert SISO transfer function to modal canonical form.
 *  Requires distinct poles. num/den as above. */
StateSpace tf_to_ss_modal(const double *num, int num_order,
                           const double *den, int den_order);

/** Partial fraction expansion for transfer function.
 *  residues[r], poles[r] for r distinct poles.
 *  d is the direct feedthrough term.
 *  Returns number of distinct poles, -1 on error. */
int tf_partial_fraction(const double *num, int num_order,
                        const double *den, int den_order,
                        ComplexEigenvalue *poles, ComplexEigenvalue *residues,
                        double *d);

/* ==========================================================================
 * L5: Similarity Transform
 * ========================================================================== */

/** Apply similarity transformation: x_bar = T*x
 *   A_bar = T*A*inv(T),  B_bar = T*B,  C_bar = C*inv(T),  D_bar = D
 *   T must be invertible (n x n). Returns transformed system.
 *   If T is singular, returns an invalid system (check ss_check_consistency). */
StateSpace ss_similarity_transform(const StateSpace *sys, const Matrix *T);

/** Transform to balanced realization via Gramian-based scaling.
 *  Makes controllability and observability Gramians equal and diagonal.
 *  Useful for model reduction and improved numerical conditioning. */
StateSpace ss_balance(const StateSpace *sys);

/* ==========================================================================
 * L5: Minimal Realization
 * ========================================================================== */

/** Compute minimal realization via Kalman decomposition.
 *  Removes uncontrollable and unobservable states.
 *  Returns the minimal (controllable + observable) subsystem. */
StateSpace ss_minimal_realization(const StateSpace *sys);

/** Staircase form: separate controllable/uncontrollable states.
 *  Returns the controllable subsystem. */
StateSpace ss_controllable_staircase(const StateSpace *sys);

/** Staircase form: separate observable/unobservable states.
 *  Returns the observable subsystem. */
StateSpace ss_observable_staircase(const StateSpace *sys);

/** Compute the order of the minimal realization (= McMillan degree). */
int ss_mcmillan_degree(const StateSpace *sys);

/* ==========================================================================
 * L5: Model Structure Conversions
 * ========================================================================== */

/** Convert to state-space with physical meaning preserved.
 *  For mechanical/electrical systems where states have physical units. */
StateSpace ss_physical_realization(const StateSpace *sys,
                                    const Matrix *scaling);

/** Normalize state-space: scale states so that each has comparable magnitude.
 *  Improves numerical conditioning. Returns scaled system. */
StateSpace ss_normalize(const StateSpace *sys);

/** Compute a realization with A in real Schur form (block upper triangular).
 *  Useful for stability analysis and filtering. */
StateSpace ss_schur_realization(const StateSpace *sys);

/** Compute a realization with A in real Jordan form (block diagonal).
 *  Useful when distinct eigenvalues exist. */
StateSpace ss_modal_realization(const StateSpace *sys);

/* ==========================================================================
 * L8: Advanced Discretization
 * ========================================================================== */

/** Delta-operator discretization:
 *   delta = (z-1)/Ts, converges to derivative as Ts->0.
 *   Superior numerical properties at high sampling rates. */
StateSpace ss_c2d_delta_operator(const StateSpace *sys_ct, double Ts);

/** Multi-rate discretization: different sampling rates for different
 *  input/output channels. rate_factors[m] specifies integer ratio.
 *  Returns lifted system at base sampling period Ts. */
StateSpace ss_c2d_multirate(const StateSpace *sys_ct, double Ts,
                             const int *rate_factors);

#endif /* SS_CONVERT_H */
