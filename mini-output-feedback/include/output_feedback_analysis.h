/**
 * @file output_feedback_analysis.h
 * @brief Stability and Performance Analysis for Output Feedback Systems
 *
 * Knowledge Coverage:
 *   L2: Closed-loop stability, gain/phase margins, sensitivity functions
 *   L3: H₂ norm, H∞ norm, bounded real lemma, linear fractional transformation
 *   L4: Small gain theorem, passivity theorem, circle criterion
 *   L5: H₂/H∞ norm computation, structured singular value (μ) bounds
 *   L7: Robustness analysis for aerospace and process control applications
 *
 * References:
 *   K. Zhou, J.C. Doyle, "Essentials of Robust Control", Prentice Hall, 1998
 *   S. Skogestad, I. Postlethwaite, "Multivariable Feedback Control", Wiley, 2005
 *   Caltech CDS 212 Robust Control · Cambridge 4F2 Robust Multivariable Control
 */
#ifndef OUTPUT_FEEDBACK_ANALYSIS_H
#define OUTPUT_FEEDBACK_ANALYSIS_H

#include "output_feedback.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Sensitivity function analysis results
 */
typedef struct {
    Matrix *S;           /**< Sensitivity: S(s) = (I + G K)⁻¹ */
    Matrix *T;           /**< Complementary sensitivity: T(s) = G K (I + G K)⁻¹ */
    Matrix *G_K;         /**< Loop transfer: L(s) = G(s) K (or K G(s) at plant input) */
    double  peak_S;      /**< ||S||_∞ = peak sensitivity (robustness indicator) */
    double  peak_T;      /**< ||T||_∞ (noise amplification indicator) */
    double  bandwidth;   /**< Crossover frequency where |S| = |T| = 0.707 */
} SensitivityAnalysis;

/**
 * @brief Robustness margins for MIMO output feedback systems
 */
typedef struct {
    double  gain_margin_lower;   /**< GM⁻ (dB), gain reduction tolerance */
    double  gain_margin_upper;   /**< GM⁺ (dB), gain increase tolerance */
    double  phase_margin;        /**< PM (degrees) */
    double  delay_margin;        /**< Maximum time delay (seconds) */
    double  modulus_margin;      /**< 1 / ||S||_∞ (distance to instability) */
    int     is_stable;
} RobustnessMargins;

/**
 * @brief H₂ norm of a stable LTI system:
 *        ||G||₂² = 1/(2π) ∫ trace[G*(jω) G(jω)] dω
 *
 * Implemented via the controllability Gramian:
 *   ||G||₂² = trace(C W_c Cᵀ) = trace(Bᵀ W_o B)
 * where A W_c + W_c Aᵀ + B Bᵀ = 0 (continuous-time Lyapunov eq)
 *
 * @param sys  stable LTI system
 * @return H₂ norm, or -1 if system unstable
 */
double h2_norm(const SSModel *sys);

/**
 * @brief H∞ norm via the Bounded Real Lemma (BRL) bisection.
 *
 * ||G||_∞ = sup_ω σ_max(G(jω))
 *
 * The BRL states: ||G||_∞ < γ iff the Hamiltonian matrix
 *   H_γ = [A + B R⁻¹ Dᵀ C,  B R⁻¹ Bᵀ;
 *          -Cᵀ (I + D R⁻¹ Dᵀ) C,  -(A + B R⁻¹ Dᵀ C)ᵀ]
 * has no eigenvalues on the imaginary axis, where R = γ² I - Dᵀ D.
 *
 * Uses bisection on γ with the Hamiltonian eigenvalue test.
 *
 * @param sys     stable LTI system
 * @param tol     bisection tolerance (relative)
 * @param max_iter  maximum bisection iterations
 * @return H∞ norm lower bound
 */
double hinf_norm(const SSModel *sys, double tol, int max_iter);

/**
 * @brief Compute sensitivity functions at a given frequency.
 *
 * S = (I + G K)⁻¹,  T = G K (I + G K)⁻¹
 *
 * @param sys     plant model
 * @param K_sof   static output feedback gain (m×p)
 * @param omega   frequency (rad/s)
 * @param S_out   output: S matrix at frequency omega (p×p)
 * @param T_out   output: T matrix at frequency omega (p×p)
 * @return 0 on success
 */
int sensitivity_at_frequency(const SSModel *sys, const Matrix *K_sof,
                              double omega, Matrix **S_out, Matrix **T_out);

/**
 * @brief Full sensitivity analysis across frequency range.
 *
 * @param sys     plant model
 * @param K_sof   static output feedback gain
 * @param omega_start  start frequency (rad/s)
 * @param omega_end    end frequency (rad/s)
 * @param n_pts   number of frequency points
 * @return SensitivityAnalysis* (caller must free with sensitivity_analysis_destroy)
 */
SensitivityAnalysis* sensitivity_analysis(const SSModel *sys,
                                           const Matrix *K_sof,
                                           double omega_start,
                                           double omega_end,
                                           int n_pts);

/**
 * @brief Compute robustness margins via Nyquist/SISO decomposition.
 *
 * For MIMO systems, the margins are computed from the eigenvalues
 * of the loop transfer matrix at each frequency (eigenvalue loci).
 *
 * @param sys     plant model
 * @param K_sof   output feedback gain
 * @return RobustnessMargins* (caller must free)
 */
RobustnessMargins* robustness_margins(const SSModel *sys, const Matrix *K_sof);

/**
 * @brief Compute the controllability Gramian for a stable system.
 *
 * Solves: A W_c + W_c Aᵀ + B Bᵀ = 0
 */
Matrix* controllability_gramian(const SSModel *sys);

/**
 * @brief Compute the observability Gramian for a stable system.
 *
 * Solves: Aᵀ W_o + W_o A + Cᵀ C = 0
 */
Matrix* observability_gramian(const SSModel *sys);

/**
 * @brief Hankel singular values — square roots of λ(W_c W_o).
 *
 * These quantify the joint controllability and observability of each state.
 * Used for balanced realization and model reduction.
 *
 * @param sys  stable system
 * @param hsv  output array (must be pre-allocated, size n)
 * @return number of Hankel singular values (n)
 */
int hankel_singular_values(const SSModel *sys, double *hsv);

/** Free sensitivity analysis */
void sensitivity_analysis_destroy(SensitivityAnalysis *sa);

/** Free robustness margins */
void robustness_margins_destroy(RobustnessMargins *rm);

#ifdef __cplusplus
}
#endif
#endif /* OUTPUT_FEEDBACK_ANALYSIS_H */
