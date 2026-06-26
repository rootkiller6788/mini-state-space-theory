/**
 * @file static_output_feedback.h
 * @brief Static Output Feedback (SOF) Design and Analysis
 *
 * Knowledge Coverage:
 *   L1: SOF gain matrix K (m×p), closed-loop A - BKC
 *   L2: Necessary conditions (Kimura: m+p > n), eigenvalue assignability
 *   L3: Bilinear matrix inequalities (BMI), Lyapunov inequalities
 *   L4: Stabilizability via SOF — NP-hard problem, sufficient conditions
 *   L5: Iterative LMI, path-following, min-max algorithms
 *
 * The SOF problem: Given (A,B,C), find K such that A - BKC is Hurwitz.
 * Unlike state feedback, SOF is NP-hard in general. However, many practical
 * systems are solvable via iterative algorithms.
 *
 * References:
 *   V.L. Syrmos, C.T. Abdallah, P. Dorato, K. Grigoriadis,
 *     "Static Output Feedback — A Survey", Automatica, 1997
 *   L. El Ghaoui, F. Oustry, M. AitRami,
 *     "A Cone Complementarity Linearization Algorithm for SOF", IEEE TAC, 1997
 *   Stanford ENGR207B Linear Control Systems
 *   Caltech CDS 212 Robust Control
 */
#ifndef STATIC_OUTPUT_FEEDBACK_H
#define STATIC_OUTPUT_FEEDBACK_H

#include "output_feedback.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Static output feedback design result
 */
typedef struct {
    Matrix *K;           /**< SOF gain matrix (m×p) */
    int     iterations;   /**< Number of iterations used */
    double  alpha_decay;  /**< Lyapunov decay rate achieved: max Re(λ) ≤ -α */
    int     converged;    /**< 1 if converged to stabilizing gain */
    double  final_alpha;  /**< Final decay rate achieved */
} SOFDesign;

/**
 * @brief SOF design via Lyapunov-based iterative algorithm.
 *
 * Algorithm (iterative):
 *   1. Initialize K₀ (e.g., K₀ = 0 or LQR+least-squares)
 *   2. Solve A_clᵀ P + P A_cl + αP + I = 0  for P > 0
 *   3. Update K = R⁻¹ Bᵀ P Cᵀ (C Cᵀ)⁻¹
 *   4. Repeat until convergence or max iterations
 *
 * This implements the classic min-max / path-following approach to SOF.
 *
 * @param sys    plant model (n states, m inputs, p outputs)
 * @param alpha  desired decay rate α > 0
 * @param max_iter  maximum iterations
 * @param tol    convergence tolerance
 * @return SOFDesign* (caller must free with sof_design_destroy)
 */
SOFDesign* sof_design_lyapunov(const SSModel *sys, double alpha,
                                int max_iter, double tol);

/**
 * @brief SOF design via Cone Complementarity Linearization (CCL).
 *
 * Reformulates the BMI feasibility problem A_clᵀP + PA_cl < 0 as an
 * LMI with rank constraint, then uses CCL to solve iteratively.
 *
 * @param sys    plant model
 * @param max_iter  maximum iterations
 * @param tol    convergence tolerance
 * @return SOFDesign*
 */
SOFDesign* sof_design_lmi(const SSModel *sys, int max_iter, double tol);

/**
 * @brief SOF design via eigenstructure assignment.
 *
 * Assigns min(m, p) closed-loop eigenvalues by solving
 * (A - BKC) v_i = λ_i v_i for desired eigenpairs.
 *
 * @param sys    plant model
 * @param desired_poles  desired eigenvalue locations (n values, as complex pairs via [real,imag])
 * @return SOFDesign*
 */
SOFDesign* sof_design_eigenstructure(const SSModel *sys,
                                      const double *desired_poles_real,
                                      const double *desired_poles_imag);

/**
 * @brief Verify if the designed SOF gain stabilizes the system.
 *
 * Checks that A - BKC has all eigenvalues in the open LHP.
 *
 * @return 1 if stabilizing, 0 otherwise
 */
int sof_verify(const SSModel *sys, const Matrix *K);

/**
 * @brief Compute the closed-loop system with SOF: A_cl = A - B K C
 *
 * @return SSModel* representing the closed-loop system
 */
SSModel* sof_closed_loop(const SSModel *sys, const Matrix *K);

/** Free SOF design result */
void sof_design_destroy(SOFDesign *d);

/**
 * @brief Check Kimura's necessary condition for SOF: m + p > n.
 *
 * If m + p ≤ n, generic SOF cannot assign all eigenvalues.
 * This doesn't guarantee existence, but its violation guarantees
 * that arbitrary pole placement is impossible via SOF.
 *
 * @return 1 if condition holds, 0 if violated
 */
int sof_kimura_condition(const SSModel *sys);

/**
 * @brief Least-squares initialization: K₀ = K_lqr * C⁺
 *        where C⁺ is the pseudo-inverse of C.
 *
 * This provides a good initial guess for iterative SOF algorithms
 * when the state-feedback LQR gain is a reasonable starting point.
 */
Matrix* sof_lsqr_initialization(const SSModel *sys, const Matrix *K_lqr);

#ifdef __cplusplus
}
#endif
#endif /* STATIC_OUTPUT_FEEDBACK_H */
