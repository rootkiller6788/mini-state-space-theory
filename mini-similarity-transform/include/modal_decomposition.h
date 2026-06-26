/**
 * @file modal_decomposition.h
 * @brief Modal Decomposition via Similarity Transformation
 *
 * L1 — Definitions: Modal coordinates, mode shapes, eigenvalues,
 *      eigenvectors, participation factors
 * L2 — Core Concepts: Decoupling by diagonalization, modal analysis,
 *      system response = weighted sum of modal responses
 * L3 — Mathematical Structures: Eigen decomposition A = V Λ V^{-1},
 *      Jordan canonical form for defective matrices
 * L4 — Fundamental Laws: Modal superposition principle,
 *      mode observability/controllability (PBH),
 *      asymptotic stability ↔ all eigenvalues have Re(λ) < 0
 * L5 — Computational Methods: QR algorithm for eigenvalues,
 *      eigenvector computation, Jordan block detection
 *
 * Course alignment:
 *   MIT 6.241 — Modal analysis of dynamic systems
 *   Berkeley ME232 — Advanced Control (modal decomposition)
 *   Stanford ENGR209A — Nonlinear (linearization eigen analysis)
 *   ETH 151-0555 — Linear System Theory (eigenstructure)
 *   Cambridge 4F2 — Robust (modal interaction measures)
 *   Tsinghua — 现代控制理论 (特征结构分析)
 *
 * Text: Chen §3.3, Brogan §4, Kailath §2.3
 */

#ifndef MODAL_DECOMPOSITION_H
#define MODAL_DECOMPOSITION_H

#include "similarity_transform.h"

/* =========================================================================
 * L1: Modal Decomposition Result
 * ========================================================================= */

/** Diagonalization result: A = V * Lambda * V^{-1} */
typedef struct {
    Matrix *V;           /**< n×n eigenvector matrix (right eigenvectors as columns) */
    Matrix *V_inv;       /**< n×n inverse of V */
    double *eigvals_re;  /**< n eigenvalues — real parts */
    double *eigvals_im;  /**< n eigenvalues — imaginary parts */
    double *freqs;       /**< n natural frequencies (|Im(λ)|) */
    double *damping;     /**< n damping ratios (-Re(λ)/|λ|) */
    int     n;           /**< system order */
    int     is_diagonalizable; /**< 1 if V is nonsingular, 0 if defective */
} ModalDecomposition;

void modal_decomposition_destroy(ModalDecomposition *md);

/* =========================================================================
 * L2/L5: Eigen Decomposition
 * ========================================================================= */

/** Perform full eigen decomposition of A.
 *  Computes eigenvalues via QR algorithm, then eigenvectors via inverse iteration.
 *  O(n^3) dominant.
 *  @param A         Input matrix
 *  @param max_iter  Max iterations for QR algorithm
 *  @param tol       Convergence tolerance
 *  @return          ModalDecomposition structure, or NULL on failure */
ModalDecomposition* modal_decompose(const Matrix *A, int max_iter, double tol);

/* =========================================================================
 * L2: Modal Coordinates
 * ========================================================================= */

/** Compute modal coordinates z = V^{-1} x from physical coordinates x.
 *  The state is expressed as x(t) = sum_k v_k * z_k(t) where v_k are eigenvectors.
 *  @param md   Modal decomposition of A
 *  @param x    Physical state vector (n×1)
 *  @return     Modal coordinate vector (n×1) */
Matrix* modal_coordinates_from_state(const ModalDecomposition *md, const Matrix *x);

/** Reconstruct physical state from modal coordinates.
 *  x = V * z
 *  @param md   Modal decomposition of A
 *  @param z    Modal coordinate vector (n×1)
 *  @return     Physical state vector (n×1) */
Matrix* state_from_modal_coordinates(const ModalDecomposition *md, const Matrix *z);

/* =========================================================================
 * L2: Modal Response
 * ========================================================================= */

/** Compute the modal initial condition response of each mode.
 *  For mode k with eigenvalue λ_k = σ_k + j ω_k:
 *    z_k(t) = z_k(0) * exp(λ_k * t)
 *  @param md      Modal decomposition
 *  @param z0      Initial modal coordinates (n×1)
 *  @param t       Time instant
 *  @return        Modal state vector at time t (n×1) */
Matrix* modal_response_at_time(const ModalDecomposition *md, const Matrix *z0, double t);

/* =========================================================================
 * L3: Participation Factors
 * ========================================================================= */

/** Compute participation factors p_{ki} = v_{ki} * w_{ik}
 *  where v_{ki} is the k-th component of the i-th right eigenvector
 *  and w_{ik} is the i-th component of the k-th left eigenvector.
 *  p_{ki} measures the relative participation of state k in mode i.
 *  @param md   Modal decomposition
 *  @return     n×n matrix of participation factors */
Matrix* modal_participation_factors(const ModalDecomposition *md);

/** Compute mode controllability: how controllable is each mode?
 *  For mode i: μ_c(i) = ||w_i^H B|| where w_i is the i-th left eigenvector.
 *  @param md   Modal decomposition
 *  @param B    Input matrix
 *  @return     Array of n mode controllability measures */
double* modal_controllability_measures(const ModalDecomposition *md, const Matrix *B);

/** Compute mode observability: how observable is each mode?
 *  For mode i: μ_o(i) = ||C v_i|| where v_i is the i-th right eigenvector.
 *  @param md   Modal decomposition
 *  @param C    Output matrix
 *  @return     Array of n mode observability measures */
double* modal_observability_measures(const ModalDecomposition *md, const Matrix *C);

/* =========================================================================
 * L4: System Decomposition into Modes
 * ========================================================================= */

/** Compute the decoupled system in modal coordinates.
 *  The transformed system has:
 *    A_modal = Λ (diagonal, or block-diagonal Jordan)
 *    B_modal = V^{-1} B
 *    C_modal = C V
 *  @param md   Modal decomposition
 *  @param sys  Original state-space model
 *  @return     SSModel in modal coordinates */
SSModel* modal_decoupled_system(const ModalDecomposition *md, const SSModel *sys);

/* =========================================================================
 * L4: Stability Analysis from Eigenvalues
 * ========================================================================= */

/** Check asymptotic stability from eigenvalues.
 *  @return 1 if all Re(λ_i) < 0, 0 otherwise */
int modal_is_asymptotically_stable(const ModalDecomposition *md);

/** Compute the dominant time constant τ_max = 1 / min_i |Re(λ_i)|.
 *  This bounds the slowest mode's settling time. */
double modal_dominant_time_constant(const ModalDecomposition *md);

/** Compute the natural frequency and damping of each mode pair.
 *  For real λ: ω_n = |λ|, ζ = -sign(λ)
 *  For complex λ = σ ± jω: ω_n = sqrt(σ²+ω²), ζ = -σ/ω_n */
void modal_frequency_damping(const ModalDecomposition *md);

/* =========================================================================
 * L5: Jordan Form Detection
 * ========================================================================= */

/** Detect if A is defective (has Jordan blocks of size > 1).
 *  A defective matrix cannot be diagonalized by similarity transform.
 *  @return Number of defective eigenvalues (0 = diagonalizable) */
int modal_defective_count(const Matrix *A, double tol);

#endif /* MODAL_DECOMPOSITION_H */
