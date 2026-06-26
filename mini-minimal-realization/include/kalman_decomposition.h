/**
 * @file kalman_decomposition.h
 * @brief Kalman Canonical Decomposition Theorem
 *
 * Every state-space system can be decomposed via a similarity transform
 * into four subsystems: controllable+observable (co), controllable+not observable
 * (cō), not controllable+observable (c̄o), and not controllable+not observable (c̄ō).
 *
 * Theorem (Kalman 1963): For any LTI system, there exists a coordinate
 * transformation such that the system matrices have the block structure:
 *
 *   A = [ A_co    0     A_13    0    ]    B = [ B_co  ]
 *       [ A_21  A_cō    A_23  A_24  ]        [ B_cō  ]
 *       [   0     0    A_c̄o    0    ]        [   0    ]
 *       [   0     0    A_43  A_c̄ō  ]        [   0    ]
 *
 *   C = [ C_co    0    C_c̄o    0    ]
 *
 * Only the (co) subsystem contributes to the input-output map.
 * A minimal realization is exactly the (co) subsystem.
 *
 * References:
 *   Kalman, "Mathematical Description of Linear Dynamical Systems", 1963
 *   Kailath, "Linear Systems", 1980, §6.3
 *   Antsaklis & Michel, "A Linear Systems Primer", 2007, §5.6
 *
 * Course mapping:
 *   MIT 6.241 — Kalman decomposition and minimal realization
 *   Berkeley ME232 — Canonical structure theorem
 *   Caltech CDS 110 — Structural properties
 *
 * @knowledge L1: Kalman canonical decomposition
 * @knowledge L4: Kalman Decomposition Theorem
 */

#ifndef MINI_KALMAN_DECOMPOSITION_H
#define MINI_KALMAN_DECOMPOSITION_H

#include "matrix_ops.h"
#include "minimal_realization.h"

/*──────────────────────────────────────────────────────────────────────
 * Kalman Decomposition Block Structure
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Indices for the Kalman decomposition state partition.
 *
 * The n states are partitioned into 4 groups:
 *   n_co  — controllable AND observable
 *   n_cō  — controllable but NOT observable
 *   n_c̄o — NOT controllable but observable
 *   n_c̄ō — NOT controllable and NOT observable
 */
typedef struct {
    size_t n_co;   /**< count of controllable+observable states */
    size_t n_co_bar; /**< count of controllable+not observable states */
    size_t n_cbar_o; /**< count of not controllable+observable states */
    size_t n_cbar_obar; /**< count of not controllable+not observable states */
} KalmanPartition;

/**
 * @brief The Kalman canonical decomposition.
 *
 * The transformed system (A_tr, B_tr, C_tr, D) has the block-triangular
 * structure guaranteed by Kalman's decomposition theorem.
 *
 * Only the (co) block contributes to the transfer function.
 */
typedef struct {
    SSSystem        *transformed_system; /**< system in Kalman coordinates */
    Matrix          *T;                  /**< similarity transformation matrix */
    Matrix          *T_inv;              /**< inverse transformation */
    KalmanPartition  partition;          /**< state partition sizes */
    SSSystem        *co_subsystem;       /**< extracted minimal realization */
} KalmanDecomposition;

/*──────────────────────────────────────────────────────────────────────
 * Decomposition Algorithm
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute the Kalman canonical decomposition.
 *
 * Algorithm:
 * 1. Build controllability matrix, extract controllable subspace basis
 * 2. Build observability matrix, extract observable subspace basis
 * 3. Compute intersection of controllable and observable subspaces
 * 4. Construct bases for the four subspaces:
 *    - R_co = R_c ∩ R_o  (controllable AND observable)
 *    - R_cō : complete R_c with basis from R_co
 *    - R_c̄o: complete R_o with basis from R_co
 *    - R_c̄ō: complete R^n with basis from R_c ∪ R_o
 * 5. Form transformation T from these basis vectors
 * 6. Apply similarity transform: A_tr = T A T^{-1}, etc.
 * 7. Extract minimal (co) subsystem
 *
 * Theorem (Kalman): The resulting system has the block structure
 * described above. The (co) subsystem is a minimal realization
 * of the input-output map.
 *
 * Complexity: O(n⁴)
 */
KalmanDecomposition* kalman_decomposition(const SSSystem *sys, double tol);

/**
 * @brief Extract the minimal realization from a Kalman decomposition.
 *
 * The (co) subsystem is both controllable and observable, hence minimal.
 * Its order equals the McMillan degree.
 *
 * Complexity: O(1) — just returns pointer to pre-computed subsystem
 */
SSSystem* kalman_extract_minimal(const KalmanDecomposition *kd);

/**
 * @brief Verify the Kalman decomposition structure is correct.
 *
 * Checks:
 * 1. A has zero blocks in positions (3,1), (3,2), (4,1), (4,2)
 * 2. B has zero rows for c̄o and c̄ō blocks
 * 3. C has zero columns for cō and c̄ō blocks
 *
 * Returns the maximum deviation from zero in these blocks.
 * A value < tol indicates a valid decomposition.
 */
double kalman_verify_structure(const KalmanDecomposition *kd);

/**
 * @brief Print Kalman decomposition summary.
 */
void kalman_print(const KalmanDecomposition *kd, const char *name);

/**
 * @brief Free Kalman decomposition.
 */
void kalman_decomposition_free(KalmanDecomposition *kd);

/*──────────────────────────────────────────────────────────────────────
 * Subspace Computations
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Compute an orthonormal basis for the controllable subspace.
 *
 * Returns an n×rank matrix whose columns span the controllable subspace.
 * Uses QR decomposition of the controllability matrix.
 *
 * Theorem: The controllable subspace is the range of the controllability
 * matrix C = [B, AB, ..., A^{n-1}B].
 *
 * Complexity: O(n³·m)
 */
Matrix* controllable_subspace_basis(const SSSystem *sys, double tol,
                                     size_t *rank);

/**
 * @brief Compute an orthonormal basis for the observable subspace.
 *
 * Theorem: The unobservable subspace is the nullspace of the
 * observability matrix O = [C; CA; ...; CA^{n-1}].
 * The observable subspace is the orthogonal complement.
 *
 * Complexity: O(n³·p)
 */
Matrix* observable_subspace_basis(const SSSystem *sys, double tol,
                                   size_t *rank);

/**
 * @brief Compute the intersection of two subspaces given their bases.
 *
 * Given X (n×k1), Y (n×k2) where columns are basis vectors,
 * computes a basis for range(X) ∩ range(Y).
 *
 * Uses the theorem: range(X) ∩ range(Y) = nullspace of [X | -Y].
 *
 * Complexity: O(n·(k1+k2)²)
 */
Matrix* subspace_intersection(const Matrix *basis_X,
                               const Matrix *basis_Y,
                               double tol, size_t *dim);

/**
 * @brief Compute a basis for the sum of two subspaces.
 *
 * span([X | Y]) = range(X) + range(Y).
 *
 * Complexity: O(n·(k1+k2)²)
 */
Matrix* subspace_sum(const Matrix *basis_X, const Matrix *basis_Y,
                     double tol, size_t *dim);

#endif /* MINI_KALMAN_DECOMPOSITION_H */
