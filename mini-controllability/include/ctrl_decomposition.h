#ifndef CTRL_DECOMPOSITION_H
#define CTRL_DECOMPOSITION_H

/**
 * ctrl_decomposition.h - Kalman decomposition and canonical forms
 *
 * Implements Kalman's canonical structure theorem: any LTI system can be
 * decomposed into controllable and uncontrollable subsystems via a
 * similarity transformation.  Also provides canonical form transformations
 * (controller canonical form for SISO, staircase form for MIMO).
 *
 * L1: Kalman decomposition, controller canonical form
 * L4: Kalman canonical structure theorem
 * L5: Subspace extraction, similarity transformation, indices computation
 *
 * Theorem (Kalman, 1962): For any LTI system (A,B,C), there exists a
 * nonsingular transformation T such that the transformed system has:
 *   A_tilde = [Aco  A12 ]
 *              [0    Aco-]
 *   B_tilde = [Bco]
 *              [0  ]
 *   C_tilde = [Cco  Cco-]
 * The subsystem (Aco, Bco) is controllable and has the same transfer
 * function as the original system (uncontrollable modes are unobservable
 * from the input-output perspective).
 */

/* Types from mini-controllability.h (included first) */

/* L4: Kalman decomposition via controllability matrix column space.
 * Uses the controllability matrix to find a basis for the controllable
 * subspace, then extends to a full basis for the state space. */
ctrl_result_t ctrl_kalman_decomposition(const ctrl_system_t *sys,
                                         ctrl_decomp_t *decomp);

/* L5: Extract the controllable subsystem from a Kalman decomposition.
 * The extracted (Aco, Bco) pair is guaranteed controllable. */
ctrl_result_t ctrl_extract_controllable(const ctrl_decomp_t *decomp,
                                         ctrl_system_t *ctr_sys);

/* L4: Verify that the decomposition satisfies the block structure:
 * - B_decomp has zeros in rows n_co .. n-1
 * - A_decomp(controllable, uncontrollable) = 0
 * Returns true if the decomposition is numerically consistent. */
bool ctrl_verify_decomposition(const ctrl_system_t *sys,
                                const ctrl_decomp_t *decomp);

/* L4: Wonham's theorem (implicitly used): A pair (A,B) is controllable
 * iff for any set of n complex numbers symmetric about the real axis,
 * there exists a state feedback gain K such that the eigenvalues of
 * A - B K are exactly that set.  This function checks the premise. */
bool ctrl_wonham_pole_placement_feasible(const ctrl_system_t *sys);

/* L5: Compute controllability indices via the staircase algorithm.
 * Works by repeatedly computing B, A*B, A^2*B, ... and checking when
 * new columns become linearly dependent on previous ones.
 * The indices {mu_1, ..., mu_m} satisfy sum(mu_i) = n_controllable. */
ctrl_result_t ctrl_controllability_indices(const ctrl_system_t *sys,
                                            ctrl_indices_t *indices);

/* L5: Transform a SISO controllable system to controller canonical form.
 * The controller form (phase-variable form) has:
 *   Ac = [0    1    0    ... 0   ]
 *        [0    0    1    ... 0   ]
 *        [...                   ]
 *        [-a0  -a1  -a2 ... -a_{n-1}]
 *   Bc = [0; 0; ...; 1]
 * Transformation matrix T = [t1; t1*A; ...; t1*A^{n-1}] where
 * t1 is the last row of inverse controllability matrix. */
ctrl_result_t ctrl_controller_canonical_form(const ctrl_system_t *sys,
                                              ctrl_canonical_t *canon);

/* L5: Build controllability staircase form for MIMO systems.
 * Reveals the controllability indices by orthogonal transformations.
 * The staircase form is block upper Hessenberg with blocks determined
 * by rank drops in the sequence B, A*B, A^2*B, ... */
ctrl_result_t ctrl_staircase_form(const ctrl_system_t *sys,
                                   ctrl_decomp_t *staircase);

/* L5: Compute matrix inverse via LU decomposition.
 * Returns 0 on success, -1 if singular. */
int ctrl_matrix_inverse(const double *A, int n, double *Ainv);

/* L5: Compute orthonormal basis for column space via QR.
 * Returns rank of the matrix. */
int ctrl_column_space(const double *M, int rows, int cols,
                       double tol, double *basis);

#endif /* CTRL_DECOMPOSITION_H */
