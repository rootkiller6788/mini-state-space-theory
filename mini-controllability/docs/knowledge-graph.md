# Knowledge Graph - mini-controllability

## L1: Definitions (COMPLETE)

| Definition | C Implementation | Lean |
|------------|-----------------|------|
| Controllability (state) | `ctrl_system_t`, `ctrl_result_t` | `IsControllable` |
| Controllability matrix Ctr | `ctrl_matrix_t`, `ctrl_matrix_build()` | `Matrix` struct |
| Controllability Gramian Wc | `ctrl_gramian_t`, `ctrl_gramian_compute()` | theorem stated |
| PBH eigenvector test | `ctrl_pbh_result_t`, `ctrl_pbh_eigenvector_test()` | `hautus_lemma` |
| PBH rank test | `ctrl_pbh_rank_test()` | `pbh_rank_theorem` |
| Kalman decomposition | `ctrl_decomp_t`, `ctrl_kalman_decomposition()` | `kalman_decomposition_theorem` |
| Controller canonical form | `ctrl_canonical_t` | implied |
| Controllability indices | `ctrl_indices_t` | `ControllabilityIndices` |
| Output controllability | `ctrl_output_ctrl_t` | implied |
| Minimum energy control | `ctrl_min_energy_t` | implied |
| Structural controllability | `ctrl_structural_t` | implied |
| Time-varying controllability | `ctrl_gramian_tv_t` | implied |

## L2: Core Concepts (COMPLETE)

| Concept | Implementation |
|---------|---------------|
| State-space duality | `controllability_observability_duality` (Lean) |
| Reachability subspace | `ctrl_column_space()`, Kalman decomposition |
| Feedback invariance | `ctrl_wonham_pole_placement_feasible()` |
| Reachability ellipsoid | `ctrl_reachability_ellipsoid()` |
| Similarity invariance | `controllability_similarity_invariance` (Lean) |
| Reachability vs controllability | `ReachabilityRelation` (Lean) |

## L3: Mathematical Structures (COMPLETE)

| Structure | Implementation |
|-----------|---------------|
| Matrix multiplication | `ctrl_matmul()` |
| Matrix transpose | `ctrl_transpose()` |
| Matrix exponential (Pade) | `ctrl_expm()` |
| Lyapunov equation solver | `ctrl_lyapunov_solve()`, `ctrl_bartels_stewart()` |
| QR decomposition | `ctrl_qr_pivot()`, `ctrl_rank_via_qr()` |
| SVD decomposition | `ctrl_svd_decompose()`, `ctrl_rank_via_svd()` |
| Schur decomposition | `ctrl_schur_decompose()` |
| Cholesky decomposition | `ctrl_cholesky()` |
| Eigenvalue computation | `ctrl_eigenvalues()`, `ctrl_symeig()` |
| LU decomposition | `ctrl_lu_solve()` |
| Nullspace via SVD | `ctrl_nullspace()` |
| Column space via QR | `ctrl_column_space()` |

## L4: Fundamental Laws (COMPLETE)

| Theorem | C Verification | Lean Statement |
|---------|---------------|----------------|
| Kalman rank condition | `ctrl_rank_test()` | `kalman_rank_condition` |
| PBH eigenvector theorem | `ctrl_pbh_eigenvector_test()` | `hautus_lemma` |
| PBH rank theorem | `ctrl_pbh_rank_test()` | `pbh_rank_theorem` |
| Gramian positive definiteness | `ctrl_gramian_test()` | `gramian_positive_definite_iff_controllable` |
| Wonham pole placement | `ctrl_wonham_pole_placement_feasible()` | `wonham_pole_placement` |
| Kalman canonical structure | `ctrl_kalman_decomposition()` | `kalman_decomposition_theorem` |
| Controllability/observability duality | (PBH structure) | `controllability_observability_duality` |
| Cayley-Hamilton lemma | (implicit in rank computation) | `cayley_hamilton_lemma` |
| Similarity invariance | (all decompositions) | `controllability_similarity_invariance` |

## L5: Computational Methods (COMPLETE)

| Algorithm | Implementation |
|-----------|---------------|
| Controllability matrix build | `ctrl_matrix_build()` |
| Rank via QR (Householder) | `ctrl_rank_via_qr()` |
| Rank via SVD (Golub-Reinsch) | `ctrl_rank_via_svd()` |
| SVD decomposition | `ctrl_svd_decompose()` |
| QR with pivoting | `ctrl_qr_pivot()` |
| Gramian via Bartels-Stewart | `ctrl_bartels_stewart()` |
| Discrete Lyapunov solver | `ctrl_dlyap_solve()` |
| Matrix exponential (Pade) | `ctrl_expm()` |
| QR eigenvalue algorithm | `ctrl_eigenvalues()` |
| Jacobi symmetric eigenvalue | `ctrl_symeig()` |
| Kalman decomposition algorithm | `ctrl_kalman_decomposition()` |
| Controller canonical form | `ctrl_controller_canonical_form()` |
| Staircase form (MIMO) | `ctrl_staircase_form()` |
| Controllability indices | `ctrl_controllability_indices()` |
| Minimum energy control | `ctrl_minimum_energy()` |
| Reachability ellipsoid | `ctrl_reachability_ellipsoid()` |
| LU solve with pivoting | `ctrl_lu_solve()` |
| Cholesky decomposition | `ctrl_cholesky()` |

## L6: Canonical Systems (COMPLETE)

| System | Implementation | Example |
|--------|---------------|---------|
| Double integrator | `ctrl_double_integrator_check()` | `examples/example_double_integrator.c` |
| Inverted pendulum | `ctrl_inverted_pendulum_check()` | `examples/example_inverted_pendulum.c` |
| DC motor | `ctrl_dc_motor_check()` | (in test suite) |

## L7: Applications (PARTIAL - 3/5)

| Application | Implementation | Keyword |
|-------------|---------------|---------|
| Satellite attitude (NASA GNC) | `ctrl_satellite_attitude_check()` | NASA, Apollo |
| Quadrotor hover (Stanford) | `ctrl_quadrotor_hover_check()` | Quadrotor |
| Two-tank process (Cambridge) | `ctrl_two_tank_check()` | process |
| Autonomous vehicle steering | (deferred) | Tesla |
| Industrial robot arm | (deferred) | manipulator |

## L8: Advanced Topics (PARTIAL - 2/4)

| Topic | Implementation |
|-------|---------------|
| Time-varying Gramian | `ctrl_gramian_time_varying()` |
| Structural controllability | `ctrl_structural_controllability()` |
| Nonlinear controllability (Lie) | (deferred) |
| Multi-agent consensus | (deferred) |

## L9: Research Frontiers (PARTIAL - documented)

| Topic | Status |
|-------|--------|
| Cyber-physical system controllability | Documented |
| Quantum control | Documented |
| Safe RL control verification | Documented |
| Autonomous L4 operation | Documented |
