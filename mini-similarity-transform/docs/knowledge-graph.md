# Knowledge Graph — mini-similarity-transform

## L1: Definitions

| Entry | Status | Location |
|-------|--------|----------|
| Matrix type (dense, row-major) | ✅ Complete | `include/similarity_transform.h` typedef Matrix |
| State-space model (A,B,C,D) | ✅ Complete | `include/similarity_transform.h` typedef SSModel |
| Similarity transformation: x = T z | ✅ Complete | `src/similarity_transform.c` ss_similarity_transform() |
| A_tilde = T A T^{-1} | ✅ Complete | `src/similarity_transform.c` |
| B_tilde = T B | ✅ Complete | `src/similarity_transform.c` |
| C_tilde = C T^{-1} | ✅ Complete | `src/similarity_transform.c` |
| D_tilde = D (invariant) | ✅ Complete | `src/similarity_transform.c` |
| Markov parameters h_k = C A^{k-1} B | ✅ Complete | `src/similarity_transform.c` ss_markov_parameters() |
| Controllability matrix | ✅ Complete | `src/similarity_transform.c` ss_controllability_matrix() |
| Observability matrix | ✅ Complete | `src/similarity_transform.c` ss_observability_matrix() |
| Controller canonical form | ✅ Complete | `include/canonical_forms.h` |
| Observer canonical form | ✅ Complete | `include/canonical_forms.h` |
| Modal decomposition A = V Λ V^{-1} | ✅ Complete | `include/modal_decomposition.h` |
| Controllability Gramian W_c | ✅ Complete | `include/balancing_transform.h` |
| Observability Gramian W_o | ✅ Complete | `include/balancing_transform.h` |
| Hankel singular values | ✅ Complete | `include/balancing_transform.h` |
| Balanced realization | ✅ Complete | `include/balancing_transform.h` |
| Canonical form types | ✅ Complete | `include/canonical_forms.h` CanonicalFormType |

## L2: Core Concepts

| Entry | Status | Location |
|-------|--------|----------|
| Equivalence classes of realizations | ✅ Complete | `src/similarity_transform.c` ss_compute_transformation() |
| Invariance of I/O behavior | ✅ Complete | `src/invariance_verification.c` |
| Coordinate-free system properties | ✅ Complete | `src/invariance_verification.c` |
| Modal coordinates | ✅ Complete | `src/modal_decomposition.c` |
| Decoupling via diagonalization | ✅ Complete | `src/modal_decomposition.c` modal_decoupled_system() |
| Balanced coordinates | ✅ Complete | `src/balancing_transform.c` balanced_realization() |
| Model order reduction | ✅ Complete | `src/balancing_transform.c` balanced_truncation() |
| Mode controllability/observability | ✅ Complete | `src/modal_decomposition.c` |

## L3: Mathematical Structures

| Entry | Status | Location |
|-------|--------|----------|
| Linear algebra (dense matrices) | ✅ Complete | `src/similarity_transform.c` matrix_* functions |
| LU decomposition | ✅ Complete | `src/similarity_transform.c` lu_decompose() |
| Eigenvalue problem | ✅ Complete | `src/similarity_transform.c` matrix_eigenvalues() |
| Eigenvector computation | ✅ Complete | `src/modal_decomposition.c` eigenvector_real() |
| Matrix exponential | ✅ Complete | `src/similarity_transform.c` matrix_exponential() |
| Kronecker sum for Lyapunov | ✅ Complete | `src/balancing_transform.c` lyapunov_solve() |
| QR algorithm (Hessenberg + shifts) | ✅ Complete | `src/similarity_transform.c` |
| Participation factors | ✅ Complete | `src/modal_decomposition.c` |

## L4: Fundamental Laws/Theorems

| Entry | Status | Location |
|-------|--------|----------|
| Eigenvalue invariance theorem | ✅ Complete | `src/similarity_transform.c` ss_verify_eigenvalue_invariance() |
| Transfer function invariance | ✅ Complete | `src/similarity_transform.c` ss_verify_transfer_function_invariance() |
| Markov parameter invariance | ✅ Complete | `src/invariance_verification.c` verify_markov_invariance() |
| Controllability rank invariance | ✅ Complete | `src/similarity_transform.c` |
| Observability rank invariance | ✅ Complete | `src/similarity_transform.c` |
| Characteristic polynomial invariance | ✅ Complete | `src/invariance_verification.c` |
| H2 norm invariance | ✅ Complete | `src/invariance_verification.c` |
| PBH controllability test | ✅ Complete | `src/canonical_forms.c` |
| PBH observability test | ✅ Complete | `src/canonical_forms.c` |
| Kalman decomposition theorem | ✅ Complete | `src/canonical_forms.c` canonical_kalman_decomposition() |
| Balanced truncation error bound | ✅ Complete | `src/balancing_transform.c` balanced_truncation_error_bound() |
| Moore's balancing theorem | ✅ Complete | `src/balancing_transform.c` |
| Cayley-Hamilton (via char poly) | ✅ Complete | `src/canonical_forms.c` characteristic_polynomial() |

## L5: Computational Methods

| Entry | Status | Location |
|-------|--------|----------|
| QR algorithm for eigenvalues | ✅ Complete | `src/similarity_transform.c` matrix_eigenvalues() |
| Inverse iteration for eigenvectors | ✅ Complete | `src/modal_decomposition.c` |
| LU decomposition with pivoting | ✅ Complete | `src/similarity_transform.c` |
| Gauss-Jordan inverse | ✅ Complete | `src/similarity_transform.c` matrix_inverse() |
| Linear system solver | ✅ Complete | `src/similarity_transform.c` matrix_solve() |
| Matrix exponential (scaling+squaring) | ✅ Complete | `src/similarity_transform.c` |
| Lyapunov equation solver | ✅ Complete | `src/balancing_transform.c` lyapunov_solve() |
| Faddeev-LeVerrier (char poly) | ✅ Complete | `src/canonical_forms.c` |
| Hankel singular value computation | ✅ Complete | `src/balancing_transform.c` |
| Hessenberg reduction | ✅ Complete | `src/similarity_transform.c` |
| Gram-Schmidt orthogonalization | ✅ Complete | `src/canonical_forms.c` (staircase) |
| Balanced transformation (Moore/Laub) | ✅ Complete | `src/balancing_transform.c` |

## L6: Canonical Systems

| Entry | Status | Location |
|-------|--------|----------|
| DC motor diagonalization | ✅ Complete | `examples/example_diagonalization.c` |
| Mass-spring-damper canonical forms | ✅ Complete | `examples/example_canonical.c` |
| Flexible structure balancing | ✅ Complete | `examples/example_balancing.c` |
| Companion matrix construction | ✅ Complete | `src/canonical_forms.c` |

## L7: Applications

| Entry | Status | Location |
|-------|--------|----------|
| Flexible structure control (NASA/Boeing) | ✅ Complete | `examples/example_balancing.c` |
| DC motor control (Tsinghua/Toyota) | ✅ Complete | `examples/example_diagonalization.c` |
| Model order reduction for large systems | ✅ Complete | `src/balancing_transform.c` |

## L8: Advanced Topics

| Entry | Status | Location |
|-------|--------|----------|
| Balanced truncation (H-infinity bound) | ✅ Complete | `src/balancing_transform.c` |
| Lyapunov equation (Kronecker method) | ✅ Complete | `src/balancing_transform.c` |
| Modal participation factors | ✅ Complete | `src/modal_decomposition.c` |
| PBH eigenvector tests | ✅ Complete | `src/canonical_forms.c` |

## L9: Research Frontiers

| Entry | Status |
|-------|--------|
| Data-driven balanced truncation (POD/BPOD) | ✅ Documented |
| Randomized SVD for large-scale balancing | ✅ Documented |
| Structure-preserving model reduction | ✅ Documented |
