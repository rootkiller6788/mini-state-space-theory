# Course Tree - mini-controllability

## Prerequisites

This module depends on foundational knowledge from earlier modules:

```
mini-controllability
  |
  +-- 0. mini-control-mathematics
  |     +-- Linear algebra (matrices, rank, eigenvalues)
  |     +-- Ordinary differential equations
  |     +-- Laplace transforms
  |
  +-- 1. mini-system-modeling
  |     +-- State-space representation
  |     +-- Transfer function to state-space conversion
  |
  +-- 2. mini-time-domain-analysis
  |     +-- State transition matrix
  |     +-- Matrix exponential
  |
  +-- 6. mini-state-space-theory/mini-state-space-models
        +-- LTI system definitions
        +-- Coordinate transformations
```

## Internal Dependency Graph

```
ctrl_system_t (L1 typedef)
  |
  +-> ctrl_matrix_build() [L1, L5]
  |     +-> ctrl_matmul() [L3]
  |
  +-> ctrl_rank_test() [L4]
  |     +-> ctrl_rank_via_qr() [L5]
  |     +-> ctrl_rank_via_svd() [L5]
  |           +-> ctrl_svd_decompose() [L5]
  |
  +-> ctrl_gramian_compute() [L3]
  |     +-> ctrl_expm() [L3]
  |     +-> ctrl_bartels_stewart() [L5]
  |     +-> ctrl_schur_decompose() [L5]
  |     +-> ctrl_dlyap_solve() [L3]
  |
  +-> ctrl_pbh_rank_test() [L4]
  |     +-> ctrl_eigenvalues() [L5]
  |     +-> ctrl_pbh_test_at_eigenvalue() [L4]
  |           +-> ctrl_rank_via_svd() [L5]
  |
  +-> ctrl_pbh_eigenvector_test() [L4]
  |     +-> ctrl_left_eigenvectors() [L5]
  |     +-> ctrl_nullspace() [L5]
  |
  +-> ctrl_kalman_decomposition() [L4, L5]
  |     +-> ctrl_column_space() [L5]
  |     +-> ctrl_matrix_inverse() [L5]
  |
  +-> ctrl_controller_canonical_form() [L5]
  |     +-> ctrl_matrix_inverse() [L5]
  |
  +-> ctrl_minimum_energy() [L5]
  |     +-> ctrl_gramian_compute() [L3]
  |     +-> ctrl_expm() [L3]
  |
  +-> Application checks (L6, L7)
        +-> ctrl_system_alloc() [L1]
        +-> ctrl_rank_test() [L4]
```

## Downstream Dependencies

This module provides foundations for:
- **mini-observability**: Duality principle (L4 theorem)
- **mini-pole-placement-observer**: Wonham theorem application
- **mini-kalman-estimation**: Gramian ↔ covariance duality
- **mini-stochastic-control**: Controllability under uncertainty
- **mini-automation-application-systems**: Satellite, quadrotor, process apps
