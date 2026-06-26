# Course Tree — mini-observability

## Prerequisite Dependency Graph

```
mini-control-mathematics (L3: linear algebra, complex analysis)
    └── mini-system-modeling (L1: state-space definitions)
        └── mini-state-space-theory/
            ├── mini-state-space-models (A,B,C,D)
            ├── mini-similarity-transform (T, T^{-1})
            ├── mini-controllability (duality prerequisite)
            ├── mini-observability ← THIS MODULE
            │   ├── mini-canonical-forms
            │   ├── mini-minimal-realization
            │   └── mini-output-feedback
            └── mini-state-feedback
                └── mini-pole-placement-observer
                    └── mini-kalman-estimation
                        └── mini-stochastic-control
```

## Within-Module Prerequisites

```
observability_core.h        ← foundation (all modules depend on this)
    ├── observability_matrix.h   ← builds on core + linear algebra
    ├── observability_gramian.h  ← builds on core + Lyapunov solver
    ├── observability_pbh.h      ← builds on core + eigenvalues
    ├── observability_decomposition.h ← builds on core + matrix + pbh
    └── observability_nonlinear.h    ← builds on core + Lie derivatives

Dependency chain:
  core → {matrix, gramian, pbh} → decomposition
  core → nonlinear (independent)
```

## Knowledge Prerequisites

| Prerequisite | Module | Needed For |
|-------------|--------|-----------|
| Matrix multiplication | mini-control-mathematics | Observability matrix |
| Eigenvalue decomposition | mini-control-mathematics | PBH test, detectability |
| Lyapunov equation | mini-control-mathematics | Gramian computation |
| SVD | mini-control-mathematics | Kalman decomposition |
| State-space models | mini-state-space-models | All observability analysis |
| Controllability | mini-controllability | Duality verification |
