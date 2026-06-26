# Course Tree — mini-canonical-forms

Prerequisite dependency tree for canonical forms in control theory.

## Prerequisites (What This Module Depends On)

```
Linear Algebra (matrix ops, eigen, SVD)
    └── Matrix Theory (Jordan, companion, Gramians)
            └── State-Space Theory (A,B,C,D, realization)
                    └── CANONICAL FORMS ← this module

Control Mathematics (0. mini-control-mathematics)
    └── System Modeling (1. mini-system-modeling)
            └── Time-Domain Analysis (2. mini-time-domain-analysis)
                    └── State-Space Theory (6. mini-state-space-theory)
                            └── Canonical Forms ← this module
```

## Internal Knowledge Tree

```
Canonical Forms
├── Similarity Transformation (coordinate change)
│   ├── CCF (controllable canonical form)
│   │   ├── Companion matrix (bottom-row)
│   │   ├── Controllability matrix inversion
│   │   └── Application: Pole placement design
│   ├── OCF (observable canonical form)
│   │   ├── Companion matrix (right-column)
│   │   ├── Observability matrix inversion
│   │   └── Application: Observer design
│   ├── Diagonal Form (distinct eigenvalues)
│   │   ├── Eigenvector matrix T
│   │   └── Application: Decoupled control
│   ├── Modal Form (complex eigenvalues)
│   │   ├── Real Schur decomposition
│   │   └── Application: Flexible structures
│   ├── Jordan Form (general case)
│   │   ├── Generalized eigenvectors
│   │   └── Application: Repeated pole analysis
│   ├── Controller Canonical (MIMO)
│   │   ├── Kronecker invariants
│   │   └── Application: MIMO pole placement
│   ├── Observer Canonical (MIMO)
│   │   └── Application: MIMO observer design
│   ├── Reachability Canonical (Wonham)
│   │   └── Application: Geometric control
│   └── Balanced Realization (Moore)
│       ├── Hankel singular values
│       └── Application: Model reduction
├── Kalman Decomposition
│   ├── Controllable + Observable (minimal)
│   ├── Controllable + Unobservable
│   ├── Uncontrollable + Observable
│   └── Uncontrollable + Unobservable
├── Gramians
│   ├── Controllability Gramian W_c
│   ├── Observability Gramian W_o
│   ├── Lyapunov equation solvers
│   └── Hankel singular values
└── System Norms
    ├── H2 norm (stochastic interpretation)
    ├── H-infinity norm (worst-case gain)
    └── Frequency response analysis
```

## Dependents (What Depends On This Module)

```
Canonical Forms ← this module
└── Pole Placement (7. mini-pole-placement-observer)
    └── Observer Design (7. mini-pole-placement-observer)
        └── LQG Control
            └── Kalman Filtering (8. mini-kalman-estimation)
                └── Stochastic Control (9. mini-stochastic-control)
                    └── Applications (10. mini-automation-application-systems)
```

## L9 Research Frontiers (Documented)

```
Cyber-Physical Systems (CPS)
├── Structural decomposition for attack detection
│   └── Kalman decomposition → identify vulnerable subspaces
├── Data-driven canonical forms
│   └── Eigensystem Realization Algorithm (ERA)
│   └── Subspace State-Space System Identification (N4SID)
├── Time-varying canonical forms
│   └── Frozen-time analysis
│   └── Lyapunov transformations
└── Quantum control canonical forms
    └── Lie algebraic decompositions
    └── Controllability on Lie groups
```

## Learning Path

1. Start with matrix operations (matrix_ops.c)
2. Understand state-space representation (canonical_forms.h)
3. Learn similarity transformation
4. Build CCF and OCF for SISO systems
5. Extend to diagonal and Jordan forms
6. Study controllability/observability tests
7. Learn MIMO forms (controller/observer canonical)
8. Explore balanced realization and model reduction
9. Apply to pole placement and observer design
10. Investigate research frontiers (L9)

