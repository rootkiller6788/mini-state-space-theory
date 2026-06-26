# Course Tree: mini-state-space-models

## Prerequisite Knowledge

This module depends on:

```
mini-control-mathematics/
├── mini-linear-algebra        → Matrix operations, norms, decompositions
├── mini-complex-analysis       → Frequency response, pole-zero concepts
└── mini-differential-equations → ODE solutions, stability concepts

mini-system-modeling/
├── mini-transfer-function      → Transfer function representation
└── mini-mechanical-systems     → Physical modeling (DC motor, pendulum)
```

## Dependency Relationship

```
                    ┌─────────────────────────┐
                    │ mini-state-space-models  │ ← THIS MODULE
                    └────────────┬────────────┘
                                 │
          ┌──────────────────────┼──────────────────────┐
          │                      │                      │
          ▼                      ▼                      ▼
┌─────────────────┐   ┌─────────────────┐   ┌─────────────────┐
│ mini-controll-  │   │ mini-observ-    │   │ mini-similarity-│
│ ability         │   │ ability         │   │ transform       │
└────────┬────────┘   └────────┬────────┘   └────────┬────────┘
         │                     │                      │
         └─────────────────────┼──────────────────────┘
                               │
                               ▼
                    ┌─────────────────────┐
                    │ mini-state-feedback  │
                    │ mini-output-feedback │
                    └──────────┬──────────┘
                               │
                               ▼
                    ┌─────────────────────┐
                    │ mini-canonical-forms│
                    │ mini-minimal-realiz.│
                    └─────────────────────┘
```

## What This Module Provides to Downstream

| Downstream Module | What It Uses From Here |
|-------------------|----------------------|
| mini-controllability | `ss_controllability_matrix`, `gram_controllability_ct`, `matrix_rank` |
| mini-observability | `ss_observability_matrix`, `gram_observability_ct`, `matrix_rank` |
| mini-similarity-transform | `matrix_inv`, similarity transformation formula |
| mini-state-feedback | Full `StateSpace` type, eigenvalue computation, Lyapunov |
| mini-output-feedback | State-space interconnections (series, parallel, feedback) |
| mini-canonical-forms | Canonical form constructors, modal decomposition |
| mini-minimal-realization | Kalman decomposition, Hankel matrix, balanced truncation |
| mini-pole-placement-observer | State-space model, controllability, matrix operations |
| mini-kalman-estimation | Discrete state-space, matrix exponential, Lyapunov equation |
| mini-stochastic-control | State-space with noise, Gramians, Riccati equation |

## Knowledge Prerequisites Checklist

Before studying this module, the student should understand:

- [ ] Linear algebra: matrix multiplication, inverse, determinant, eigenvalues
- [ ] Ordinary differential equations: first-order systems, exponential solution
- [ ] Complex numbers: magnitude, phase, complex arithmetic
- [ ] Transfer functions: poles, zeros, stability, frequency response (Bode)
- [ ] Basic physics: Newton's laws, Kirchhoff's laws (for examples)
