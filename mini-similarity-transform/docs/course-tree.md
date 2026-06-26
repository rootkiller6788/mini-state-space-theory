# Course Tree — mini-similarity-transform

## Prerequisites

### From mini-control-mathematics
- Linear algebra (matrix operations)
- Eigenvalue/eigenvector theory
- Complex analysis basics (poles, stability)

### From mini-system-modeling
- State-space model definition (A,B,C,D)
- Transfer function from state-space

### From mini-time-domain-analysis
- State transition matrix Φ(t) = exp(At)
- Impulse response concepts

## What This Module Provides

### Core Knowledge
1. **Similarity transformations** — coordinate changes in state-space
2. **Invariance properties** — what's preserved under transformation
3. **Canonical forms** — standard representations via similarity
4. **Modal decomposition** — diagonalization and mode analysis
5. **Balanced realizations** — joint controllability/observability
6. **Model reduction** — balanced truncation

## Downstream Dependencies

### mini-pole-placement-observer
- Uses canonical forms for pole placement design
- Observability concepts for observer design

### mini-kalman-estimation
- Gramian concepts for noise covariance
- Balanced realizations for reduced-order Kalman filters

### mini-stochastic-control
- Model reduction for LQG controller design
- Modal analysis for stochastic mode decoupling

### mini-automation-application-systems
- DC motor control (canonical → PID design)
- Flexible structure control (balanced truncation)
- Model reduction for large-scale industrial systems
