# Course Tree — mini-output-feedback

## Prerequisites
```
mini-control-mathematics (complex analysis, Laplace)
  └─> mini-system-modeling (transfer functions, block diagrams)
       └─> mini-time-domain-analysis (step response, stability)
            └─> mini-state-space-models (SSModel, matrix operations) [sibling]
                 └─> mini-controllability (controllability matrix, stabilizability) [sibling]
                      └─> mini-observability (observability matrix, detectability) [sibling]
                           └─> **mini-output-feedback** ◄ YOU ARE HERE
                                ├─> mini-pole-placement-observer
                                ├─> mini-kalman-estimation
                                └─> mini-stochastic-control
```

## Knowledge Dependencies
- **Matrix algebra** → All implementations
- **Eigenvalue computation** → Stability analysis, Lyapunov/ARE solvers
- **Controllability** → LQR design, state feedback
- **Observability** → Observer design, Kalman filter
- **Lyapunov stability** → Lyapunov solver, stability verification
- **ARE theory** → LQR, Kalman filter, H∞ synthesis

## Output Knowledge (feeds into)
- **Pole placement observer** (module 7): Builds on observer theory
- **Kalman estimation** (module 8): Extends to time-varying, nonlinear cases
- **Stochastic control** (module 9): LQG with full stochastic theory
- **Automation applications** (module 10): Applied control systems
