# Course Dependency Tree — Mini Minimal Realization

## Prerequisites
```
mini-system-modeling (TF, state-space basics)
mini-controllability (controllability matrices, rank tests)
mini-observability (observability matrices, rank tests)
mini-canonical-forms (companion, Jordan, modal forms)
mini-similarity-transform (coordinate transformations)
```

## Internal Dependencies
```
matrix_ops.h → (all .c files)
minimal_realization.h → kalman_decomposition.h
                       hankel_realization.h
                       balanced_realization.h
                       canonical_forms.h
                       gramian.h
```

## Postrequisites
```
mini-pole-placement-observer (uses Kalman decomposition)
mini-kalman-estimation (uses Markov parameters, Gramians)
mini-stochastic-control (uses balanced truncation)
mini-automation-application-systems (uses all above)
```

## Knowledge Flow
1. Linear Algebra (matrix ops) → Foundation
2. State-Space Definitions → System representation
3. Controllability/Observability → Structural properties
4. Kalman Decomposition → Canonical structure
5. Minimal Realization → Order reduction
6. Ho-Kalman → Identification from data
7. Balanced Realization → Moore's algorithm
8. Balanced Truncation → Model order reduction
9. Advanced reduction → Krylov, singular perturbation
