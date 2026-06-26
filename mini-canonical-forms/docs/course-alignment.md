# Course Alignment — mini-canonical-forms

Nine-school reference curriculum mapping for canonical forms.

## MIT — 6.241 Dynamic Systems & Control

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| State-space representation | L1: state_space_t definition | ✅ |
| Similarity transformations | L4: ss_similarity_transform | ✅ |
| CCF and OCF | L5: ss_to_controllable/observable_canonical | ✅ |
| Controllability/Observability | L5: Kalman rank + PBH tests | ✅ |
| Jordan form | L5: ss_jordan_decomposition | ✅ |
| Kalman decomposition | L4: ss_kalman_decomposition | ✅ |

## Stanford — ENGR207B Linear Control Systems

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| State feedback design | L7: ex_pole_place.c example | ✅ |
| Observer design | L5: OCF as dual of CCF | ✅ |
| Separation principle | L4: documented in knowledge-graph | ✅ |
| MIMO canonical forms | L5: Controller/observer canonical (Luenberger) | ✅ |
| Balanced realization | L5: ss_to_balanced_realization | ✅ |

## Berkeley — ME232 Advanced Control

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| Controllability Gramian | L3/L6: controllability_gramian | ✅ |
| Observability Gramian | L3/L6: observability_gramian | ✅ |
| Balanced truncation | L8: ss_balanced_truncation | ✅ |
| Hankel singular values | L3: hankel_singular_values | ✅ |
| Minimal realization | L5: ss_is_minimal, ss_mcmillan_degree | ✅ |

## Caltech — CDS 212 Robust Control

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| Real Schur form | L5: matrix_schur_decompose | ✅ |
| Lyapunov equations | L5: lyapunov_solve_ct/dt | ✅ |
| H-infinity norm | L7: ss_hinf_norm (basic) | ⚠️ |
| Structured uncertainty | L8: not implemented | ❌ |

## ETH — 151-0555 Linear Systems Theory

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| Jordan canonical form | L5: ss_jordan_decomposition | ✅ |
| Controller canonical form | L5: ss_to_controller_canonical | ✅ |
| Kronecker invariants | L5: ss_controllability_indices | ✅ |
| Geometric approach | L7: controllable/unobservable subspaces | ✅ |

## Cambridge — 3F2 Systems & Control

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| CCF for pole placement | L7: ex_pole_place.c | ✅ |
| Transfer function realization | L5: tf_to_controllable/observable_canonical | ✅ |
| Stability analysis | L7: ss_is_stable_ct, damping ratio | ✅ |
| Root-locus via state-space | L5: eigenvalue computation | ✅ |

## Georgia Tech — ECE 6550 Nonlinear Systems

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| Feedback linearization | L8: documented in course-tree | ⚠️ |
| Controllability distribution | L8: not implemented | ❌ |
| Nonlinear canonical forms | L9: future work | ❌ |

## Purdue — ECE 602 Lumped Systems

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| MIMO realization theory | L5: controller/observer canonical (MIMO) | ✅ |
| McMillan degree | L5: ss_mcmillan_degree | ✅ |
| Transmission zeros | L5: ss_transmission_zeros | ✅ |
| Rosenbrock system matrix | L5: PBH test | ✅ |

## Tsinghua — Modern Control Theory

| Topic | Canonical Form Connection | Status |
|-------|--------------------------|--------|
| CCF and OCF | L5: core implementations | ✅ |
| Diagonal/Modal forms | L5: ss_to_diagonal/modal_canonical | ✅ |
| Kalman decomposition | L4: ss_kalman_decomposition | ✅ |
| State feedback design | L7: pole placement example | ✅ |
| Observer design | L5: OCF framework | ✅ |

## Legend
- ✅ Complete implementation
- ⚠️ Partial / basic implementation
- ❌ Not yet implemented

