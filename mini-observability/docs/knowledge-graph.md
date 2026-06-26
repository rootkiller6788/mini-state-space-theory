# Knowledge Graph — mini-observability

## L1: Definitions

| # | Concept | Definition | C Implementation | Header |
|---|---------|-----------|------------------|--------|
| 1 | State-Space Model | dx/dt=Ax+Bu, y=Cx+Du | `StateSpace` struct | observability_core.h |
| 2 | Observability Matrix | O=[C;CA;...;CA^{n-1}] | `ObsvMatrix` struct | observability_core.h |
| 3 | Observability Gramian | Wo=∫e^{A^T t}C^TCe^{At}dt | `ObsvGramian` struct | observability_core.h |
| 4 | PBH Test | rank([λI-A;C])=n ∀λ | `PBHResult` struct | observability_core.h |
| 5 | Kalman Decomposition | Observable/unobs subsystem separation | `KalmanDecomp` struct | observability_core.h |
| 6 | Observer Gain | L for A-LC dynamics | `ObserverGain` struct | observability_core.h |
| 7 | Detectability | Unobs modes must be stable | `DetectabilityResult` struct | observability_core.h |
| 8 | Functional Observer | Reduced-order Luenberger observer | `FunctionalObserver` struct | observability_core.h |
| 9 | Lie Derivative | L_f h = ∇h·f (nonlinear) | `LieDerivativeResult` struct | observability_nonlinear.h |
| 10 | Nonlinear Observability | Hermann-Krener codistribution | `NonlinearObsvResult` struct | observability_nonlinear.h |

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Observability rank condition | `obsv_check_kalman_rank()` |
| 2 | Duality (obs ↔ ctr) | `obsv_duality_verify()` |
| 3 | Detectability | `detectability_check()` |
| 4 | Output injection | `output_injection()` (demo) |
| 5 | Separation principle | Observer + state feedback |
| 6 | Degree of observability | `obsv_degree()` |
| 7 | Observability index | `obsv_index()` |
| 8 | Sensor placement | `sensor_selection()` (demo) |

## L3: Mathematical Structures

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Linear algebra (rank, inverse, solve) | `matrix_rank()`, `mat_inverse()`, `linear_solve()` |
| 2 | QR decomposition | `qr_decomp_pivot()` |
| 3 | SVD decomposition | `svd_decompose()` |
| 4 | Eigenvalue decomposition | `eigen_decompose()` |
| 5 | Lyapunov equation solver | `lyapunov_solve()` |
| 6 | Nullspace computation | `nullspace_basis()` |
| 7 | Gram-Schmidt orthogonalization | `gram_schmidt()` |
| 8 | Lie derivative calculus | `lie_derivative()` |

## L4: Fundamental Theorems

| # | Theorem | Statement | Verification |
|---|---------|-----------|-------------|
| 1 | Kalman Rank Condition (1960) | (A,C) observable iff rank(O)=n | `obsv_check_kalman_rank()` |
| 2 | PBH Rank Test (Hautus 1969) | rank([λI-A;C])=n ∀λ∈σ(A) | `pbh_test()` |
| 3 | PBH Eigenvector Test | Ax=λx, Cx=0 ⇒ x=0 | `pbh_eigenvector_test()` |
| 4 | Duality Theorem | (A,C) obs ⇔ (A^T,C^T) ctr | `obsv_duality_verify()` |
| 5 | Gramian Rank Equivalence | rank(Wo)=rank(O) (stable A) | `obsv_gramian_is_observable()` |
| 6 | Detectability Condition | ∃L: A-LC stable iff all unobs λ stable | `detectability_check()` |
| 7 | Kalman Decomposition Theorem (1962) | Observable/unobs subsystem separation | `kalman_observability_decomp()` |
| 8 | Hermann-Krener Theorem (1977) | dim(Ω)=n ⇒ locally weakly observable | `hermann_krener_test()` |

## L5: Algorithms/Methods

| # | Algorithm | Complexity | Implementation |
|---|-----------|-----------|---------------|
| 1 | Observability matrix construction | O(p·n³) | `obsv_matrix_build()` |
| 2 | Gramian via Lyapunov (Bartels-Stewart) | O(n³) | `obsv_gramian_compute()` |
| 3 | Finite-horizon Gramian (Simpson) | O(N·n³) | `obsv_gramian_finite()` |
| 4 | Empirical Gramian (perturbation) | O(N·n²) | `obsv_gramian_empirical()` |
| 5 | PBH test via eigenvalue decomposition | O(n³) | `pbh_test()` |
| 6 | Kalman decomposition via SVD | O(n³) | `kalman_observability_decomp()` |
| 7 | Observer gain via Ackermann (dual) | O(n³) | `observer_gain_design()` |
| 8 | Functional observer design | O(n³) | `functional_observer_design()` |
| 9 | Lie derivative computation | O(n³) | `lie_derivative()` |
| 10 | Nonlinear observability codistribution | O(n³) | `lie_observability_codistribution()` |

## L6: Canonical Systems

| # | System | States | Demo/Example |
|---|--------|--------|-------------|
| 1 | Inverted pendulum | θ, θ̇ | `build_inverted_pendulum()` in demo, test |
| 2 | DC motor | i_a, ω | `build_dc_motor()` in demo, test |
| 3 | Satellite attitude | θ, ω, b_gyro | `example_satellite_attitude.c` |
| 4 | Vehicle lateral dynamics | v_y, r | `example_vehicle_state.c` |
| 5 | Multi-room thermal system | T_1..T_n | `build_thermal_system()` in demo |
| 6 | Mass-spring-damper chain | x_i, v_i | `build_msd_chain()` in demo |
| 7 | Power system (3-bus) | δ_i, ω_i | `example_power_system.c` |

## L7: Applications

| # | Application | Context | Reference |
|---|------------|---------|-----------|
| 1 | Satellite GNC | Star tracker + gyro + magnetometer observability | NASA Apollo, GPS III, Mars orbiter |
| 2 | Automotive ESP/autonomous driving | Vehicle lateral state estimation | Toyota, Tesla Autopilot |
| 3 | Smart grid PMU placement | Power system state estimation observability | ISO New England, IEEE 118-bus |

## L8: Advanced Topics

| # | Topic | Status |
|---|-------|--------|
| 1 | Nonlinear observability (Lie derivatives) | Implemented: `hermann_krener_test()` |
| 2 | Empirical Gramian for nonlinear systems | Implemented: `nonlin_empirical_gramian()` |
| 3 | Observability singularity detection | Implemented: `nonlin_obsv_find_singularities()` |
| 4 | Functional observer design | Implemented: `functional_observer_design()` |
| 5 | Staircase algorithm (Van Dooren) | Implemented: `obsv_staircase()` |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Quantum observability | Documented only |
| 2 | Networked/cyber-physical observability | Documented only |
| 3 | Data-driven observability (Koopman) | Documented only |
