# mini-state-space-models

**State-Space Models for Control Theory**

Module in the mini-automation-theory framework. Implements state-space representation, analysis, and computation for linear time-invariant (LTI) systems (L1-L9).

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (Matrix, StateSpace, StateVector, EigenDecomp, TransferFunction, SystemResponse types)
- **L2 Core Concepts**: Complete (State transition matrix, step/impulse response, transfer function, frequency response)
- **L3 Math Structures**: Complete (Matrix algebra, LU/QR/Cholesky/Schur decompositions, Kronecker products)
- **L4 Fundamental Theorems**: Complete (Lyapunov stability, eigenvalue analysis, Cayley-Hamilton via Faddeev-Leverrier, controllability/observability)
- **L5 Algorithms**: Complete (RK4 simulation, matrix exponential Pade, ZOH/Tustin discretization, series/parallel/feedback interconnections)
- **L6 Canonical Problems**: Complete (DC motor, inverted pendulum, mass-spring-damper)
- **L7 Applications**: Complete (DC motor control, vehicle suspension, inverted pendulum stabilization)
- **L8 Advanced Topics**: Partial (Balanced truncation, matrix logarithm/square root, Hankel singular values)
- **L9 Research Frontiers**: Partial (documented only)

**Score**: 16/18 (COMPLETE threshold: >=16/18 with L1!=Missing, L4!=Missing)

**include/ + src/ lines (C/H): >= 3000** (exceeds 3000 minimum)

## Core Definitions

| Definition | Type | Header |
|------------|------|--------|
| Dynamic Matrix | `Matrix` (dense row-major) | ss_model.h |
| State-Space Model | `StateSpace` (A,B,C,D + dimensions) | ss_model.h |
| State Vector | `StateVector` | ss_model.h |
| Eigenvalue Decomposition | `EigenDecomp` (ComplexEigenvalue array) | ss_model.h |
| System Response | `SystemResponse` (time, output, state trajectories) | ss_model.h |
| Transfer Function | `TransferFunction` (num/den polynomials) | ss_model.h |
| Frequency Response | `FrequencyPoint` (magnitude, phase) | ss_model.h |

## Core Theorems

| Theorem | Formula | Implementation |
|---------|---------|----------------|
| State Equation Solution | x(t) = exp(At)*x0 + ∫exp(A(t-τ))*B*u(τ)dτ | ss_transition_matrix, ss_simulate_rk4 |
| Transfer Function from SS | G(s) = C*(sI-A)^{-1}*B + D | ss_to_tf (Faddeev-Leverrier) |
| Lyapunov Stability (Indirect) | Re(λ_i) < 0 ⇔ asymptotically stable | ss_is_stable_ct |
| Lyapunov Equation | A*P + P*A' + Q = 0 | ss_lyapunov_ct |
| Controllability (Kalman) | rank([B, AB, ..., A^{n-1}B]) = n | ss_controllability_matrix |
| Observability (Kalman) | rank([C; CA; ...; CA^{n-1}]) = n | ss_observability_matrix |
| Cayley-Hamilton | p(A) = 0 for characteristic polynomial p | matrix_poly |
| Matrix Exponential | exp(A) via scaling-and-squaring Pade | matrix_exp (Higham 2005) |
| QR Algorithm | Eigenvalues via Francis QR iteration | eigen_decomp |
| ZOH Discretization | Ad=exp(A*Ts), Bd=∫exp(Aτ)B dτ | ss_c2d_zoh |

## Core Algorithms

1. Matrix exponential via scaling-and-squaring with Pade (6,6) approximant (Higham 2005, 2009)
2. Eigenvalue computation via Hessenberg reduction + QR iteration with Wilkinson shifts (Francis 1961)
3. LU decomposition with partial pivoting for solving linear systems and matrix inverse
4. QR decomposition via Householder reflections for least squares
5. Cholesky decomposition for symmetric positive definite matrices
6. Kronecker product approach for Lyapunov and Sylvester equations
7. Faddeev-Leverrier algorithm for transfer function computation from state-space
8. RK4 (4th-order Runge-Kutta) for continuous-time simulation
9. Zero-Order Hold and Tustin (bilinear) discretization methods
10. Series, parallel, and feedback interconnections of state-space systems

## Classic Problems Solved

1. **DC Motor Analysis** (ex_dc_motor.c): 2nd-order electromechanical model with stability analysis, transfer function computation, step response simulation, and discrete-time conversion.
2. **Inverted Pendulum** (ex_inverted_pendulum.c): 4th-order unstable system - eigenvalue analysis, controllability/observability assessment, open-loop impulse response.
3. **Mass-Spring-Damper** (ex_mass_spring.c): 2nd-order mechanical system with natural frequency/damping analysis, time-domain specifications (rise time, settling time, overshoot), Bode plot points, and discretization comparison.

## Course Alignment

This module covers the common core of state-space theory from:

| School | Courses | Topic Focus |
|--------|---------|-------------|
| **MIT** | 6.241 Dynamic Systems & Control, 6.302 Feedback Systems | Matrix exponential, Lyapunov, canonical forms |
| **Stanford** | ENGR 207B Linear Control Systems, ENGR 209A Nonlinear | Controllability, observability, state feedback |
| **Berkeley** | ME 232 Advanced Control, EE 221A Linear Systems | Minimal realization, balanced truncation |
| **Caltech** | CDS 110/210 Introduction to Control | State-space fundamentals, simulation |
| **ETH** | 151-0555 Linear System Theory, 151-0563 Robust | Numerical methods, matrix functions |
| **Cambridge** | 3F2 Systems & Control, 4F2 Robust | State-space to transfer function |
| **Georgia Tech** | ECE 6550 Nonlinear, AE 6530 Optimal | Discretization, system interconnections |
| **Purdue** | ECE 602 Lumped Systems, ME 675 Multivariable | Gramians, balanced realization |
| **Tsinghua** | Modern Control Theory (现代控制理论) | Full state-space theory coverage |

Textbooks: Chen (1999), Kailath (1980), Ogata (2010), Golub & Van Loan (2013), Higham (2008)

## Build & Test

```bash
make all        # Compile all object files
make test       # Run comprehensive test suite (60+ tests)
make examples   # Build all example executables
make clean      # Remove build artifacts
```

## File Structure

```
mini-state-space-models/
├── Makefile              # GCC build system
├── README.md             # This file
├── include/
│   ├── ss_model.h        # Core types and operations (Matrix, StateSpace, etc.)
│   ├── ss_matrix.h       # Advanced matrix algorithms (QR, Cholesky, Gramians)
│   ├── ss_solve.h        # State equation solvers (RK4, Euler, discrete)
│   ├── ss_analysis.h     # Stability, structural analysis
│   └── ss_convert.h      # Conversions (C2D/D2C, SS↔TF, similarity)
├── src/
│   ├── ss_matrix.c       # Matrix operations, decompositions, eigenvalues
│   ├── ss_model.c        # State-space models, simulation, interconnections
│   └── ss_analysis.c     # Stability, controllability, observability analysis
├── tests/
│   └── test_runner.c     # Comprehensive test suite
├── examples/
│   ├── ex_dc_motor.c     # DC motor modeling and analysis
│   ├── ex_inverted_pendulum.c  # Inverted pendulum on cart
│   └── ex_mass_spring.c  # Mass-spring-damper system
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```
