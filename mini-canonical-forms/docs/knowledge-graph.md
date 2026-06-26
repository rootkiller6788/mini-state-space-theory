# Knowledge Graph — mini-canonical-forms

## L1: Definitions (Complete)
- state_space_t: {A,B,C,D} quadruple representing LTI system dynamics
- transfer_function_t: SISO rational transfer function
- matrix_t: Dense double matrix (row-major)
- canonical_form_type_t: Enum {CCF, OCF, Jordan, Diagonal, Controller, Observer, Reachability, Modal, Balanced, Kalman}
- companion_orientation_t: Enum {Right, Left, Top, Bottom}
- jordan_block_t: Single Jordan block {lambda, lambda_imag, block_size}
- jordan_decomposition_t: Full decomposition {blocks, num_blocks, total_dim, T}
- controllability_result_t: {is_controllable, rank, ctrl_matrix}
- observability_result_t: {is_observable, rank, obs_matrix}
- kalman_decomposition_t: {n_co, n_co_, n_c_o, n_c_o_, T}

## L2: Core Concepts (Complete)
- Controllability — ability to drive state to origin
- Observability — ability to reconstruct state from output
- Similarity transformation — coordinate change preserving I/O map
- Duality — controllability of (A,B) iff observability of (A^T,B^T)
- Minimal realization — controllable + observable
- State feedback — u = -Kx changes dynamics to A-BK
- System equivalence — same transfer function under similarity transform
- Invariant zeros — transmission zeros invariant under similarity/feedback

## L3: Mathematical Structures (Complete)
- Companion matrix — bottom-row, right-column, top-row, left-column forms
- Jordan block — nilpotent super-diagonal structure
- Kronecker invariants — controllability/observability indices
- Controllability matrix C = [B, AB, ..., A^{n-1}B]
- Observability matrix O = [C; CA; ...; CA^{n-1}]
- Controllability Gramian W_c = integral(e^{At} B B^T e^{A^T t} dt)
- Observability Gramian W_o = integral(e^{A^T t} C^T C e^{At} dt)
- Hankel singular values sigma_i = sqrt(lambda_i(W_c W_o))

## L4: Fundamental Laws (Complete)
- Kalman rank condition (controllability/observability)
- PBH (Popov-Belevitch-Hautus) eigenvector tests
- Similarity invariance theorem
- CCF existence theorem (SISO controllable)
- OCF existence theorem (SISO observable)
- Jordan canonical form theorem
- Kalman canonical decomposition theorem (1962)
- Lyapunov stability theorem (continuous and discrete)
- Separation principle (estimation + control)

## L5: Computational Methods (Complete)
- CCF construction via controllability matrix inversion
- OCF construction via observability matrix inversion
- Diagonal canonical form via eigenvector computation
- Modal canonical form via real Schur decomposition
- Jordan decomposition via staircase algorithm
- Controller/observer canonical forms (MIMO, Luenberger 1967)
- Balanced realization via square-root method (Laub et al. 1987)
- Bartels-Stewart Lyapunov equation solver
- QR eigenvalue algorithm (Francis 1961)
- Matrix exponential via scaling-and-squaring Pade (Higham 2009)
- Characteristic polynomial via Faddeev-LeVerrier
- Transfer function to state-space realization (CCF, OCF, diagonal, Jordan)
- State-space to transfer function via Faddeev algorithm
- Controllability/observability index computation
- Model reduction via balanced truncation

## L6: Canonical Systems (Complete)
- DC motor (2nd-order) — CCF, OCF, pole analysis
- Inverted pendulum (4th-order) — controllability analysis
- Mass-spring-damper (2nd-order) — multiple canonical form comparison
- Pole placement design example — CCF-based state feedback

## L7: Applications (Partial+)
- Pole placement control design via CCF
- Observer design via OCF (dual of pole placement)
- System identification using canonical forms
- Bandwidth estimation from system matrices
- Frequency response analysis (SISO)
- Step response computation
- Stability margin analysis (damping ratio, natural frequency)
- DC gain computation

## L8: Advanced Topics (Partial+)
- Balanced truncation model reduction (Moore 1981)
- Hankel singular value decomposition
- Eigenvalue sensitivity analysis
- Henrici measure of non-normality
- Condition number estimation for controllability/observability

## L9: Research Frontiers (Partial)
- Cyber-physical system structural decomposition
- Model reduction for large-scale systems
- Data-driven canonical form identification
- (Documented in course-tree.md, not yet implemented)

