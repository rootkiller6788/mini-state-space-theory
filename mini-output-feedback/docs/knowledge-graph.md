# Knowledge Graph — mini-output-feedback

## L1: Definitions
- SSModel (state-space model A,B,C,D)
- Matrix (real matrix with linear algebra)
- Vector (real vector)
- OFController (output feedback controller structure)
- ObserverController (observer-based dynamic OF)
- LQGController (LQR + Kalman filter)
- SOFDesign (static output feedback result)
- LQRDesign (LQR solution)
- KalmanDesign (Kalman filter solution)
- LQGDesign (LQG controller)
- ObserverDesign (observer design result)
- OBController (observer-based controller)

## L2: Core Concepts
- Output feedback vs state feedback
- Separation principle (eigenvalue decoupling)
- Certainty equivalence property
- Detectability and stabilizability
- Controllability and observability (matrices + rank test)
- Static vs dynamic output feedback
- Observer-based control structure
- Duality between control and estimation

## L3: Mathematical Structures
- Matrix algebra (add, subtract, multiply, transpose, scale)
- Eigenvalue decomposition (QR algorithm)
- Gaussian elimination (linear system solver)
- QR decomposition with column pivoting (rank computation)
- Realification of complex matrices (frequency response)
- Hamiltonian matrix structure
- Bilinear matrix inequalities (BMI for SOF)
- Linear fractional transformation (LFT concepts)

## L4: Fundamental Laws
- Separation theorem: λ(A_cl) = λ(A-BK) ∪ λ(A-LC)
- Lyapunov stability theorem
- Lyapunov equation: AᵀP + PA + Q = 0 → P > 0 iff A Hurwitz
- Kimura condition: m+p > n for SOF pole placement
- Bounded real lemma: ||G||∞ < γ ⟺ Hγ has no imag-axis eigenvalues
- Small gain theorem
- Algebraic Riccati equation: existence and uniqueness for stabilizable systems
- Kalman duality: controllability of (A,B) ⟺ observability of (Aᵀ,Bᵀ)

## L5: Computational Methods
- QR eigenvalue algorithm (Hessenberg + Wilkinson shift)
- Lyapunov solver: integral formula P = ∫ e^{Aᵀt} Q e^{At} dt
- Discrete Lyapunov solver: series summation
- ARE solver: Kleinman Newton iteration
- LQR gain: K = R⁻¹BᵀP
- Kalman filter gain: L = ΣCᵀR_v⁻¹
- LQG synthesis: combine LQR + Kalman
- SOF iterative Lyapunov design
- SOF LMI/CCL design
- SOF eigenstructure assignment
- Full-order observer (Ackermann dual pole placement)
- Reduced-order observer design
- Dual LQR observer design
- Deadbeat observer (discrete-time)
- H2 norm via controllability Gramian
- H∞ norm via Hamiltonian bisection
- Sensitivity function computation
- Robustness margin computation
- Controllability/Observability Gramians
- Hankel singular values
- Balanced realization
- H∞ output feedback (simplified DGKF)
- Mixed-sensitivity design

## L6: Canonical Systems
- Inverted pendulum (output feedback, angle-only measurement)
- DC motor speed control (LQG with noisy tachometer)
- Separation principle verification (3rd-order flexible structure)
- Aircraft longitudinal dynamics (Boeing 747 model)

## L7: Applications
- Aerospace GNC: gust load alleviation for Boeing 747
- Robust stability analysis for multi-input/multi-output systems

## L8: Advanced Topics
- H∞ output feedback (DGKF two-Riccati approach)
- H2 optimal output feedback
- Mixed H2/H∞ sensitivity design
- LQG/LTR (Loop Transfer Recovery) at plant input and output
- Structured singular value (mu) upper bound
- Gap metric between systems
- Passivity-based stability analysis

## L9: Research Frontiers
- Structured uncertainty modeling (mu analysis concepts)
- Gap metric for robust control
- Passivity theory (SPR systems)
