# Knowledge Graph: mini-state-space-models

## L1: Definitions
- **Matrix**: Dense row-major matrix type (struct with data, rows, cols, owner)
- **StateSpace**: LTI state-space model (A, B, C, D matrices + dimensions + time domain)
- **StateVector**: State vector of dimension n
- **ComplexEigenvalue**: Complex number for eigenvalue representation
- **EigenDecomp**: Collection of eigenvalues and eigenvectors
- **SystemResponse**: Time-domain simulation output (time, outputs, states)
- **TransferFunction**: SISO rational transfer function (numerator/denominator polynomials)
- **FrequencyPoint**: Single frequency response point (magnitude, phase)
- **SSTimeDomain**: Enum for continuous vs discrete time

## L2: Core Concepts
- State-space representation: dx/dt = Ax + Bu, y = Cx + Du
- State transition matrix: Phi(t) = exp(A*t)
- Free response vs forced response
- Step response and impulse response
- Transfer function from state-space: G(s) = C*(sI-A)^{-1}*B + D
- DC gain: G(0) = -C*A^{-1}*B + D
- Frequency response: G(j*omega)
- Bode magnitude and phase
- Series, parallel, feedback interconnections
- Zero-input and zero-state response decomposition

## L3: Mathematical Structures
- Vector space R^n as state space
- Linear transformations via A matrix
- Matrix algebra: addition, subtraction, multiplication, scaling, transpose
- Matrix norms: Frobenius, infinity, 1-norm
- Matrix trace and determinant
- LU decomposition with partial pivoting
- QR decomposition via Householder reflections
- Cholesky decomposition for SPD matrices
- Schur decomposition via QR iteration
- Kronecker product for Lyapunov/Sylvester equations
- Vectorization (vec) and inverse vectorization (unvec)
- Singular values via augmented matrix eigenvalues

## L4: Fundamental Laws/Theorems
- Lyapunov's indirect method: stability ⇔ eigenvalues in LHP
- Lyapunov's direct method: V(x) = x'*P*x, dV/dt = -x'*Q*x
- Continuous-time Lyapunov equation: A*P + P*A' + Q = 0
- Discrete-time Lyapunov equation: A*P*A' - P + Q = 0
- Cayley-Hamilton theorem: matrix satisfies its characteristic equation
- Kalman rank condition for controllability: rank(C) = n
- Kalman rank condition for observability: rank(O) = n
- Faddeev-Leverrier algorithm for resolvent computation
- Matrix exponential properties: Phi(t1+t2) = Phi(t1)*Phi(t2)

## L5: Computational Methods
- Matrix exponential: scaling-and-squaring with Pade (6,6) approximant
- Matrix exponential * vector: Krylov subspace (Arnoldi) method
- Taylor series fallback for matrix exponential
- Eigenvalue computation: Hessenberg reduction + QR iteration with Wilkinson shifts
- RK4 (4th-order Runge-Kutta) for ODE simulation
- Forward/backward Euler methods for stiff systems
- ZOH (Zero-Order Hold) discretization
- Tustin (bilinear) transform discretization
- Inverse ZOH (d2c) via matrix logarithm
- Matrix square root (Denman-Beavers iteration)
- Matrix logarithm (inverse scaling-and-squaring)
- Sylvester equation via Kronecker product
- Gramian computation (controllability and observability)
- Hankel matrix construction from Markov parameters

## L6: Canonical Systems
- DC Motor (2nd order electromechanical)
- Inverted Pendulum on Cart (4th order unstable)
- Mass-Spring-Damper (2nd order mechanical)
- Controllable canonical form (companion form)
- Observable canonical form (dual of CCF)
- Modal (diagonal) canonical form
- Jordan canonical form

## L7: Applications
- DC motor velocity control (automotive, robotics, aerospace actuators)
- Inverted pendulum stabilization (Segway, rocket attitude, humanoid robots)
- Vehicle suspension analysis (quarter-car model)
- Industrial actuator analysis (motor + load dynamics)
- Frequency response analysis for control design

## L8: Advanced Topics
- Balanced truncation model reduction (Moore 1981)
- Hankel singular values for model order selection
- Matrix logarithm for discrete-to-continuous conversion
- Matrix square root via Denman-Beavers iteration
- Sylvester equation for cross-Gramian computation
- Time-varying state equation solver (placeholder)

## L9: Research Frontiers
- Model predictive control (MPC) with state-space models
- H-infinity optimal control synthesis
- Robust control with uncertain state-space models
- Nonlinear state-space models (documented only)
- Data-driven state-space identification (documented only)
