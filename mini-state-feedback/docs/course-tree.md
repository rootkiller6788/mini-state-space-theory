# Course Tree — mini-state-feedback

## Prerequisites

```
mini-control-mathematics/
├── mini-linear-algebra-control  → Matrix operations, eigenvalue computation
├── mini-ode-fundamentals        → State-space differential equations
└── mini-numerical-methods-control → Gaussian elimination, QR decomposition

mini-system-modeling/
├── mini-transfer-function       → Pole/zero concepts
└── mini-state-space-models      → (A,B,C,D) representation, controllability

mini-time-domain-analysis/
├── mini-stability-routh-hurwitz → Stability criteria
└── mini-second-order-systems    → ωₙ, ζ, pole location↔time response
```

## Current Module: mini-state-feedback

```
mini-state-feedback/
├── include/
│   ├── state_feedback.h         → Core types, matrix ops, controllability
│   ├── pole_placement.h         → Ackermann, Bass-Gura, MIMO, robust
│   ├── lqr.h                    → CARE/DARE, Lyapunov, margins
│   ├── gain_scheduling.h        → LPV, interpolation, stability analysis
│   ├── deadbeat.h               → Finite-time settling, nilpotent design
│   └── integral_action.h        → Augmentation, anti-windup, IMP
└── src/
    ├── state_feedback.c         → Matrix ops, QR, eigenvalues, Gramian
    ├── pole_placement.c         → Polynomial ops, placement algorithms
    ├── lqr.c                    → Kleinman, DARE, margin verification
    ├── gain_scheduling.c        → Spline interpolation, LPV analysis
    ├── deadbeat.c               → Canonical form, MIMO deadbeat
    └── integral_action.c        → Augmented LQR, anti-windup
```

## Dependent Modules

```
7. mini-pole-placement-observer/
├── mini-pole-placement-siso     → Uses pole placement for observer design
├── mini-pole-placement-mimo     → Uses MIMO placement methods
├── mini-observer-based-control  → Separation principle: state feedback + observer
└── mini-separation-principle    → Depends on feedback + observer independence

8. mini-kalman-estimation/
├── mini-state-estimation-theory → LQR duality with Kalman filter
└── mini-continuous-kalman       → Dual of continuous LQR

9. mini-stochastic-control/
├── mini-certainty-equivalence   → LQR + Kalman = LQG
└── mini-stochastic-dp           → Generalization of LQR to stochastic case

10. mini-automation-application-systems/
├── mini-aerospace-gnc           → LQR + gain scheduling for satellites
├── mini-robotics-manipulation   → Computed torque + state feedback
└── mini-motion-control-servo    → Integral state feedback for servo motors
```

## Knowledge Flow

```
Controllability → Pole Placement → LQR Optimal Control
                                     ↓
                    Gain Scheduling ← LQR Grid Design
                                     ↓
                Integral Action → Disturbance Rejection
                                     ↓
                Deadbeat Control → Digital Implementation
```
