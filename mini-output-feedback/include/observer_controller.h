/**
 * @file observer_controller.h
 * @brief Observer-Based Dynamic Output Feedback Controller Design
 *
 * Knowledge Coverage:
 *   L1: Luenberger observer, observer gain L, observer-based controller
 *   L2: Separation principle, certainty equivalence
 *   L3: Dual system (Aᵀ, Cᵀ, Bᵀ), duality between control and estimation
 *   L4: Detectability, dual stabilizability
 *   L5: Pole placement (Ackermann / Bass-Gura), dual LQR observer design
 *   L6: Reduced-order observer for systems with direct measurements
 *
 * The Luenberger observer (1964, 1971) estimates the state from
 * input-output data:
 *   ẋ̂ = A x̂ + B u + L (y - C x̂)
 *
 * The estimation error e = x - x̂ satisfies:
 *   ė = (A - L C) e
 *
 * Thus the observer design problem reduces to placing the eigenvalues
 * of A - LC (or equivalently Aᵀ - Cᵀ Lᵀ by duality).
 *
 * References:
 *   D.G. Luenberger, "Observing the State of a Linear System", IEEE T-ME, 1964
 *   D.G. Luenberger, "An Introduction to Observers", IEEE TAC, 1971
 *   MIT 6.241 Dynamic Systems & Control
 *   Stanford ENGR207B Linear Control Systems
 *   ETH 151-0555 Linear System Theory
 */
#ifndef OBSERVER_CONTROLLER_H
#define OBSERVER_CONTROLLER_H

#include "output_feedback.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Observer design result containing gain and performance data
 */
typedef struct {
    Matrix *L;             /**< Observer gain matrix (n×p) */
    Matrix *A_obs;         /**< Observer dynamics A - LC */
    Matrix *eigenvalues_real;   /**< Observer eigenvalues (real parts) */
    Matrix *eigenvalues_imag;   /**< Observer eigenvalues (imag parts) */
    int     observer_order;     /**< n for full-order, n-p for reduced-order */
    observer_type_t type;
} ObserverDesign;

/**
 * @brief Observer-based controller: combines observer with state feedback
 */
typedef struct OBController {
    ObserverController *oc;    /**< Core observer-controller structure */
    Matrix  *A_cl;             /**< Closed-loop A matrix (2n × 2n) */
    double   stability_margin; /**< Max real part of closed-loop eigenvalues */
    int      verified;         /**< 1 if separation principle verified */
} OBController;

/**
 * @brief Design full-order Luenberger observer.
 *
 * Places observer poles by solving the dual pole-placement problem
 * for (Aᵀ, Cᵀ) via Ackermann's formula.
 *
 * @param sys  plant model (must be observable)
 * @param desired_poles_real  real parts of desired observer poles (n values)
 * @param desired_poles_imag  imag parts of desired observer poles (n values)
 * @return ObserverDesign* (caller must free with observer_design_destroy)
 */
ObserverDesign* observer_design_full_order(const SSModel *sys,
                                            const double *desired_poles_real,
                                            const double *desired_poles_imag);

/**
 * @brief Design observer gain via dual LQR method.
 *
 * The dual LQR problem: minimize ∫ (zᵀ Q_obs z + vᵀ R_obs v) dt
 * for the dual system  ż = Aᵀ z + Cᵀ v.
 * Observer gain: L = P_dual Cᵀ R_obs⁻¹.
 *
 * @param sys   plant model
 * @param Q_obs state weight for dual LQR (n×n), typically Q_obs = B Bᵀ or identity
 * @param R_obs control weight for dual LQR (p×p), typically R_obs = I
 * @return ObserverDesign*
 */
ObserverDesign* observer_design_dual_lqr(const SSModel *sys,
                                          const Matrix *Q_obs,
                                          const Matrix *R_obs);

/**
 * @brief Design reduced-order (Luenberger) observer.
 *
 * When p outputs are directly measured, only n-p states need estimation.
 * Partition the system with the measured outputs as part of the state:
 *   y = [I_p  0] [x₁; x₂]  where x₁ ∈ Rᵖ is directly measured.
 *
 * The reduced-order observer has dimension n-p:
 *   ż = F z + G y + H u
 *   x̂₂ = z + N y
 *
 * @param sys  plant model with C having rank p (full row rank)
 * @param desired_poles_real  real parts for n-p observer poles
 * @param desired_poles_imag  imag parts for n-p observer poles
 * @return ObserverDesign*
 */
ObserverDesign* observer_design_reduced_order(const SSModel *sys,
                                               const double *desired_poles_real,
                                               const double *desired_poles_imag);

/**
 * @brief Build the complete observer-based controller.
 *
 * Controller dynamics:
 *   ẋ̂ = (A - LC - BK) x̂ + L y
 *   u  = -K x̂
 *
 * Closed-loop system (with state [x; e] where e = x - x̂):
 *   d/dt [x; e] = [A-BK    BK  ;  0    A-LC] [x; e]
 *
 * Eigenvalues: λ(A-BK) ∪ λ(A-LC)  — Separation Principle.
 *
 * @param sys  plant model
 * @param K    state feedback gain (m×n)
 * @param L    observer gain (n×p)
 * @return OBController* (caller must free with obc_destroy)
 */
OBController* obc_create(const SSModel *sys, const Matrix *K, const Matrix *L);

/**
 * @brief Simulate the closed-loop observer-based controller response.
 *
 * @param obc  observer-based controller
 * @param x0   initial plant state (n×1)
 * @param xh0  initial observer state (n×1)
 * @param t_span time points
 * @param nt   number of time points
 * @param y_out output array [nt * p]
 * @param x_out state array [nt * n] (may be NULL)
 * @param xh_out observer state array [nt * n] (may be NULL)
 * @return 0 on success, -1 on error
 */
int obc_simulate(const OBController *obc,
                 const double *x0, const double *xh0,
                 const double *t_span, int nt,
                 double *y_out, double *x_out, double *xh_out);

/** Verify the separation principle numerically */
int obc_verify_separation(const OBController *obc);

/** Free observer design */
void observer_design_destroy(ObserverDesign *d);

/** Free observer-based controller */
void obc_destroy(OBController *obc);

/**
 * @brief Deadbeat observer design for discrete-time systems.
 *
 * Places all observer poles at z=0 for deadbeat response.
 * Observer converges in at most n steps.
 */
ObserverDesign* observer_design_deadbeat(const SSModel *sys);

/**
 * @brief Verify the Separation Principle numerically.
 *
 * Checks that the eigenvalues of the combined closed-loop system
 * [A-BK, BK; 0, A-LC] equal the union of eig(A-BK) and eig(A-LC).
 *
 * @return 1 if verified, 0 otherwise
 */
int separation_principle_verify(const SSModel *sys, const Matrix *K,
                                 const Matrix *L, double tol);

/**
 * @brief Demonstrate the Separation Principle on a 2nd-order example.
 * @return 1 if verified
 */
int separation_principle_demo(void);

/**
 * @brief Analyze observer gain perturbation robustness.
 * @param max_shift output: maximum eigenvalue shift
 * @return 1 if stable under perturbation
 */
int separation_robustness(const SSModel *sys, const Matrix *K, const Matrix *L,
                           double delta, double *max_shift);

#ifdef __cplusplus
}
#endif
#endif /* OBSERVER_CONTROLLER_H */
