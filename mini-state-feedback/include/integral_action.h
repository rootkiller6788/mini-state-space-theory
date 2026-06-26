/**
 * @file integral_action.h
 * @brief Integral Action with State Feedback — Disturbance Rejection & Tracking
 *
 * Knowledge Coverage:
 *   L1 — Integral augmentation: add integrator states to eliminate
 *        steady-state error. Extended system:
 *        [dx/dt] = [A 0][x] + [B]u,  y = [C 0][x]
 *        [dxᵢ/dt]   [C 0][xᵢ]   [0]            [xᵢ]
 *        where xᵢ = ∫(y - r)dt is the integral of tracking error
 *   L2 — Internal Model Principle (Francis & Wonham, 1976):
 *        To achieve zero steady-state error for a class of
 *        references/disturbances, the controller must contain
 *        their generating dynamics.
 *   L3 — Augmented state-space, Popov-Belevitch-Hautus (PBH) test
 *        for augmented controllability
 *   L4 — Solvability condition: augmented system is controllable
 *        iff (A,B) controllable AND rank([A B; C 0]) = n+p
 *   L5 — Integral LQR, integrator windup prevention (anti-windup)
 *
 * Course Alignment:
 *   MIT 6.302 — Integral control in state space (Lec 22-23)
 *   Stanford ENGR 207B — Servomechanism problem
 *   Cambridge 3F2 — Integral action design
 *   Caltech CDS 110 — Output regulation
 */

#ifndef INTEGRAL_ACTION_H
#define INTEGRAL_ACTION_H

#include "state_feedback.h"
#include "pole_placement.h"

/* ================================================================
 * L1: Integral-Augmented System
 * ================================================================ */

/**
 * @brief Augmented system with integral states
 *
 * Original system:  dx/dt = A x + B u,  y = C x
 * Integral states:  dxᵢ/dt = r - y = r - C x  (tracking error)
 *
 * Augmented system:
 *   d/dt [x]  = [A  0] [x]  + [B] u + [0] r
 *        [xᵢ]    [-C 0] [xᵢ]   [0]     [I]
 *
 *   [x]   = A_a [x]  + B_a u + B_r r
 *   [xᵢ]       [xᵢ]
 *
 * where n_a = n + p (original states + integral states)
 */
typedef struct {
    double *A_a;   /* (n+p)×(n+p) augmented dynamics */
    double *B_a;   /* (n+p)×m augmented input matrix */
    double *B_r;   /* (n+p)×p reference input */
    double *C_a;   /* p×(n+p) augmented output */
    int n;         /* original state dimension */
    int m;         /* input dimension */
    int p;         /* output dimension */
    int n_a;       /* augmented dimension = n + p */
} augmented_system_t;

/**
 * @brief Integral state feedback gain structure
 *
 * Control law: u = -Kx - Kᵢ xᵢ = -[K Kᵢ] [x; xᵢ]
 *
 * K:  m×n proportional state feedback (stabilizes)
 * Kᵢ: m×p integral gain (eliminates steady-state error)
 */
typedef struct {
    double *K;     /* m×n proportional gain */
    double *Ki;    /* m×p integral gain */
    double *K_aug; /* m×(n+p) combined gain [K | Kᵢ] */
    int m;         /* input dimension */
    int n;         /* state dimension */
    int p;         /* output dimension */
} integral_gain_t;

/**
 * @brief Create augmented system from (A, B, C)
 * @return augmented system (caller must free)
 */
augmented_system_t *augmented_system_create(const lti_system_t *sys);

/**
 * @brief Free augmented system
 */
void augmented_system_free(augmented_system_t *aug);

/**
 * @brief Create integral gain structure
 */
integral_gain_t *integral_gain_create(int m, int n, int p);

/**
 * @brief Free integral gain
 */
void integral_gain_free(integral_gain_t *ig);

/* ================================================================
 * L4: Integral Action Design
 * ================================================================ */

/**
 * @brief Check augmented controllability (design feasibility)
 *
 * Integral action is feasible iff:
 *   1. (A, B) is controllable
 *   2. rank([A B; C 0]) = n + p  (no invariant zeros at origin)
 *
 * @return true if augmented system is controllable
 */
bool augmented_controllability_check(const lti_system_t *sys);

/**
 * @brief Design integral state feedback via pole placement
 *
 * Places poles of augmented system using Ackermann's formula
 * on the augmented system. The first n+p poles can be chosen
 * freely (if augmented system is controllable).
 *
 * @param sys original system (A,B,C)
 * @param dp desired closed-loop poles (n+p poles)
 * @param ig output integral gain
 * @return 0 on success
 */
int integral_pole_placement(const lti_system_t *sys,
                            const desired_poles_t *dp,
                            integral_gain_t *ig);

/**
 * @brief Design integral LQR
 *
 * Solves the augmented LQR problem:
 *   min J = ∫₀^∞ (x'Qx + xᵢ'Qᵢxᵢ + u'Ru) dt
 *
 * where Qᵢ penalizes integral error accumulation.
 *
 * @param sys original system
 * @param Q state weight (n×n)
 * @param Qi integral weight (p×p)
 * @param R control weight (m×m)
 * @return 0 on success
 */
int integral_lqr(const lti_system_t *sys,
                 const double *Q, const double *Qi, const double *R,
                 integral_gain_t *ig);

/* ================================================================
 * L5: Practical Issues
 * ================================================================ */

/**
 * @brief Anti-windup for integral state feedback
 *
 * Implements conditional integration: when control input saturates,
 * the integrator update is frozen to prevent windup.
 *
 * @param ig integral gain
 * @param x current state (n)
 * @param xi current integrator state (p)
 * @param r reference (p)
 * @param u_prev previous control (m, for checking saturation)
 * @param u_min, u_max control limits (m each)
 * @param dt time step
 * @param xi_next output: updated integrator state
 * @param u_next output: computed control
 */
void integral_anti_windup(const integral_gain_t *ig,
                          const double *x,
                          const double *xi,
                          const double *r,
                          const double *u_min,
                          const double *u_max,
                          double dt,
                          double *xi_next,
                          double *u_next);

/**
 * @brief Setpoint weighting for smooth reference tracking
 *
 * Instead of u = -Kx - Kᵢ∫(r-y):
 *   u = -Kx - Kᵢ∫(r - y) + M r  (feedforward)
 *
 * where M is designed for good transient response.
 *
 * @param sys original system
 * @param ig integral gain
 * @param M output m×p feedforward matrix (pre-allocated)
 */
void integral_feedforward(const lti_system_t *sys,
                          const integral_gain_t *ig,
                          double *M);

/**
 * @brief Simulate integrator-augmented closed loop
 * @param sys original system
 * @param ig integral gain
 * @param t time vector (nsteps)
 * @param nsteps number of steps
 * @param x0 initial state (n)
 * @param r reference trajectory (p × nsteps or constant p)
 * @param dt time step
 * @param y_traj output trajectory (p × nsteps, row-major)
 * @param xi_traj integrator state trajectory (p × nsteps)
 */
int integral_simulate(const lti_system_t *sys,
                      const integral_gain_t *ig,
                      const double *t, int nsteps,
                      const double *x0, const double *r,
                      double dt,
                      double *y_traj, double *xi_traj);

/* ================================================================
 * L7: Application — Process Control with Integral Action
 * ================================================================ */

/**
 * @brief Design integral controller with specified bandwidth
 *
 * Chooses integral LQR weights to achieve desired closed-loop
 * bandwidth. Integral weight Qi is automatically tuned.
 *
 * @param sys plant model
 * @param bandwidth desired closed-loop bandwidth (rad/s)
 * @param ig output integral gain
 */
int integral_bandwidth_design(const lti_system_t *sys,
                              double bandwidth,
                              integral_gain_t *ig);

#endif /* INTEGRAL_ACTION_H */
