/**
 * @file lqg_controller.h
 * @brief Linear Quadratic Gaussian (LQG) Controller — Optimal Output Feedback
 *
 * Knowledge Coverage:
 *   L1: LQG controller structure, LQR + Kalman filter separation
 *   L2: Certainty equivalence, separation principle for LQG
 *   L3: Two Riccati equations (ARE for LQR, ARE for Kalman filter)
 *   L4: Separation theorem for LQG, optimality proof
 *   L5: LQG synthesis algorithm, LQG/LTR (Loop Transfer Recovery)
 *   L6: LQG for DC motor, flexible structure, inverted pendulum
 *
 * The LQG controller solves the optimal stochastic control problem:
 *
 *   Plant:  ẋ = A x + B u + w    (w ~ white noise, covariance Q_w)
 *           y = C x + v          (v ~ white noise, covariance R_v)
 *
 *   Cost:   J = lim_{T→∞} E[1/T ∫₀ᵀ (xᵀ Q x + uᵀ R u) dt]
 *
 * Solution (Separation Theorem):
 *   1. LQR:      K = R⁻¹ Bᵀ P  where AᵀP + PA - PBR⁻¹BᵀP + Q = 0
 *   2. Kalman:   L = Σ Cᵀ R_v⁻¹  where AΣ + ΣAᵀ - ΣCᵀR_v⁻¹CΣ + Q_w = 0
 *   3. Controller: ẋ̂ = (A - BK - LC) x̂ + L y,  u = -K x̂
 *
 * References:
 *   B.D.O. Anderson, J.B. Moore, "Optimal Control", Dover, 2007
 *   M. Athans, "The Role and Use of the Stochastic LQG Problem in Control
 *     System Design", IEEE TAC, 1971
 *   J.C. Doyle, G. Stein, "Multivariable Feedback Design: Concepts for a
 *     Classical/Modern Synthesis", IEEE TAC, 1981  (LQG/LTR)
 *   MIT 6.241 · Stanford ENGR207B · Caltech CDS 240
 */
#ifndef LQG_CONTROLLER_H
#define LQG_CONTROLLER_H

#include "output_feedback.h"

/* Forward declaration from observer_controller.h */
typedef struct OBController OBController;

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief LQR design result
 *
 * Solves the deterministic LQR problem:
 *   min ∫₀^∞ (xᵀ Q x + uᵀ R u) dt  subject to ẋ = A x + B u
 */
typedef struct {
    Matrix *K;           /**< Optimal state feedback gain (m×n) */
    Matrix *P;           /**< Riccati solution (n×n), P ≥ 0 */
    double  cost;        /**< Optimal cost J* = x₀ᵀ P x₀ */
    Matrix *A_cl;        /**< Closed-loop A - BK */
    int     converged;   /**< 1 if ARE solver converged */
} LQRDesign;

/**
 * @brief Kalman filter design result
 *
 * Solves the optimal filtering problem:
 *   ẋ = A x + B u + w,  y = C x + v
 *   w ~ (0, Q_w), v ~ (0, R_v), uncorrelated
 */
typedef struct {
    Matrix *L;           /**< Kalman gain (n×p) */
    Matrix *Sigma;       /**< Error covariance (n×n), Σ ≥ 0 */
    Matrix *A_kf;        /**< Filter dynamics A - LC */
    int     converged;   /**< 1 if ARE solver converged */
} KalmanDesign;

/**
 * @brief LQG controller design result
 */
typedef struct {
    LQGController *lqg;  /**< Core LQG data */
    OBController  *obc;  /**< Observer-based controller realization */
    Matrix *A_cl;        /**< Closed-loop (2n×2n) matrix */
    double gm_min;       /**< Minimum guaranteed gain margin (-6 dB typical for LQG) */
    double pm_min;       /**< Minimum guaranteed phase margin (60° for LQR, none for LQG!) */
    int    has_recovery; /**< 1 if LTR applied */
} LQGDesign;

/**
 * @brief Design LQR optimal state feedback gain.
 *
 * Solves the continuous-time algebraic Riccati equation:
 *   Aᵀ P + P A - P B R⁻¹ Bᵀ P + Q = 0
 *
 * Optimal gain: K = R⁻¹ Bᵀ P
 *
 * @param A  system matrix (n×n)
 * @param B  input matrix (n×m)
 * @param Q  state weight (n×n), symmetric ≥ 0, (A, √Q) detectable
 * @param R  control weight (m×m), symmetric > 0
 * @return LQRDesign* (caller must free)
 */
LQRDesign* lqr_design(const Matrix *A, const Matrix *B,
                       const Matrix *Q, const Matrix *R);

/**
 * @brief Design LQR for discrete-time systems.
 *
 * Solves: AᵀPA - P - AᵀPB(R + BᵀPB)⁻¹BᵀPA + Q = 0
 * Gain:   K = (R + BᵀPB)⁻¹ Bᵀ P A
 */
LQRDesign* lqr_design_dt(const Matrix *A, const Matrix *B,
                          const Matrix *Q, const Matrix *R);

/**
 * @brief Design steady-state Kalman filter.
 *
 * Solves the filter algebraic Riccati equation:
 *   A Σ + Σ Aᵀ - Σ Cᵀ R_v⁻¹ C Σ + Q_w = 0
 *
 * Kalman gain: L = Σ Cᵀ R_v⁻¹
 *
 * @param A    system matrix (n×n)
 * @param C    output matrix (p×n)
 * @param Q_w  process noise covariance (n×n), symmetric ≥ 0
 * @param R_v  measurement noise covariance (p×p), symmetric > 0
 * @return KalmanDesign* (caller must free)
 */
KalmanDesign* kalman_design(const Matrix *A, const Matrix *C,
                             const Matrix *Q_w, const Matrix *R_v);

/**
 * @brief Design discrete-time Kalman filter (one-step predictor form).
 *
 * Solves: AΣAᵀ - Σ - AΣCᵀ(R_v + CΣCᵀ)⁻¹CΣAᵀ + Q_w = 0
 * Gain:   L = A Σ Cᵀ (R_v + C Σ Cᵀ)⁻¹
 */
KalmanDesign* kalman_design_dt(const Matrix *A, const Matrix *C,
                                const Matrix *Q_w, const Matrix *R_v);

/**
 * @brief Synthesize LQG controller by combining LQR and Kalman filter.
 *
 * Controller:
 *   ẋ̂ = (A - B K - L C) x̂ + L y
 *   u  = -K x̂
 *
 * @param sys  plant model
 * @param Q    LQR state weight matrix
 * @param R    LQR control weight matrix
 * @param Q_w  process noise covariance
 * @param R_v  measurement noise covariance
 * @return LQGDesign* (caller must free)
 */
LQGDesign* lqg_design(const SSModel *sys,
                       const Matrix *Q, const Matrix *R,
                       const Matrix *Q_w, const Matrix *R_v);

/**
 * @brief LQG/LTR (Loop Transfer Recovery) at plant input.
 *
 * The LQG controller may have poor robustness (no guaranteed margins).
 * LTR recovers the LQR loop transfer at the plant input by designing
 * the Kalman filter with Q_w = B Bᵀ + q² B Bᵀ and letting q → ∞.
 *
 * This recovers the excellent LQR robustness properties (≥60° PM, ≥6 dB GM).
 *
 * @param sys  plant model (minimum-phase required for full recovery)
 * @param Q    LQR state weight
 * @param R    LQR control weight
 * @param R_v  measurement noise covariance
 * @param q    recovery gain (larger → better recovery, worse noise rejection)
 * @return LQGDesign*
 */
LQGDesign* lqg_ltr_input(const SSModel *sys,
                          const Matrix *Q, const Matrix *R,
                          const Matrix *R_v, double q);

/**
 * @brief LQG/LTR at plant output.
 *
 * Recovers the Kalman filter loop transfer at the plant output by
 * designing the LQR with Q = Cᵀ C + ρ² Cᵀ C and letting ρ → ∞.
 */
LQGDesign* lqg_ltr_output(const SSModel *sys,
                           const Matrix *Q_w, const Matrix *R_v,
                           const Matrix *R, double rho);

/**
 * @brief Simulate LQG closed-loop system.
 *
 * @param lqg   LQG design
 * @param x0    initial plant state
 * @param xh0   initial observer state
 * @param t_span time points [nt]
 * @param nt    number of points
 * @param y_out output [nt * p]
 * @param u_out control [nt * m] (may be NULL)
 * @return 0 on success
 */
int lqg_simulate(const LQGDesign *lqg,
                 const double *x0, const double *xh0,
                 const double *t_span, int nt,
                 double *y_out, double *u_out);

/** Compute the LQG cost from simulation data */
double lqg_compute_cost(const double *x_data, const double *u_data,
                         const Matrix *Q, const Matrix *R,
                         int n_states, int n_inputs, int n_steps, double dt);

/** Free LQR design */
void lqr_design_destroy(LQRDesign *d);

/** Free Kalman design */
void kalman_design_destroy(KalmanDesign *d);

/** Free LQG design */
void lqg_design_destroy(LQGDesign *d);

#ifdef __cplusplus
}
#endif
#endif /* LQG_CONTROLLER_H */
