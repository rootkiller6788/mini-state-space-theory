/**
 * @file state_feedback.h
 * @brief Full State Feedback Control — Core Definitions and Operations
 *
 * Knowledge Coverage:
 *   L1 — State feedback u = -Kx, closed-loop dynamics A - BK,
 *        controllability condition, feedback structure
 *   L2 — Feedback principle: modifying system dynamics through
 *        complete state knowledge
 *   L3 — Linear state-space models: (A,B,C,D) quadruple,
 *        coordinate transformations, controllability Gramian
 *   L4 — Eigenvalue assignment theorem (Wonham 1967):
 *        (A,B) controllable ⇔ arbitrary eigenvalue assignment
 *        achievable by state feedback
 *
 * Course Alignment:
 *   MIT 6.241 — Dynamic Systems & Control (Ch. 16-19)
 *   Stanford ENGR 207B — Linear Control Systems
 *   ETH 151-0555 — Linear System Theory
 *   Berkeley ME 232 — Advanced Control
 *
 * Reference: Kailath, "Linear Systems" (1980); Antsaklis & Michel (2006)
 */

#ifndef STATE_FEEDBACK_H
#define STATE_FEEDBACK_H

#include <stddef.h>
#include <stdbool.h>

/* ================================================================
 * L1: Core Data Structures
 * ================================================================ */

/**
 * @brief Linear time-invariant (LTI) system matrices
 *
 * Continuous: dx/dt = A*x + B*u
 * Discrete:   x(k+1) = A*x(k) + B*u(k)
 *
 * A: n×n state transition/dynamics matrix
 * B: n×m input/control matrix
 * C: p×n output matrix
 * D: p×m feedthrough matrix (often zero)
 * n: state dimension, m: input dimension, p: output dimension
 */
typedef struct {
    double *A;        /* n×n row-major */
    double *B;        /* n×m row-major */
    double *C;        /* p×n row-major */
    double *D;        /* p×m row-major */
    int n;            /* state dimension */
    int m;            /* input dimension */
    int p;            /* output dimension */
    bool is_discrete; /* true for discrete-time */
} lti_system_t;

/**
 * @brief State feedback gain matrix K (m×n)
 *
 * Control law: u = -K*x + r   (regulation with reference)
 *             or u = -K*x     (pure regulation)
 *
 * The closed-loop system becomes:
 *   dx/dt = (A - B*K)*x + B*r   (continuous)
 *   x(k+1) = (A - B*K)*x(k) + B*r(k)   (discrete)
 */
typedef struct {
    double *K;   /* m×n feedback gain, row-major */
    int m;       /* number of inputs */
    int n;       /* number of states */
} state_feedback_gain_t;

/**
 * @brief Closed-loop system formed by state feedback
 *
 * Encapsulates the feedback structure for analysis.
 * A_cl = A - B*K (closed-loop dynamics)
 */
typedef struct {
    lti_system_t *open_loop;        /* original plant */
    state_feedback_gain_t *gain;    /* feedback gain K */
    double *A_cl;                   /* n×n closed-loop A matrix */
    double *eigvals_real;           /* n closed-loop eigenvalues (real parts) */
    double *eigvals_imag;           /* n closed-loop eigenvalues (imag parts) */
    bool is_stable;                 /* Hurwitz (ct) / Schur (dt) stable */
} closed_loop_system_t;

/**
 * @brief Quadratic cost function for LQR
 *
 * J = ∫₀^∞ (x'Qx + u'Ru) dt  (continuous)
 * J = Σₖ (xₖ'Qxₖ + uₖ'Ruₖ)   (discrete)
 *
 * Q: n×n positive semi-definite state weighting
 * R: m×m positive definite control weighting
 * N: n×m cross-coupling term (optional, often zero)
 */
typedef struct {
    double *Q;   /* n×n state penalty, row-major */
    double *R;   /* m×m control penalty, row-major */
    double *N;   /* n×m cross term, row-major (optional) */
    int n;       /* state dimension */
    int m;       /* input dimension */
    bool has_cross_term;
} lqr_cost_t;

/* ================================================================
 * L2: Core Concepts — Feedback Structure
 * ================================================================ */

/**
 * @brief Create a state feedback structure
 * @param m number of inputs
 * @param n number of states
 * @return allocated gain structure (K initialized to zero)
 */
state_feedback_gain_t *sf_gain_create(int m, int n);

/**
 * @brief Free state feedback gain
 */
void sf_gain_free(state_feedback_gain_t *g);

/**
 * @brief Create an LTI system
 * @param n states, m inputs, p outputs
 * @param is_discrete time domain flag
 */
lti_system_t *lti_system_create(int n, int m, int p, bool is_discrete);

/**
 * @brief Free LTI system
 */
void lti_system_free(lti_system_t *sys);

/**
 * @brief Form closed-loop system A_cl = A - B*K
 * @param sys open-loop system (must be controllable)
 * @param K feedback gain matrix
 * @return closed-loop system (caller must free with cl_system_free)
 */
closed_loop_system_t *cl_system_form(const lti_system_t *sys,
                                     const state_feedback_gain_t *K);

/**
 * @brief Free closed-loop system
 */
void cl_system_free(closed_loop_system_t *cl);

/* ================================================================
 * L3: Mathematical Structures — Matrix Operations
 * ================================================================ */

/**
 * @brief Matrix multiplication C = A * B
 * @param A m×k row-major matrix
 * @param B k×n row-major matrix
 * @param C output m×n row-major (pre-allocated)
 * @param m rows of A
 * @param k columns of A / rows of B
 * @param n columns of B
 */
void mat_mul(const double *A, const double *B, double *C,
             int m, int k, int n);

/**
 * @brief Matrix addition C = A + B (elementwise)
 */
void mat_add(const double *A, const double *B, double *C,
             int rows, int cols);

/**
 * @brief Matrix subtraction C = A - B
 */
void mat_sub(const double *A, const double *B, double *C,
             int rows, int cols);

/**
 * @brief Scalar-matrix multiply B = alpha * A
 */
void mat_scale(const double *A, double alpha, double *B,
               int rows, int cols);

/**
 * @brief Matrix transpose B = A'  (A is rows×cols, B is cols×rows)
 */
void mat_transpose(const double *A, double *B, int rows, int cols);

/**
 * @brief Matrix copy B = A
 */
void mat_copy(const double *A, double *B, int rows, int cols);

/**
 * @brief Set matrix to zero
 */
void mat_zero(double *A, int rows, int cols);

/**
 * @brief Set matrix to identity (must be square)
 */
void mat_identity(double *A, int n);

/**
 * @brief Solve Ax = b via Gaussian elimination with partial pivoting
 * @param A n×n coefficient matrix (modified in-place to LU factors)
 * @param b n-vector right-hand side (overwritten with solution x)
 * @param n system dimension
 * @return 0 on success, 1 if singular
 *
 * Complexity: O(n³)
 * Theorem: Gaussian elimination (F. R. Gantmacher, 1959)
 */
int mat_solve_gauss(double *A, double *b, int n);

/* ================================================================
 * L3: Controllability Structures
 * ================================================================ */

/**
 * @brief Build controllability matrix C = [B AB A²B ... A^(n-1)B]
 * @param A n×n system matrix
 * @param B n×m input matrix
 * @param Ctrb output n×(n*m) controllability matrix (pre-allocated)
 * @param n state dimension
 * @param m input dimension
 *
 * Theorem (Kalman, 1960): (A,B) is controllable iff rank(Ctrb) = n.
 */
void build_controllability_matrix(const double *A, const double *B,
                                  double *Ctrb, int n, int m);

/**
 * @brief Check controllability via rank of controllability matrix
 * @return true if the pair (A,B) is controllable
 *
 * Method: QR decomposition with column pivoting on controllability matrix.
 * If rank(Ctrb) == n, the system is controllable.
 */
bool is_controllable(const double *A, const double *B, int n, int m);

/**
 * @brief Compute controllability Gramian (continuous time)
 *   Wc(0,T) = ∫₀ᵀ e^(Aτ) B B' e^(A'τ) dτ
 *
 * For the infinite-horizon Gramian, solves Lyapunov equation:
 *   A Wc + Wc A' + B B' = 0  (if A is stable)
 *
 * @param A stable n×n matrix
 * @param B n×m input matrix
 * @param Wc output n×n Gramian (pre-allocated)
 * @param n state dimension
 * @param m input dimension
 * @return 0 on success
 */
int controllability_gramian(const double *A, const double *B,
                            double *Wc, int n, int m);

/* ================================================================
 * L4: Fundamental Laws — State Feedback Properties
 * ================================================================ */

/**
 * @brief Compute closed-loop eigenvalues of A - B*K
 *
 * Uses the QR algorithm for Hessenberg form.
 * For discrete-time: checks |λ| < 1 (Schur stability)
 * For continuous-time: checks Re(λ) < 0 (Hurwitz stability)
 *
 * @param A n×n open-loop dynamics
 * @param B n×m input matrix
 * @param K m×n feedback gain
 * @param real_parts output n eigenvalues real parts
 * @param imag_parts output n eigenvalues imag parts
 * @param n state dimension
 * @return number of converged eigenvalues (should be n on success)
 */
int sf_eigenvalues(const double *A, const double *B, const double *K,
                   double *real_parts, double *imag_parts, int n);

/**
 * @brief Compute the feedforward gain N for unity DC gain tracking
 *
 * For a system dx/dt = Ax + Bu, y = Cx with feedback u = -Kx + N*r:
 *   N = [C(-A+BK)^(-1)B]^(-1)  (SISO case)
 *
 * For MIMO, the pseudo-inverse is used:
 *   N = [C(I - A + BK)^(-1) B]^{+}
 *
 * @return 0 on success
 */
int sf_feedforward_gain(const lti_system_t *sys,
                        const state_feedback_gain_t *K,
                        double *N);

/* ================================================================
 * L5: Utility and Analysis Functions
 * ================================================================ */

/**
 * @brief Simulate closed-loop step response
 * @param cl closed-loop system
 * @param t time vector (t[0]..t[nsteps-1])
 * @param nsteps number of time steps
 * @param x0 initial state (n-vector)
 * @param r reference input (m-vector, constant)
 * @param y output trajectory (p×nsteps, row-major: y[output_idx * nsteps + step])
 *
 * Uses 4th-order Runge-Kutta for continuous, direct recursion for discrete.
 */
int sf_step_response(const closed_loop_system_t *cl,
                     const double *t, int nsteps,
                     const double *x0, const double *r,
                     double *y);

/**
 * @brief Print system matrices for debugging
 */
void lti_system_print(const lti_system_t *sys);

/**
 * @brief Print feedback gain matrix
 */
void sf_gain_print(const state_feedback_gain_t *g);

/* ================================================================
 * L3: Eigenvalue & Matrix Utility Functions
 * These are shared across all source files for consistency.
 * ================================================================ */

/**
 * @brief Compute eigenvalues of a square matrix via QR algorithm
 * @param M n×n matrix
 * @param n dimension
 * @param real_parts output real parts (n elements)
 * @param imag_parts output imaginary parts (n elements)
 * @return number of eigenvalues found (should equal n)
 */
int compute_eigenvalues(const double *M, int n,
                        double *real_parts, double *imag_parts);

/**
 * @brief Reduce matrix to upper Hessenberg form (in-place)
 */
void hessenberg_reduce(double *A, int n);

/**
 * @brief Single Francis QR double-shift step on Hessenberg matrix
 */
void francis_qr_step(double *H, int n);

/**
 * @brief Create LQR cost structure
 */
lqr_cost_t *lqr_cost_create(int n, int m, bool has_cross_term);

/**
 * @brief Free LQR cost structure
 */
void lqr_cost_free(lqr_cost_t *cost);

#endif /* STATE_FEEDBACK_H */
