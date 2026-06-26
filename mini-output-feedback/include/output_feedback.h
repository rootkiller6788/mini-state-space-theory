/**
 * @file output_feedback.h
 * @brief Output Feedback Control — Core types, matrix operations, and system structures
 *
 * Knowledge Coverage:
 *   L1: State-space model (A,B,C,D), output feedback controller, observer structure
 *   L2: Output feedback vs state feedback, separation principle, detectability
 *   L3: Matrix algebra, Lyapunov equation, Algebraic Riccati Equation, Schur decomposition
 *   L4: Separation theorem, stabilizability/detectability conditions
 *   L5: Lyapunov solver (Bartels-Stewart), ARE solver (Schur), pole placement
 *   L6: Canonical output-feedback systems (flexible structures, DC motors)
 *
 * Theory:
 *   Consider the LTI system:
 *     ẋ = A x + B u
 *     y = C x + D u
 *
 *   State feedback:  u = -K x       (requires full state measurement)
 *   Output feedback: u = -K y       (uses only measured output)
 *
 *   The output feedback problem is fundamentally harder because:
 *     A_cl = A - B K C  (not A - B K), requiring simultaneous
 *     stabilization of unmeasured modes.
 *
 *   Dynamic output feedback (observer-based):
 *     ẋ̂ = A x̂ + B u + L(y - C x̂)   (observer)
 *     u = -K x̂                       (certainty-equivalence control)
 *
 * References:
 *   K. Zhou, J.C. Doyle, K. Glover, "Robust and Optimal Control", Prentice Hall, 1996
 *   B.D.O. Anderson, J.B. Moore, "Optimal Control: Linear Quadratic Methods", Dover, 2007
 *   G.E. Dullerud, F. Paganini, "A Course in Robust Control Theory", Springer, 2000
 *   MIT 6.241 Dynamic Systems & Control · Stanford ENGR207B · Caltech CDS 212
 *   ETH 151-0555 Linear System Theory · Cambridge 3F2 Systems & Control
 */
#ifndef OUTPUT_FEEDBACK_H
#define OUTPUT_FEEDBACK_H

#include <stddef.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
   L1: Core Data Types — State-Space Model, Matrix, Vector
   --------------------------------------------------------------------------- */

/** Real matrix: row-major storage, rows × cols elements */
typedef struct {
    double *data;
    int     rows;
    int     cols;
} Matrix;

/** Real vector: column vector convention */
typedef struct {
    double *data;
    int     len;
} Vector;

/**
 * @brief State-space model of an LTI system
 *
 * Continuous-time:  ẋ = A x + B u,  y = C x + D u
 * Discrete-time:    x⁺ = A x + B u,  y = C x + D u
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    Matrix *D;
    int     n;
    int     m;
    int     p;
    int     is_discrete;
    double  Ts;
} SSModel;

/**
 * @brief Output feedback controller
 *
 * Static:  u = -K y  (order = 0)
 * Dynamic: ẋ_c = A_c x_c + B_c y,  u = C_c x_c + D_c y
 */
typedef struct {
    Matrix *A_c;
    Matrix *B_c;
    Matrix *C_c;
    Matrix *D_c;
    int     n_c;
    int     is_static;
} OFController;

/**
 * @brief Observer-based output feedback controller
 *
 * Structure:
 *   ẋ̂ = A x̂ + B u + L (y - C x̂)     (state observer)
 *   u  = -K x̂                          (state feedback)
 */
typedef struct {
    Matrix *A;
    Matrix *B;
    Matrix *C;
    Matrix *K;
    Matrix *L;
    int     n;
    int     m;
    int     p;
} ObserverController;

/**
 * @brief LQG (Linear Quadratic Gaussian) controller
 *
 * Combines LQR (optimal state feedback) with Kalman filter (optimal observer).
 * LQR cost:  J = ∫ (xᵀ Q x + uᵀ R u) dt
 * Kalman:    Process noise W ~ N(0,Q_w), Measurement noise V ~ N(0,R_v)
 */
typedef struct {
    Matrix *K_lqr;
    Matrix *L_kf;
    Matrix *P_lqr;
    Matrix *P_kf;
    Matrix *Q;
    Matrix *R;
    Matrix *Q_w;
    Matrix *R_v;
    double  cost;
} LQGController;

/** Stability classification for closed-loop analysis */
typedef enum {
    OF_STABLE            = 0,
    OF_UNSTABLE          = 1,
    OF_MARGINALLY_STABLE = 2,
    OF_UNDEFINED         = -1
} of_stability_t;

/** Observer type enumeration */
typedef enum {
    OBSERVER_FULL_ORDER    = 0,
    OBSERVER_REDUCED_ORDER = 1,
    OBSERVER_KALMAN        = 2,
    OBSERVER_DEADBEAT      = 3
} observer_type_t;

/** SOF design method enumeration */
typedef enum {
    SOF_METHOD_LYAPUNOV    = 0,
    SOF_METHOD_LMI         = 1,
    SOF_METHOD_MINMAX      = 2,
    SOF_METHOD_EIGENSTRUCT = 3
} sof_method_t;

/* ---------------------------------------------------------------------------
   L3: Matrix Operations
   --------------------------------------------------------------------------- */

Matrix*  matrix_create(int rows, int cols);
Matrix*  matrix_create_from_array(int rows, int cols, const double *data);
Matrix*  matrix_eye(int n);
Matrix*  matrix_clone(const Matrix *m);
void     matrix_destroy(Matrix *m);
double   matrix_get(const Matrix *m, int i, int j);
void     matrix_set(Matrix *m, int i, int j, double val);
Matrix*  matrix_add(const Matrix *a, const Matrix *b);
Matrix*  matrix_subtract(const Matrix *a, const Matrix *b);
Matrix*  matrix_multiply(const Matrix *a, const Matrix *b);
Matrix*  matrix_scale(const Matrix *a, double alpha);
Matrix*  matrix_transpose(const Matrix *a);
double   matrix_trace(const Matrix *a);
double   matrix_frobenius_norm(const Matrix *a);
double   matrix_spectral_norm(const Matrix *a, int max_iter, double tol);
void     matrix_print(const Matrix *m, const char *name);
Vector*  matrix_solve(const Matrix *A, const Vector *b);
int      matrix_eigenvalues(const Matrix *A, double *real, double *imag, int max_iter);

SSModel* ss_create(int n, int m, int p);
SSModel* ss_create_from_data(int n, int m, int p,
                              const double *A_data, const double *B_data,
                              const double *C_data, const double *D_data,
                              int is_discrete, double Ts);
SSModel* ss_clone(const SSModel *sys);
void     ss_destroy(SSModel *sys);
void     ss_print(const SSModel *sys, const char *name);
SSModel* ss_series(const SSModel *g1, const SSModel *g2);
SSModel* ss_parallel(const SSModel *g1, const SSModel *g2);
SSModel* ss_feedback(const SSModel *G, const SSModel *H, int sign);
Matrix*  ss_freq_response(const SSModel *sys, double sigma, double omega);
int      ss_step_response(const SSModel *sys, const double *t_span, int nt, double *y_out);
int      ss_initial_response(const SSModel *sys, const double *x0,
                             const double *t_span, int nt, double *y_out);
SSModel* ss_static_output_feedback_closed_loop(const SSModel *sys, const Matrix *K);

Matrix*  lyapunov_solve_ct(const Matrix *A, const Matrix *Q);
Matrix*  lyapunov_solve_dt(const Matrix *A, const Matrix *Q);
Matrix*  are_solve_ct(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R);
Matrix*  are_solve_dt(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R);

of_stability_t ss_check_stability(const SSModel *sys, double margin);
int     lyapunov_stability_test(const Matrix *A);
Matrix* ss_controllability_matrix(const SSModel *sys);
Matrix* ss_observability_matrix(const SSModel *sys);
int     matrix_rank(const Matrix *M, double tol);

Vector* vector_create(int len);
Vector* vector_create_from_array(int len, const double *data);
void    vector_destroy(Vector *v);
Vector* vector_clone(const Vector *v);
double  vector_norm(const Vector *v);
double  vector_dot(const Vector *a, const Vector *b);
void    vector_print(const Vector *v, const char *name);

#ifdef __cplusplus
}
#endif
#endif /* OUTPUT_FEEDBACK_H */
