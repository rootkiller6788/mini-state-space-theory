/**
 * @file ss_model.h
 * @brief State-space model type definitions and core operations
 *
 * L1 --- Definitions: State-space representation (A,B,C,D), state vector,
 * continuous/discrete-time models, eigenvalues, state transition matrix.
 *
 * The state-space representation of a linear time-invariant (LTI) system:
 *
 *   Continuous-time:  dx/dt = A x + B u
 *                      y    = C x + D u
 *
 *   Discrete-time:    x[k+1] = A x[k] + B u[k]
 *                      y[k]   = C x[k] + D u[k]
 *
 * Course alignment:
 *   MIT 6.241 Dynamic Systems & Control
 *   Stanford ENGR 207B Linear Control Systems
 *   Berkeley ME 232 Advanced Control Systems
 *   Caltech CDS 110 Introduction to Control Systems
 *   ETH 151-0555 Linear System Theory
 *   Cambridge 3F2 Systems & Control
 *
 * Textbook: Chen, "Linear System Theory and Design" (1999)
 *           Ogata, "Modern Control Engineering" (2010)
 */

#ifndef SS_MODEL_H
#define SS_MODEL_H

#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1: Core Type --- Dynamic Matrix
 * ========================================================================== */

/** Dense matrix stored in row-major order */
typedef struct {
    double *data;
    int     rows;
    int     cols;
    int     owner;
} Matrix;

/* ==========================================================================
 * L1: Core Type --- State-Space Model
 * ========================================================================== */

typedef enum {
    SS_CONTINUOUS,
    SS_DISCRETE
} SSTimeDomain;

typedef struct {
    Matrix A;
    Matrix B;
    Matrix C;
    Matrix D;
    int    n;
    int    m;
    int    p;
    SSTimeDomain domain;
    int    owns_data;
} StateSpace;

/* ==========================================================================
 * L1: Core Type --- State Vector
 * ========================================================================== */

typedef struct {
    double *data;
    int     n;
    int     owner;
} StateVector;

/* ==========================================================================
 * L1: Core Type --- Complex Eigenvalue
 * ========================================================================== */

typedef struct {
    double re;
    double im;
} ComplexEigenvalue;

typedef struct {
    ComplexEigenvalue *values;
    Matrix            *vectors;
    int                n;
} EigenDecomp;

/* ==========================================================================
 * L1: Core Type --- System Response
 * ========================================================================== */

typedef struct {
    double *t;
    double *y;
    double *x;
    int     npoints;
    int     p;
    int     n;
} SystemResponse;

/* ==========================================================================
 * L2: Core Concept --- Transfer Function
 * ========================================================================== */

typedef struct {
    double *num;
    double *den;
    int     num_order;
    int     den_order;
} TransferFunction;

/* ==========================================================================
 * L2: Core Concept --- Frequency Response Point
 * ========================================================================== */

typedef struct {
    double omega;
    double magnitude;
    double phase;
    double real;
    double imag;
} FrequencyPoint;

/* ==========================================================================
 * Matrix Memory Management
 * ========================================================================== */

Matrix matrix_alloc(int rows, int cols);
Matrix matrix_view(double *data, int rows, int cols);
void matrix_free(Matrix *mat);
Matrix matrix_copy(const Matrix *mat);
void matrix_zero(Matrix *mat);
void matrix_eye(Matrix *mat);
void matrix_fill(Matrix *mat, double val);

/* ==========================================================================
 * Matrix Access (inline)
 * ========================================================================== */

static inline double matrix_get(const Matrix *mat, int i, int j) {
    return mat->data[i * mat->cols + j];
}

static inline void matrix_set(Matrix *mat, int i, int j, double val) {
    mat->data[i * mat->cols + j] = val;
}

static inline int matrix_is_square(const Matrix *mat) {
    return mat->rows == mat->cols;
}

static inline int matrix_size_eq(const Matrix *a, const Matrix *b) {
    return a->rows == b->rows && a->cols == b->cols;
}

/* ==========================================================================
 * Matrix Arithmetic Operations
 * ========================================================================== */

int matrix_add(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_sub(const Matrix *A, const Matrix *B, Matrix *C);
int matrix_mul(const Matrix *A, const Matrix *B, Matrix *C);
void matrix_scale(const Matrix *A, double alpha, Matrix *B);
int matrix_mul_add(const Matrix *A, const Matrix *B, double beta, Matrix *C);
void matrix_transpose(const Matrix *A, Matrix *B);

/* ==========================================================================
 * Matrix Norms and Properties
 * ========================================================================== */

double matrix_norm_fro(const Matrix *A);
double matrix_norm_inf(const Matrix *A);
double matrix_norm_1(const Matrix *A);
double matrix_trace(const Matrix *A);
double matrix_det(const Matrix *A);
int matrix_rank(const Matrix *A, double tol);

/* ==========================================================================
 * Matrix Decompositions
 * ========================================================================== */

int matrix_lu(Matrix *A, int *pivot);
void matrix_lu_solve(const Matrix *LU, const int *pivot, double *b, int n);
int matrix_solve(const Matrix *A, const double *b, double *x);
int matrix_inv(const Matrix *A, Matrix *A_inv);

/* ==========================================================================
 * Matrix Polynomial and Exponential
 * ========================================================================== */

void matrix_poly(const Matrix *A, const double *coeffs, int k, Matrix *result);
void matrix_exp(const Matrix *A, Matrix *expA);
void matrix_exp_mul_vec(const Matrix *A, double t, const double *v, double *w, int n);

/* ==========================================================================
 * Eigenvalue Computation
 * ========================================================================== */

EigenDecomp eigen_decomp(const Matrix *A);
void eigen_free(EigenDecomp *ed);
int eigen_all_stable_ct(const EigenDecomp *ed, double margin);
int eigen_all_stable_dt(const EigenDecomp *ed, double margin);
double eigen_spectral_radius(const EigenDecomp *ed);
double eigen_spectral_abscissa(const EigenDecomp *ed);

/* ==========================================================================
 * State-Space Model Construction
 * ========================================================================== */

StateSpace ss_alloc(int n, int m, int p, SSTimeDomain domain);
void ss_free(StateSpace *sys);
StateSpace ss_copy(const StateSpace *sys);
void ss_set_A(StateSpace *sys, const double *A_data);
void ss_set_B(StateSpace *sys, const double *B_data);
void ss_set_C(StateSpace *sys, const double *C_data);
void ss_set_D(StateSpace *sys, const double *D_data);
int ss_check_consistency(const StateSpace *sys);

/* ==========================================================================
 * State Vector Operations
 * ========================================================================== */

StateVector sv_alloc(int n);
void sv_free(StateVector *x);
void ss_state_derivative(const StateSpace *sys, const double *x, const double *u, double *dx);
void ss_output(const StateSpace *sys, const double *x, const double *u, double *y);
void ss_state_next(const StateSpace *sys, const double *x, const double *u, double *x_next);

/* ==========================================================================
 * State Transition Matrix
 * ========================================================================== */

void ss_transition_matrix(const StateSpace *sys, double t, Matrix *Phi);

/* ==========================================================================
 * System Simulation
 * ========================================================================== */

typedef void (*InputFunction)(double t, double *u_out, int m);

SystemResponse ss_simulate_rk4(const StateSpace *sys, double tspan[2],
                                int npoints, const double *x0,
                                InputFunction u_func);
SystemResponse ss_simulate_discrete(const StateSpace *sys, int k_start,
                                     int k_end, const double *x0,
                                     const double *u_seq);
void resp_free(SystemResponse *resp);

/* ==========================================================================
 * Step and Impulse Response
 * ========================================================================== */

SystemResponse ss_step_response(const StateSpace *sys, double t_end, int npoints);
SystemResponse ss_impulse_response(const StateSpace *sys, double t_end, int npoints);

/* ==========================================================================
 * Transfer Function from State-Space
 * ========================================================================== */

TransferFunction ss_to_tf(const StateSpace *sys);
void tf_free(TransferFunction *tf);
int tf_eval(const TransferFunction *tf, double sigma, double omega,
            double *re_out, double *im_out);
int ss_dc_gain(const StateSpace *sys, Matrix *gain);

/* ==========================================================================
 * Frequency Response
 * ========================================================================== */

FrequencyPoint ss_freq_response(const StateSpace *sys, double omega);
FrequencyPoint* ss_freq_response_range(const StateSpace *sys,
                                        const double *omegas, int npoints);
double ss_bode_mag(const StateSpace *sys, double omega);
double ss_bode_phase(const StateSpace *sys, double omega);

/* ==========================================================================
 * Stability Analysis (L4)
 * ========================================================================== */

int ss_is_stable_ct(const StateSpace *sys);
int ss_is_stable_dt(const StateSpace *sys);
double ss_stability_margin(const StateSpace *sys);
int ss_lyapunov_ct(const Matrix *A, const Matrix *Q, Matrix *P);
int ss_lyapunov_dt(const Matrix *A, const Matrix *Q, Matrix *P);

/* ==========================================================================
 * Canonical State-Space Realizations (L6)
 * ========================================================================== */

StateSpace ss_controllable_canonical(const double *num, const double *den, int order);
StateSpace ss_observable_canonical(const double *num, const double *den, int order);
StateSpace ss_modal_canonical(const double *eigenvalues, int n);
StateSpace ss_jordan_canonical(const double *eigenvalues, const int *multiplicities,
                                int n_blocks, int n);

/* ==========================================================================
 * State-Space Interconnection (L5)
 * ========================================================================== */

StateSpace ss_series(const StateSpace *sys1, const StateSpace *sys2);
StateSpace ss_parallel(const StateSpace *sys1, const StateSpace *sys2);
StateSpace ss_feedback(const StateSpace *sys1, const StateSpace *sys2);

/* ==========================================================================
 * Discrete-Time Conversion (L5)
 * ========================================================================== */

StateSpace ss_c2d_zoh(const StateSpace *sys_ct, double Ts);
StateSpace ss_c2d_tustin(const StateSpace *sys_ct, double Ts);
StateSpace ss_d2c_zoh(const StateSpace *sys_dt, double Ts);

/* ==========================================================================
 * Model Order Reduction (L8)
 * ========================================================================== */

StateSpace ss_balanced_truncation(const StateSpace *sys, int r);
int ss_hankel_singular_values(const StateSpace *sys, double *hsv);

/* ==========================================================================
 * Utility Functions
 * ========================================================================== */

void ss_print(const StateSpace *sys);
void matrix_print(const Matrix *mat, const char *name);
void eigen_print(const EigenDecomp *ed);

static inline int ss_order(const StateSpace *sys) { return sys->n; }
static inline int ss_num_inputs(const StateSpace *sys) { return sys->m; }
static inline int ss_num_outputs(const StateSpace *sys) { return sys->p; }

#endif /* SS_MODEL_H */
