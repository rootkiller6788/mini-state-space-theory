#ifndef OBSERVABILITY_CORE_H
#define OBSERVABILITY_CORE_H

/**
 * mini-observability — Core Definitions and Data Structures
 * ========================================================
 *
 * L1: Definitions — StateSpace, ObsvMatrix, ObsvGramian, ObsvDecomp,
 *     PBHResult, KalmanDecomp, LieDerivative, NonlinearObsv
 * L2: Core Concepts — observability rank condition, duality, detectability,
 *     output injection, canonical decomposition
 * L3: Mathematical Structures — linear algebra (rank, nullspace, Lyapunov),
 *     Lie derivatives, differential geometry
 * L4: Fundamental Theorems — Kalman rank condition, PBH test, duality theorem,
 *     detectability condition, Gramian rank equivalence
 *
 * Reference: Kalman (1960), Gilbert (1963), Hautus (1969),
 *            Chen (1999) Linear System Theory and Design,
 *            Hermann & Krener (1977) Nonlinear Observability
 */

#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OBSV_EPS         1e-12
#define OBSV_MAX_ORDER   256
#define OBSV_RANK_TOL    1e-10
#define PBH_FREQ_SAMPLES 1000
#define GRAM_TOL          1e-12
#define LIE_MAX_DERIV     10
#define MAX_SYMBOLS       64

/* ================================================================
 * L1: Core Data Structures
 * ================================================================ */

/** Linear time-invariant state-space model
 *  dx/dt = A x + B u
 *  y     = C x + D u
 *
 *  n: number of states, m: number of inputs, p: number of outputs
 *  A: n×n system matrix (column-major layout)
 *  B: n×m input matrix
 *  C: p×n output matrix
 *  D: p×m feedthrough matrix
 */
typedef struct {
    int n, m, p;
    double *A, *B, *C, *D;
} StateSpace;

/**
 * Observability matrix O ∈ R^{(p·n)×n}
 * O = [C^T, (CA)^T, (CA^2)^T, ..., (CA^{n-1})^T]^T
 *
 * rows: p*n, cols: n
 * rank_obs: rank of O
 * is_observable: 1 if rank(O) = n, else 0
 * unobs_dim: dimension of unobservable subspace = n - rank_obs
 */
typedef struct {
    int rows, cols, rank_obs;
    double *data;         /* row-major, size rows*cols */
    double *nullspace;    /* basis for unobservable subspace, size n*unobs_dim */
    int is_observable;
    int unobs_dim;
} ObsvMatrix;

/**
 * Observability Gramian W_o = ∫_0^∞ e^{A^T t} C^T C e^{A t} dt
 * Satisfies Lyapunov equation: A^T W_o + W_o A + C^T C = 0
 *
 * n: system order
 * Wo: n×n symmetric positive semidefinite matrix (column-major)
 * cond_num: condition number of Wo
 * trace: trace of Wo (output energy)
 * rank: rank of Wo
 * is_nonsingular: 1 if Wo is full-rank (observable), else 0
 * smallest_sv: smallest singular value
 */
typedef struct {
    int n, rank;
    double *Wo;            /* column-major, n×n */
    double cond_num;
    double trace;
    double smallest_sv;
    int is_nonsingular;
} ObsvGramian;

/**
 * PBH (Popov-Belevitch-Hautus) test result
 * Tests observability via rank condition on [λI - A; C]
 *
 * is_observable: 1 if system is observable (all eigenvalues pass)
 * eigenvalues: eigenvalues of A, size n (real parts only for complex)
 * ranks: rank of [λ_i I - A; C] for each eigenvalue
 * failing_modes: indices of unobservable eigenvalues
 * num_failing: number of unobservable modes
 * n: system order
 */
typedef struct {
    int n, num_failing;
    int is_observable;
    double *eigenvalues_real;
    double *eigenvalues_imag;
    int *ranks;
    int *failing_modes;
} PBHResult;

/**
 * Kalman canonical decomposition
 * Decomposes system into observable and unobservable subsystems
 *
 * T: similarity transformation matrix, n×n (column-major)
 * Tinv: inverse of T
 * n_obs: dimension of observable subspace
 * n_unobs: dimension of unobservable subspace
 * A_obs: observable block n_obs×n_obs
 * A_21: coupling block n_unobs×n_obs
 * A_unobs: unobservable block n_unobs×n_unobs
 * B_obs: observable input block n_obs×m
 * C_obs: observable output block p×n_obs
 * observable_ss: the observable subsystem
 */
typedef struct {
    int n, n_obs, n_unobs;
    double *T, *Tinv;       /* transformation matrices */
    double *A_obs, *A_21, *A_unobs;
    double *B_obs, *B_unobs;
    double *C_obs;
    StateSpace observable_ss;
} KalmanDecomp;

/**
 * Output injection matrix L for observer design
 * A_obs = A - L C
 * L is designed to place eigenvalues of A_obs at desired locations
 */
typedef struct {
    int n, p;
    double *L;              /* n×p observer gain (column-major) */
    double *A_obs;          /* n×n observer dynamics (column-major) */
    double *eigs_obs;       /* eigenvalues of A_obs, size n */
    int is_stable;
    int is_detectable;
} ObserverGain;

/**
 * Detectability assessment result
 * A system is detectable if all unobservable modes are asymptotically stable.
 * Detectability is weaker than observability.
 */
typedef struct {
    int n;
    int is_detectable;
    int is_observable;        /* observability implies detectability */
    int num_unobs_modes;
    double *unobs_eigs_real;
    double *unobs_eigs_imag;
    int num_unstable_unobs;   /* unobservable AND unstable */
} DetectabilityResult;

/**
 * Linear functional observer structure
 * Estimates a linear combination of states: z = Kx
 * Dynamics: dẑ/dt = F ẑ + G y + H u; ẑ ∈ R^q, q ≤ n
 */
typedef struct {
    int n, p, m, q;          /* state, output, input, observer dimensions */
    double *F, *G, *H, *K;   /* F:q×q, G:q×p, H:q×m, K:q×n */
    double *T_obs;            /* T: q×n satisfying TA - FT = GC */
    int is_valid;             /* 1 if Luenberger conditions hold */
} FunctionalObserver;

/* ================================================================
 * L2: Memory Management API
 * ================================================================ */

/** Allocate and zero-initialize a StateSpace */
StateSpace ss_alloc(int n, int m, int p);

/** Free all memory associated with a StateSpace */
void ss_free(StateSpace *ss);

/** Allocate an ObsvMatrix structure */
ObsvMatrix obsv_matrix_alloc(int n, int p);

/** Free ObsvMatrix memory */
void obsv_matrix_free(ObsvMatrix *om);

/** Allocate an ObsvGramian structure */
ObsvGramian obsv_gram_alloc(int n);

/** Free ObsvGramian memory */
void obsv_gram_free(ObsvGramian *og);

/** Allocate KalmanDecomp for system of order n */
KalmanDecomp kalmandecomp_alloc(int n, int m, int p);

/** Free KalmanDecomp memory */
void kalmandecomp_free(KalmanDecomp *kd);

/** Allocate PBHResult for system of order n */
PBHResult pbh_result_alloc(int n);

/** Free PBHResult memory */
void pbh_result_free(PBHResult *pbh);

/** Allocate ObserverGain */
ObserverGain observer_gain_alloc(int n, int p);

/** Free ObserverGain */
void observer_gain_free(ObserverGain *og);

/** Allocate DetectabilityResult */
DetectabilityResult detectability_alloc(int n);

/** Free DetectabilityResult */
void detectability_free(DetectabilityResult *dr);

/** Allocate FunctionalObserver */
FunctionalObserver func_obs_alloc(int n, int p, int m, int q);

/** Free FunctionalObserver */
void func_obs_free(FunctionalObserver *fo);

/* ================================================================
 * L3: Linear Algebra Utilities
 * ================================================================ */

/** Matrix multiplication C = A * B, A:m×n, B:n×p, C:m×p (column-major) */
int mat_mul(int m, int n, int k, const double *A, const double *B, double *C);

/** Matrix transpose B = A^T, A:m×n (column-major input/output) */
void mat_transpose(int m, int n, const double *A, double *B);

/** QR decomposition with column pivoting, returns rank.
 *  A:m×n (column-major), Q:m×m, R:m×n, perm: n  */
int qr_decomp_pivot(int m, int n, double *A, double *Q, double *R, int *perm);

/** Compute matrix rank via SVD-based approach (QR+pivoting).
 *  A:m×n (column-major) */
int matrix_rank(int m, int n, const double *A);

/** Solve A^T X + X A + Q = 0 (Lyapunov equation) via Bartels-Stewart.
 *  Returns 0 on success, A:n×n, Q,X:n×n symmetric, column-major. */
int lyapunov_solve(int n, const double *A, const double *Q, double *X);

/** Solve linear system A x = b via Gaussian elimination with partial pivoting.
 *  A:n×n (column-major), b:n, x:n (output). Returns 1 on success. */
int linear_solve(int n, const double *A, const double *b, double *x);

/** Matrix inverse via LU decomposition, A:n×n (column-major) */
int mat_inverse(int n, const double *A, double *Ainv);

/** Compute eigenvalues of a real matrix via QR algorithm (real Schur).
 *  A:n×n (column-major), eig_real/imag: output arrays of size n.
 *  Returns number of QR iterations used. */
int eigen_decompose(int n, const double *A, double *eig_real, double *eig_imag);

/** Compute SVD via Golub-Reinsch (simplified). Returns singular values.
 *  A:m×n (column-major), S:min(m,n), U:m×m, Vt:n×n */
int svd_decompose(int m, int n, const double *A, double *S,
                  double *U, double *Vt);

/** Matrix norm (Frobenius) */
double frobenius_norm(int m, int n, const double *A);

/** Orthonormalize columns of A via Modified Gram-Schmidt.
 *  A:m×n (column-major), returns rank. */
int gram_schmidt(int m, int n, double *A);

/** Compute nullspace basis via SVD. A:m×n (column-major).
 *  nullspace: n×(n-rank), returns nullspace dimension. */
int nullspace_basis(int m, int n, const double *A, double *nullspace);

/* ================================================================
 * L2: Basic State-Space Utilities
 * ================================================================ */

/** Print state-space matrices to stdout */
void ss_print(const StateSpace *ss);

/** Make a copy of a StateSpace */
StateSpace ss_copy(const StateSpace *ss);

/** Set a state-space to identity system (n×n identity for A) */
void ss_set_identity(StateSpace *ss);

/** Build a companion-form SISO state-space from transfer function
 *  G(s) = (b0 s^n-1 + ... + b_{n-1}) / (s^n + a1 s^{n-1} + ... + an) */
StateSpace tf_to_ss_companion(int n, const double *num, const double *den);

/** Build a block-diagonal state-space model */
StateSpace ss_diag(int n, const double *poles);

/** Compute the rank of the controllability matrix of the dual system */
int controllability_rank(const StateSpace *ss);

#endif /* OBSERVABILITY_CORE_H */
