/**
 * @file similarity_transform.h
 * @brief Similarity Transformations in State-Space Theory
 *
 * L1 — Definitions: State-space representation, similarity transformation
 *      x = Tz,  A~ = TAT^{-1},  B~ = TB,  C~ = CT^{-1},  D~ = D
 * L2 — Core Concepts: Equivalence classes, invariance of I/O behavior,
 *      coordinate-free system properties
 * L3 — Mathematical Structures: Linear algebra — invertible matrices,
 *      change of basis, matrix exponentials under similarity
 * L4 — Fundamental Laws: Eigenvalue invariance, transfer function
 *      invariance, Markov parameter invariance
 * L5 — Computational Methods: Matrix inversion, determinant, eigenvalues,
 *      eigenvectors, transformation application
 *
 * Course alignment:
 *   MIT 6.241 — Dynamic Systems & Control (similarity transforms, canonical forms)
 *   MIT 6.302 — Feedback Systems (state-space to transfer function)
 *   Stanford ENGR207B — Linear Dynamical Systems (coordinate transforms)
 *   Berkeley EE221A — Linear System Theory (equivalence transformations)
 *   ETH 151-0563 — Robust Control (realization theory)
 *   Cambridge 3F2 — Systems & Control (state transformations)
 *   Tsinghua — Modern Control Theory (线性变换)
 *
 * Textbooks:
 *   Chen, "Linear System Theory and Design" (1999)
 *   Kailath, "Linear Systems" (1980)
 *   Antsaklis & Michel, "A Linear Systems Primer" (2007)
 *   Brogan, "Modern Control Theory" (1991)
 */

#ifndef SIMILARITY_TRANSFORM_H
#define SIMILARITY_TRANSFORM_H

#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Core Data Types — Matrix and State-Space Model
 * ========================================================================= */

/** @brief Dense matrix of double-precision reals.
 *  Data stored row-major: data[i][j] is element at row i, column j.
 *  O(rows*cols) storage. */
typedef struct {
    double **data;
    int     rows;
    int     cols;
} Matrix;

/** @brief Linear time-invariant (LTI) state-space model
 *  dx/dt = A x + B u,  y = C x + D u
 *  n = state dim, m = inputs, p = outputs */
typedef struct {
    Matrix A;
    Matrix B;
    Matrix C;
    Matrix D;
    int    n;
    int    m;
    int    p;
} SSModel;

/* =========================================================================
 * L1/L2: Matrix Lifecycle Operations
 * ========================================================================= */

Matrix* matrix_create(int rows, int cols);
void    matrix_destroy(Matrix *m);
Matrix* matrix_identity(int n);
Matrix* matrix_copy(const Matrix *m);
void    matrix_fill(Matrix *m, double v);
double  matrix_get(const Matrix *m, int i, int j);
void    matrix_set(Matrix *m, int i, int j, double v);

/* =========================================================================
 * L2/L3: Matrix Arithmetic Operations
 * ========================================================================= */

Matrix* matrix_add(const Matrix *a, const Matrix *b);
Matrix* matrix_subtract(const Matrix *a, const Matrix *b);
Matrix* matrix_multiply(const Matrix *a, const Matrix *b);
Matrix* matrix_scale(const Matrix *a, double s);
Matrix* matrix_transpose(const Matrix *a);

/* =========================================================================
 * L3/L4: Advanced Matrix Operations
 * ========================================================================= */

double  matrix_determinant(const Matrix *a);
double  matrix_trace(const Matrix *a);
Matrix* matrix_inverse(const Matrix *a);
Matrix* matrix_solve(const Matrix *A, const Matrix *b);
double  matrix_frobenius_norm(const Matrix *a);
double* matrix_eigenvalues(const Matrix *a, int max_iter, double tol);
double  matrix_spectral_norm(const Matrix *a, int max_iter, double tol);
Matrix* matrix_exponential(const Matrix *a, int terms);
Matrix* matrix_polynomial(const Matrix *a, const double *coeffs, int deg);

/* =========================================================================
 * L1/L3: Resolvent and Preliminary Computations
 * ========================================================================= */

Matrix* matrix_resolvent(const Matrix *A, double s_re, double s_im);
Matrix** ss_markov_parameters(const SSModel *sys, int K);

/* =========================================================================
 * L1: State-Space Model Lifecycle
 * ========================================================================= */

SSModel* ss_model_create(int n, int m, int p);
void     ss_model_destroy(SSModel *sys);
SSModel* ss_model_copy(const SSModel *sys);
void     ss_model_print(const SSModel *sys);

/* =========================================================================
 * L1/L2: Similarity Transformation Operations
 * ========================================================================= */

SSModel* ss_similarity_transform(const SSModel *sys, const Matrix *T);
double   ss_verify_eigenvalue_invariance(const SSModel *sys, const Matrix *T,
                                          int max_iter, double tol);
double   ss_verify_transfer_function_invariance(const SSModel *sys,
                                                 const Matrix *T, int K);
Matrix*  ss_compute_transformation(const SSModel *sys1, const SSModel *sys2);

/* =========================================================================
 * L4: Invariance Theorem Verifications
 * ========================================================================= */

int     ss_controllability_rank_invariant(const SSModel *sys, const Matrix *T,
                                           double tol);
int     ss_observability_rank_invariant(const SSModel *sys, const Matrix *T,
                                         double tol);
Matrix* ss_controllability_matrix(const SSModel *sys);
Matrix* ss_observability_matrix(const SSModel *sys);

/* =========================================================================
 * L5: Utility — Matrix output and comparison
 * ========================================================================= */

void   matrix_print(const Matrix *m, const char *label);
double matrix_compare(const Matrix *a, const Matrix *b);

#endif /* SIMILARITY_TRANSFORM_H */
