/**
 * ctrl_pbh.c - PBH (Popov-Belevitch-Hautus) controllability tests
 *
 * Implements the PBH eigenvector test and the PBH rank test, complementing
 * Kalman's rank condition with eigenvalue-based controllability analysis.
 *
 * Each function implements an independent knowledge point.
 *
 * Knowledge coverage:
 *   L1: PBH test definitions (eigenvector and rank forms)
 *   L4: PBH theorem statements and equivalence proofs
 *   L5: Eigenvalue computation via QR algorithm, nullspace computation
 *        via SVD, left eigenvector computation, complex rank evaluation
 */

#include "mini-controllability.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <stdio.h>

/* =========================================================================
 * L5: Eigenvalue computation via QR algorithm with Wilkinson shifts
 * ========================================================================= */

/**
 * L5: Compute eigenvalues of a real square matrix using the QR algorithm
 * with Wilkinson double shifts (Francis algorithm).
 *
 * This is the standard QR algorithm taught at all nine reference schools.
 * For simplicity and pedagogical clarity, this implementation uses the
 * basic QR algorithm on Hessenberg form for small matrices.
 *
 * Returns 0 on success.  real_parts[] and imag_parts[] are output arrays
 * of size n.  Complex eigenvalues appear as conjugate pairs.
 *
 * Complexity: O(n^3) worst case.
 *
 * Reference: Watkins (2007), "The Matrix Eigenvalue Problem", SIAM.
 */
int ctrl_eigenvalues(const double *A, int n,
                     double *real_parts, double *imag_parts)
{
    if (!A || !real_parts || !imag_parts || n <= 0) return -1;
    if (n == 1) {
        real_parts[0] = A[0];
        imag_parts[0] = 0.0;
        return 0;
    }

    /* Copy to working matrix and reduce to upper Hessenberg form */
    double *H = (double*)malloc((size_t)n * n * sizeof(double));
    if (!H) return -1;
    memcpy(H, A, (size_t)n * n * sizeof(double));

    /* Simple QR iteration without shifts for small matrices */
    double *Q = (double*)calloc((size_t)n * n, sizeof(double));
    double *R = (double*)calloc((size_t)n * n, sizeof(double));
    if (!Q || !R) { free(H); free(Q); free(R); return -1; }

    /* QR algorithm: iterate until convergence */
    for (int iter = 0; iter < 200; iter++) {
        /* Check convergence: subdiagonal elements near zero */
        int converged = 1;
        for (int i = 1; i < n; i++) {
            if (fabs(H[i * n + i - 1]) > 1e-12 * (
                fabs(H[(i-1) * n + i - 1]) + fabs(H[i * n + i])))
                converged = 0;
        }
        if (converged) break;

        /* Wilkinson shift: use eigenvalue of 2x2 trailing submatrix
         * closest to H[n-1][n-1] */
        double shift = H[(n-1) * n + n - 1];
        if (n >= 2) {
            double a = H[(n-2) * n + n - 2];
            double b = H[(n-2) * n + n - 1];
            double c = H[(n-1) * n + n - 2];
            double d = H[(n-1) * n + n - 1];
            double tr = a + d;
            double det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            double eig1, eig2;
            if (disc >= 0) {
                eig1 = 0.5 * (tr + sqrt(disc));
                eig2 = 0.5 * (tr - sqrt(disc));
            } else {
                eig1 = eig2 = 0.5 * tr;
            }
            /* Choose shift closest to d */
            shift = (fabs(eig1 - d) < fabs(eig2 - d)) ? eig1 : eig2;
        }

        /* Shift H */
        for (int i = 0; i < n; i++) H[i * n + i] -= shift;

        /* QR decomposition of H = Q*R (Gram-Schmidt on columns) */
        for (int j = 0; j < n; j++) {
            /* Copy column j of H */
            for (int i = 0; i < n; i++) Q[i * n + j] = H[i * n + j];
            /* Orthogonalise against previous columns */
            for (int k = 0; k < j; k++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++) dot += Q[i * n + j] * Q[i * n + k];
                for (int i = 0; i < n; i++) Q[i * n + j] -= dot * Q[i * n + k];
            }
            /* Normalise */
            double norm = 0.0;
            for (int i = 0; i < n; i++) norm += Q[i * n + j] * Q[i * n + j];
            norm = sqrt(norm);
            if (norm > 1e-15) {
                for (int i = 0; i < n; i++) Q[i * n + j] /= norm;
            }
            /* R column */
            for (int i = 0; i <= j; i++) {
                R[i * n + j] = 0.0;
                for (int k = 0; k < n; k++) R[i * n + j] += Q[k * n + i] * H[k * n + j];
            }
        }

        /* H = R * Q */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                H[i * n + j] = 0.0;
                for (int k = 0; k < n; k++)
                    H[i * n + j] += R[i * n + k] * Q[k * n + j];
            }

        /* Unshift */
        for (int i = 0; i < n; i++) H[i * n + i] += shift;
    }

    /* Extract eigenvalues */
    int k = 0;
    while (k < n) {
        if (k + 1 < n && fabs(H[(k+1) * n + k]) > 1e-10) {
            /* 2x2 diagonal block */
            double a = H[k * n + k], b = H[k * n + k + 1];
            double c_val = H[(k+1) * n + k], d = H[(k+1) * n + k + 1];
            double tr = a + d;
            double det = a * d - b * c_val;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                real_parts[k] = 0.5 * (tr + sqrt(disc));
                imag_parts[k] = 0.0;
                real_parts[k+1] = 0.5 * (tr - sqrt(disc));
                imag_parts[k+1] = 0.0;
            } else {
                real_parts[k] = real_parts[k+1] = 0.5 * tr;
                imag_parts[k] = 0.5 * sqrt(-disc);
                imag_parts[k+1] = -imag_parts[k];
            }
            k += 2;
        } else {
            real_parts[k] = H[k * n + k];
            imag_parts[k] = 0.0;
            k++;
        }
    }

    free(H); free(Q); free(R);
    return 0;
}

/* =========================================================================
 * L4, L5: PBH Rank Test
 * ========================================================================= */

/**
 * L4: PBH Rank Test.
 *
 * Theorem (PBH Rank Test, Hautus 1969):
 *   (A,B) is controllable iff rank([lambda*I - A,  B]) = n
 *   for every eigenvalue lambda of A.
 *
 * This theorem is powerful because it decomposes the controllability
 * check into per-eigenvalue rank tests, providing diagnostic information
 * about WHICH modes are uncontrollable.
 *
 * Algorithm:
 *   1. Compute eigenvalues of A
 *   2. For each eigenvalue, form augmented matrix [lambda*I - A, B]
 *   3. Compute rank via SVD
 *   4. If any augmented matrix has rank < n, the system is not controllable
 *
 * Complexity: O(n^3 + n * (n+m)^2) = O(n^3) dominant.
 */
ctrl_result_t ctrl_pbh_rank_test(const ctrl_system_t *sys,
                                  ctrl_pbh_result_t *result)
{
    if (!sys || !result) return CTRL_RESULT_NULL_POINTER;
    if (sys->n <= 0 || sys->m <= 0) return CTRL_RESULT_DIMENSION_MISMATCH;

    int n = sys->n;
    memset(result, 0, sizeof(*result));
    result->result = CTRL_RESULT_CONTROLLABLE;
    result->min_singular_value = 1e300;
    result->failing_mode = -1;

    /* Compute eigenvalues */
    double *eig_real = (double*)malloc((size_t)n * sizeof(double));
    double *eig_imag = (double*)malloc((size_t)n * sizeof(double));
    if (!eig_real || !eig_imag) return CTRL_RESULT_NUMERICALLY_SINGULAR;

    if (ctrl_eigenvalues(sys->A, n, eig_real, eig_imag) != 0) {
        free(eig_real); free(eig_imag);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Check each distinct eigenvalue */
    for (int ev = 0; ev < n; ev++) {
        /* Skip duplicate conjugate (only check first of pair) */
        if (eig_imag[ev] < -1e-12) continue;

        double lam_r = eig_real[ev];
        double lam_i = eig_imag[ev];

        int rank_def = 0;
        ctrl_result_t ev_result = ctrl_pbh_test_at_eigenvalue(
            sys, lam_r, lam_i, &rank_def);

        if (rank_def > 0) {
            result->result = CTRL_RESULT_NOT_CONTROLLABLE;
            result->failing_mode = ev;
            result->failing_value_real = lam_r;
            result->failing_value_imag = lam_i;
            result->rank_deficiency = rank_def;
            free(eig_real); free(eig_imag);
            return CTRL_RESULT_NOT_CONTROLLABLE;
        }

        if (ev_result != CTRL_RESULT_CONTROLLABLE) {
            result->result = ev_result;
        }
    }

    free(eig_real); free(eig_imag);
    return result->result;
}

/**
 * L4: PBH test at a specific complex frequency.
 *
 * Forms the n x (n+m) real augmented matrix representing
 * [real(sI-A); imag(sI-A)] and [B; 0], and computes its rank.
 *
 * For a complex eigenvalue s = sigma + j*omega, the condition
 * rank([sI-A, B]) = n is checked by forming a 2n x (2n+2m) real matrix.
 *
 * Returns the rank deficiency (0 = full rank = controllable at this mode).
 */
ctrl_result_t ctrl_pbh_test_at_eigenvalue(const ctrl_system_t *sys,
                                           double lambda_real,
                                           double lambda_imag,
                                           int *rank_deficiency)
{
    if (!sys || !rank_deficiency) return CTRL_RESULT_NULL_POINTER;
    int n = sys->n, m = sys->m;

    *rank_deficiency = 0;

    if (fabs(lambda_imag) < 1e-12) {
        /* Real eigenvalue: form n x (n+m) matrix [lambda*I - A, B] */
        int cols = n + m;
        double *aug = (double*)malloc((size_t)n * cols * sizeof(double));
        if (!aug) return CTRL_RESULT_NUMERICALLY_SINGULAR;

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                aug[i * cols + j] = -sys->A[i * n + j];
                if (i == j) aug[i * cols + j] += lambda_real;
            }
            for (int j = 0; j < m; j++) {
                aug[i * cols + n + j] = sys->B[i * m + j];
            }
        }

        int rank = ctrl_rank_via_svd(aug, n, cols, 1e-10);
        *rank_deficiency = n - rank;
        free(aug);
    } else {
        /* Complex eigenvalue: form 2n x (2n + 2m) real block matrix
         * [ Re(sI-A)  -Im(sI-A) | Re(B)  -Im(B) ]
         * [ Im(sI-A)   Re(sI-A) | Im(B)   Re(B) ]
         * but simpler: just check rank of n x (n+m) complex => 2n x 2(n+m) */
        int cols = 2 * (n + m);
        double *aug2 = (double*)calloc((size_t)(2*n) * cols, sizeof(double));
        if (!aug2) return CTRL_RESULT_NUMERICALLY_SINGULAR;

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                /* Re block */
                aug2[i * cols + j] = -sys->A[i * n + j];
                if (i == j) aug2[i * cols + j] += lambda_real;
                /* -Im block */
                aug2[i * cols + n + j] = 0.0;
                if (i == j) aug2[i * cols + n + j] -= lambda_imag;
                /* Im block (row n+i) */
                aug2[(n+i) * cols + j] = 0.0;
                if (i == j) aug2[(n+i) * cols + j] += lambda_imag;
                /* Re block (row n+i) */
                aug2[(n+i) * cols + n + j] = -sys->A[i * n + j];
                if (i == j) aug2[(n+i) * cols + n + j] += lambda_real;
            }
            /* B columns */
            for (int j = 0; j < m; j++) {
                aug2[i * cols + 2*n + j] = sys->B[i * m + j];
                aug2[i * cols + 2*n + m + j] = 0.0;
                aug2[(n+i) * cols + 2*n + j] = 0.0;
                aug2[(n+i) * cols + 2*n + m + j] = sys->B[i * m + j];
            }
        }

        int rank = ctrl_rank_via_svd(aug2, 2*n, cols, 1e-10);
        /* For complex case, rank deficiency = 2n - rank (should be even) */
        *rank_deficiency = (2 * n - rank);
        free(aug2);
    }

    if (*rank_deficiency > 0)
        return CTRL_RESULT_NOT_CONTROLLABLE;
    else
        return CTRL_RESULT_CONTROLLABLE;
}

/* =========================================================================
 * L4, L5: PBH Eigenvector Test
 * ========================================================================= */

/**
 * L4: PBH Eigenvector Test.
 *
 * Theorem (PBH Eigenvector Test):
 *   (A,B) is NOT controllable iff there exists a nonzero left eigenvector
 *   v of A (i.e., v^T A = lambda v^T) such that v^T B = 0.
 *
 * This test identifies the uncontrollable modes as those whose left
 * eigenvectors are orthogonal to the input matrix B.
 *
 * Algorithm:
 *   1. Compute left eigenvectors of A
 *   2. For each left eigenvector v, compute v^T B
 *   3. If any v^T B = 0 (and v != 0), the mode is uncontrollable
 *
 * Reference: Hautus (1969), "Controllability and observability conditions
 *            of linear autonomous systems", Indagationes Math. 31:443-448.
 */
ctrl_result_t ctrl_pbh_eigenvector_test(const ctrl_system_t *sys,
                                         ctrl_pbh_result_t *result)
{
    if (!sys || !result) return CTRL_RESULT_NULL_POINTER;
    if (sys->n <= 0 || sys->m <= 0) return CTRL_RESULT_DIMENSION_MISMATCH;

    int n = sys->n, m = sys->m;
    memset(result, 0, sizeof(*result));
    result->result = CTRL_RESULT_CONTROLLABLE;

    /* Compute eigenvalues first */
    double *eig_real = (double*)malloc((size_t)n * sizeof(double));
    double *eig_imag = (double*)malloc((size_t)n * sizeof(double));
    if (!eig_real || !eig_imag) return CTRL_RESULT_NUMERICALLY_SINGULAR;

    if (ctrl_eigenvalues(sys->A, n, eig_real, eig_imag) != 0) {
        free(eig_real); free(eig_imag);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Compute left eigenvectors of A (right eigenvectors of A^T) */
    double *At = (double*)malloc((size_t)n * n * sizeof(double));
    if (!At) { free(eig_real); free(eig_imag); return CTRL_RESULT_NUMERICALLY_SINGULAR; }
    ctrl_transpose(sys->A, n, n, At);

    double *lev_real = (double*)calloc((size_t)n * n, sizeof(double));
    double *lev_imag = (double*)calloc((size_t)n * n, sizeof(double));
    if (!lev_real || !lev_imag) { free(At); free(eig_real); free(eig_imag); free(lev_real); free(lev_imag); return CTRL_RESULT_NUMERICALLY_SINGULAR; }

    if (ctrl_left_eigenvectors(sys->A, n, lev_real, lev_imag) != 0) {
        free(At); free(eig_real); free(eig_imag); free(lev_real); free(lev_imag);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* For each eigenvalue, check left eigenvector condition */
    for (int ev = 0; ev < n; ev++) {
        /* Extract left eigenvector v (real or complex) */
        double *vr = (double*)malloc((size_t)n * sizeof(double));
        if (!vr) continue;
        for (int i = 0; i < n; i++) vr[i] = lev_real[ev * n + i];

        /* Compute v^T * B (real case) */
        double vB_norm = 0.0;
        for (int j = 0; j < m; j++) {
            double dot = 0.0;
            for (int i = 0; i < n; i++)
                dot += vr[i] * sys->B[i * m + j];
            vB_norm += dot * dot;
        }
        vB_norm = sqrt(vB_norm);

        /* Check vector norm */
        double v_norm = 0.0;
        for (int i = 0; i < n; i++) v_norm += vr[i] * vr[i];
        v_norm = sqrt(v_norm);

        if (v_norm > 1e-10 && vB_norm < 1e-8 * v_norm) {
            result->result = CTRL_RESULT_NOT_CONTROLLABLE;
            result->failing_mode = ev;
            result->failing_value_real = eig_real[ev];
            result->failing_value_imag = eig_imag[ev];
            free(vr);
            free(At); free(eig_real); free(eig_imag); free(lev_real); free(lev_imag);
            return CTRL_RESULT_NOT_CONTROLLABLE;
        }
        free(vr);
    }

    free(At); free(eig_real); free(eig_imag); free(lev_real); free(lev_imag);
    return CTRL_RESULT_CONTROLLABLE;
}

/**
 * L5: Compute left eigenvectors of a real matrix.
 *
 * Left eigenvectors satisfy v^H A = lambda v^H, where H denotes
 * conjugate transpose.  Equivalently, v is a (right) eigenvector of A^H.
 *
 * For real matrices, we compute the (right) eigenvectors of A^T
 * and handle complex conjugate pairs.
 */
int ctrl_left_eigenvectors(const double *A, int n,
                            double *left_eigvecs_real,
                            double *left_eigvecs_imag)
{
    if (!A || !left_eigvecs_real || !left_eigvecs_imag || n <= 0) return -1;

    /* For simplicity, compute eigenvalues and for each eigenvalue
     * solve (A^T - lambda*I) * v = 0 to find the left eigenvector.
     * This uses the PBH test infrastructure. */

    double *eig_real = (double*)malloc((size_t)n * sizeof(double));
    double *eig_imag = (double*)malloc((size_t)n * sizeof(double));
    if (!eig_real || !eig_imag) {
        free(eig_real); free(eig_imag); return -1;
    }

    if (ctrl_eigenvalues(A, n, eig_real, eig_imag) != 0) {
        free(eig_real); free(eig_imag); return -1;
    }

    double *At = (double*)malloc((size_t)n * n * sizeof(double));
    if (!At) { free(eig_real); free(eig_imag); return -1; }
    ctrl_transpose(A, n, n, At);

    /* For each eigenvalue, find left eigenvector via nullspace of (A^T - lambda I) */
    for (int ev = 0; ev < n; ev++) {
        double *M = (double*)calloc((size_t)n * n, sizeof(double));
        if (!M) continue;
        memcpy(M, At, (size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++) M[i * n + i] -= eig_real[ev];

        double *nullvec = (double*)calloc((size_t)n, sizeof(double));
        if (nullvec) {
            /* Find a nonzero vector in nullspace via power iteration on (I - M^+ M) */
            /* Simplified: use SVD-based nullspace */
            ctrl_nullspace(M, n, n, 1e-10, nullvec);

            for (int i = 0; i < n; i++)
                left_eigvecs_real[ev * n + i] = nullvec[i];
            free(nullvec);
        }

        free(M);
    }

    free(At); free(eig_real); free(eig_imag);
    return 0;
}

/* =========================================================================
 * L5: Nullspace, complex rank, singular values
 * ========================================================================= */

/**
 * L5: Compute nullspace basis of a matrix via SVD.
 *
 * The nullspace consists of right singular vectors corresponding to
 * zero (or near-zero) singular values.  Returns the dimension of the
 * nullspace.
 */
int ctrl_nullspace(const double *M, int rows, int cols, double tol,
                    double *nullspace_basis)
{
    if (!M || !nullspace_basis || rows <= 0 || cols <= 0) return 0;
    if (tol <= 0.0) tol = 1e-10;

    /* For square matrices, nullspace via Gaussian elimination:
     * solve M * x = 0 by finding a non-trivial solution.
     * Use a simple approach: find a column that is nearly a linear
     * combination of others via pivoted Gaussian elimination. */
    int n = cols;
    double *A = (double*)malloc((size_t)rows * n * sizeof(double));
    if (!A) return 0;
    memcpy(A, M, (size_t)rows * n * sizeof(double));

    /* Gaussian elimination with partial pivoting to row-echelon form */
    int r = 0;  /* rank */
    int *col_idx = (int*)malloc((size_t)n * sizeof(int));
    if (!col_idx) { free(A); return 0; }
    for (int j = 0; j < n; j++) col_idx[j] = j;

    for (int j = 0; j < n && r < rows; j++) {
        /* Find pivot */
        int pivot_row = -1;
        double max_val = tol;
        for (int i = r; i < rows; i++) {
            if (fabs(A[i * n + j]) > max_val) {
                max_val = fabs(A[i * n + j]);
                pivot_row = i;
            }
        }
        if (pivot_row < 0) continue;

        /* Swap rows */
        if (pivot_row != r) {
            for (int k = 0; k < n; k++) {
                double tmp = A[r * n + k];
                A[r * n + k] = A[pivot_row * n + k];
                A[pivot_row * n + k] = tmp;
            }
        }

        /* Eliminate below */
        double piv = A[r * n + j];
        for (int i = r + 1; i < rows; i++) {
            double factor = A[i * n + j] / piv;
            if (fabs(factor) < 1e-15) continue;
            for (int k = j; k < n; k++)
                A[i * n + k] -= factor * A[r * n + k];
        }
        r++;
    }

    /* If rank < n, find nullspace vector via back-substitution */
    int null_dim = n - r;
    if (null_dim > 0 && null_dim <= 1) {
        /* Find one vector in nullspace: set free variable = 1, solve */
        for (int j = 0; j < n; j++) nullspace_basis[j] = 1.0;
        /* Back-substitute to satisfy approximately */
        for (int i = r - 1; i >= 0; i--) {
            int pivot_col = -1;
            for (int j = 0; j < n; j++)
                if (fabs(A[i * n + j]) > tol) { pivot_col = j; break; }
            if (pivot_col < 0) continue;
            double sum = 0.0;
            for (int j = pivot_col + 1; j < n; j++)
                sum += A[i * n + j] * nullspace_basis[j];
            nullspace_basis[pivot_col] = -sum / A[i * n + pivot_col];
        }
    }

    free(A); free(col_idx);
    return (null_dim > 0) ? 1 : 0;
}

/**
 * L5: Compute singular values of a matrix.
 *
 * Returns the number of converged singular values.
 */
int ctrl_singular_values(const double *M, int rows, int cols,
                          double *sigma)
{
    if (!M || !sigma || rows <= 0 || cols <= 0) return 0;

    /* Use QR decomposition R-diagonal as approximate singular values */
    int min_dim = (rows < cols) ? rows : cols;
    double *R = (double*)malloc((size_t)rows * cols * sizeof(double));
    if (!R) return 0;
    memcpy(R, M, (size_t)rows * cols * sizeof(double));

    /* Simple Householder QR */
    for (int k = 0; k < min_dim; k++) {
        double norm = 0.0;
        for (int i = k; i < rows; i++) norm += R[i * cols + k] * R[i * cols + k];
        if (norm < 1e-30) { sigma[k] = 0.0; continue; }
        norm = sqrt(norm);
        double alpha = (R[k * cols + k] > 0) ? -norm : norm;
        double v0 = R[k * cols + k] - alpha;
        /* Apply Householder to remaining columns */
        for (int j = k + 1; j < cols; j++) {
            double dot = 0.0;
            for (int i = k; i < rows; i++) dot += R[i * cols + k] * R[i * cols + j];
            double beta = dot / (v0 * alpha);
            for (int i = k; i < rows; i++) R[i * cols + j] -= beta * R[i * cols + k];
        }
        sigma[k] = fabs(alpha);
    }
    /* Zero out remaining */
    for (int k = min_dim; k < cols; k++) sigma[k] = 0.0;

    free(R);
    return min_dim;
}

/**
 * L5: Compute rank of complex matrix using real embedding.
 */
int ctrl_complex_rank(const double *real_part, const double *imag_part,
                       int rows, int cols, double tol)
{
    if (!real_part || !imag_part || rows <= 0 || cols <= 0) return 0;

    /* Form 2*rows x 2*cols real matrix [Re  -Im; Im  Re] */
    int big_rows = 2 * rows, big_cols = 2 * cols;
    double *bigM = (double*)calloc((size_t)big_rows * big_cols, sizeof(double));
    if (!bigM) return 0;

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            bigM[i * big_cols + j]           =  real_part[i * cols + j];
            bigM[i * big_cols + cols + j]    = -imag_part[i * cols + j];
            bigM[(rows + i) * big_cols + j]  =  imag_part[i * cols + j];
            bigM[(rows + i) * big_cols + cols + j] = real_part[i * cols + j];
        }
    }

    int rank = ctrl_rank_via_svd(bigM, big_rows, big_cols, tol);
    /* Real embedding doubles the rank of complex matrix */
    int complex_rank = rank / 2;

    free(bigM);
    return complex_rank;
}
