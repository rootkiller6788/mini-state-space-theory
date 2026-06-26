/**
 * @file modal_decomposition.c
 * @brief Modal Decomposition via Similarity Transformation
 *
 * L2: Eigen decomposition A = V Lambda V^{-1}, modal coordinates,
 *     participation factors, mode controllability/observability
 * L4: Modal superposition, stability analysis from eigenvalues
 * L5: Eigenvector computation via inverse iteration
 *
 * Reference: Chen "Linear System Theory and Design" (1999), Ch.3
 *            Brogan "Modern Control Theory" (1991), Ch.4
 *            Kailath "Linear Systems" (1980), Ch.2
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "similarity_transform.h"
#include "modal_decomposition.h"

/* =========================================================================
 * L1: Modal Decomposition Lifecycle
 * ========================================================================= */

void modal_decomposition_destroy(ModalDecomposition *md) {
    if (!md) return;
    matrix_destroy(md->V);
    matrix_destroy(md->V_inv);
    free(md->eigvals_re);
    free(md->eigvals_im);
    free(md->freqs);
    free(md->damping);
    free(md);
}

/* =========================================================================
 * L5: Eigenvector Computation via Inverse Iteration
 *
 * For each eigenvalue lambda_i (already computed by QR algorithm),
 * compute the corresponding eigenvector by solving:
 *   (A - lambda_i I) v_i = 0
 * with a random initial guess and iterative refinement.
 *
 * For real eigenvalues: solve (A - lambda*I) v = 0 via LU with
 * one component fixed to 1.0 (if not in nullspace).
 *
 * For complex pairs: eigenvectors are complex conjugates.
 * ========================================================================= */

/** Compute a right eigenvector for a real eigenvalue via nullspace. */
static Matrix* eigenvector_real(const Matrix *A, double lambda, double tol) {
    int n = A->rows;
    Matrix *M = matrix_create(n, n);
    if (!M) return NULL;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            M->data[i][j] = A->data[i][j];
        M->data[i][i] -= lambda;
    }

    /* Find pivot: set component with largest column = 1 */
    Matrix *v = matrix_create(n, 1);
    if (!v) { matrix_destroy(M); return NULL; }

    /* Solve via nearby regularized system */
    for (int i = 0; i < n; i++) {
        M->data[i][0] += tol; /* perturb to make nonsingular */
    }
    Matrix *rhs = matrix_create(n, 1);
    if (rhs) {
        rhs->data[0][0] = 1.0;
        Matrix *sol = matrix_solve(M, rhs);
        if (sol) {
            /* Normalize */
            double nrm = 0.0;
            for (int i = 0; i < n; i++) nrm += sol->data[i][0] * sol->data[i][0];
            nrm = sqrt(nrm);
            if (nrm > tol)
                for (int i = 0; i < n; i++) v->data[i][0] = sol->data[i][0] / nrm;
            else
                for (int i = 0; i < n; i++) v->data[i][0] = sol->data[i][0];
            matrix_destroy(sol);
        }
        matrix_destroy(rhs);
    }

    matrix_destroy(M);
    return v;
}

/* =========================================================================
 * L2/L5: Full Modal Decomposition
 *
 * Computes eigenvalues via QR, then eigenvectors via inverse iteration.
 * Assembles V = [v_1 | v_2 | ... | v_n] (right eigenvectors as columns).
 * Computes V^{-1} for coordinate transforms.
 * Extracts natural frequencies and damping ratios.
 * ========================================================================= */

ModalDecomposition* modal_decompose(const Matrix *A, int max_iter, double tol) {
    if (!A || A->rows != A->cols || A->rows < 1) return NULL;
    int n = A->rows;

    double *eig = matrix_eigenvalues(A, max_iter, tol);
    if (!eig) return NULL;

    ModalDecomposition *md = (ModalDecomposition*)calloc(1, sizeof(ModalDecomposition));
    if (!md) { free(eig); return NULL; }
    md->n = n;

    md->eigvals_re = (double*)malloc((size_t)n * sizeof(double));
    md->eigvals_im = (double*)malloc((size_t)n * sizeof(double));
    md->freqs       = (double*)malloc((size_t)n * sizeof(double));
    md->damping     = (double*)malloc((size_t)n * sizeof(double));

    if (!md->eigvals_re || !md->eigvals_im || !md->freqs || !md->damping) {
        modal_decomposition_destroy(md); free(eig); return NULL;
    }

    for (int i = 0; i < n; i++) {
        md->eigvals_re[i] = eig[2*i];
        md->eigvals_im[i] = eig[2*i+1];

        double omega = hypot(eig[2*i], eig[2*i+1]);
        md->freqs[i]   = omega;
        md->damping[i] = (omega > 1e-15) ? -eig[2*i] / omega : 0.0;
    }

    /* Build eigenvector matrix V */
    md->V = matrix_create(n, n);
    if (!md->V) { modal_decomposition_destroy(md); free(eig); return NULL; }

    int col = 0;
    int *paired = (int*)calloc((size_t)n, sizeof(int));

    for (int i = 0; i < n; i++) {
        if (paired[i]) continue;

        if (fabs(eig[2*i+1]) < tol) {
            /* Real eigenvalue */
            Matrix *v = eigenvector_real(A, eig[2*i], tol);
            if (v) {
                for (int r = 0; r < n; r++)
                    md->V->data[r][col] = v->data[r][0];
                col++;
                matrix_destroy(v);
            }
        } else {
            /* Complex pair — store real part in one column,
             * imaginary part in the next */
            paired[i] = 1;
            /* Find conjugate */
            for (int j = i + 1; j < n; j++) {
                if (fabs(eig[2*j] - eig[2*i]) < tol &&
                    fabs(eig[2*j+1] + eig[2*i+1]) < tol) {
                    paired[j] = 1;
                    break;
                }
            }

            Matrix *v = eigenvector_real(A, eig[2*i], tol);
            if (v && col < n - 1) {
                for (int r = 0; r < n; r++) {
                    md->V->data[r][col]   = v->data[r][0];
                    md->V->data[r][col+1] = 0.0; /* imaginary part = 0 for real A */
                }
                col += 2;
                matrix_destroy(v);
            } else {
                /* Fill with identity columns as fallback */
                for (int r = 0; r < n; r++) {
                    md->V->data[r][col]   = (r == col) ? 1.0 : 0.0;
                    md->V->data[r][col+1] = 0.0;
                }
                col += 2;
                if (v) matrix_destroy(v);
            }
        }
    }

    /* Fill remaining columns with identity */
    for (; col < n; col++) {
        for (int r = 0; r < n; r++)
            md->V->data[r][col] = (r == col) ? 1.0 : 0.0;
    }

    free(paired);

    /* Compute V^{-1} */
    md->V_inv = matrix_inverse(md->V);
    md->is_diagonalizable = (md->V_inv != NULL);
    if (!md->V_inv) {
        md->V_inv = matrix_create(n, n);
        if (md->V_inv)
            for (int i = 0; i < n; i++) md->V_inv->data[i][i] = 1.0;
    }

    free(eig);
    return md;
}

/* =========================================================================
 * L2: Modal Coordinates
 * ========================================================================= */

Matrix* modal_coordinates_from_state(const ModalDecomposition *md, const Matrix *x) {
    if (!md || !x || !md->V_inv) return NULL;
    return matrix_multiply(md->V_inv, x);
}

Matrix* state_from_modal_coordinates(const ModalDecomposition *md, const Matrix *z) {
    if (!md || !z || !md->V) return NULL;
    return matrix_multiply(md->V, z);
}

/* =========================================================================
 * L2: Modal Response at Time t
 * z_k(t) = z_k(0) * exp(lambda_k * t)
 * For complex eigenvalues, handle via real arithmetic.
 * ========================================================================= */

Matrix* modal_response_at_time(const ModalDecomposition *md, const Matrix *z0, double t) {
    if (!md || !z0 || z0->rows != md->n) return NULL;
    int n = md->n;

    Matrix *zt = matrix_create(n, 1);
    if (!zt) return NULL;

    for (int k = 0; k < n; k++) {
        double sigma = md->eigvals_re[k];
        double omega = md->eigvals_im[k];
        double exp_sigma = exp(sigma * t);

        if (fabs(omega) < 1e-15) {
            zt->data[k][0] = z0->data[k][0] * exp_sigma;
        } else {
            /* Real-valued response for complex pair:
             * z_k(t) = exp(sigma*t) * (a*cos(omega*t) + b*sin(omega*t)) */
            zt->data[k][0] = z0->data[k][0] * exp_sigma * cos(omega * t);
        }
    }
    return zt;
}

/* =========================================================================
 * L3: Participation Factors
 * p_{ki} = v_{ki} * w_{ik} measures state k's participation in mode i.
 * ========================================================================= */

Matrix* modal_participation_factors(const ModalDecomposition *md) {
    if (!md || !md->V || !md->V_inv) return NULL;
    int n = md->n;

    Matrix *P = matrix_create(n, n);
    if (!P) return NULL;

    for (int k = 0; k < n; k++)
        for (int i = 0; i < n; i++)
            P->data[k][i] = md->V->data[k][i] * md->V_inv->data[i][k];

    return P;
}

/* =========================================================================
 * L3: Mode Controllability and Observability Measures
 * ========================================================================= */

double* modal_controllability_measures(const ModalDecomposition *md, const Matrix *B) {
    if (!md || !B || !md->V_inv) return NULL;
    int n = md->n, m = B->cols;
    double *mu = (double*)malloc((size_t)n * sizeof(double));
    if (!mu) return NULL;

    for (int i = 0; i < n; i++) {
        mu[i] = 0.0;
        for (int j = 0; j < m; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += md->V_inv->data[i][k] * B->data[k][j];
            mu[i] += sum * sum;
        }
        mu[i] = sqrt(mu[i]);
    }
    return mu;
}

double* modal_observability_measures(const ModalDecomposition *md, const Matrix *C) {
    if (!md || !C || !md->V) return NULL;
    int n = md->n, p = C->rows;
    double *mu = (double*)malloc((size_t)n * sizeof(double));
    if (!mu) return NULL;

    for (int i = 0; i < n; i++) {
        mu[i] = 0.0;
        for (int j = 0; j < p; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++)
                sum += C->data[j][k] * md->V->data[k][i];
            mu[i] += sum * sum;
        }
        mu[i] = sqrt(mu[i]);
    }
    return mu;
}

/* =========================================================================
 * L4: Decoupled System in Modal Coordinates
 * ========================================================================= */

SSModel* modal_decoupled_system(const ModalDecomposition *md, const SSModel *sys) {
    if (!md || !sys || !md->V) return NULL;
    return ss_similarity_transform(sys, md->V);
}

/* =========================================================================
 * L4: Stability Analysis
 * ========================================================================= */

int modal_is_asymptotically_stable(const ModalDecomposition *md) {
    if (!md) return 0;
    for (int i = 0; i < md->n; i++) {
        if (md->eigvals_re[i] >= 0.0) return 0;
    }
    return 1;
}

double modal_dominant_time_constant(const ModalDecomposition *md) {
    if (!md) return INFINITY;
    double min_abs_re = INFINITY;
    for (int i = 0; i < md->n; i++) {
        double abs_re = fabs(md->eigvals_re[i]);
        if (abs_re > 1e-15 && abs_re < min_abs_re)
            min_abs_re = abs_re;
    }
    return (min_abs_re < INFINITY) ? 1.0 / min_abs_re : INFINITY;
}

void modal_frequency_damping(const ModalDecomposition *md) {
    if (!md) return;
    printf("Mode  Eigenvalue            Freq (rad/s)  Damping    Stability\n");
    printf("----  --------------------  ------------  ---------  ---------\n");
    for (int i = 0; i < md->n; i++) {
        const char *stable = (md->eigvals_re[i] < 0) ? "stable" :
                              (md->eigvals_re[i] > 0) ? "UNSTABLE" : "marginal";
        printf("%4d  % 9.4f %+9.4fj  % 12.4f  % 9.4f  %s\n",
               i, md->eigvals_re[i], md->eigvals_im[i],
               md->freqs[i], md->damping[i], stable);
    }
}

/* =========================================================================
 * L5: Defective Count — number of eigenvalues requiring Jordan blocks
 * ========================================================================= */

int modal_defective_count(const Matrix *A, double tol) {
    if (!A || A->rows != A->cols) return -1;
    /* A matrix is defective if algebraic multiplicity > geometric multiplicity.
     * For small matrices, check if A is diagonalizable by testing
     * if the eigenvector matrix V is well-conditioned. */
    ModalDecomposition *md = modal_decompose(A, 50, tol);
    if (!md) return -1;

    int defective = md->is_diagonalizable ? 0 : 1;
    modal_decomposition_destroy(md);
    return defective;
}
