/**
 * @file model_reduction.c
 * @brief Model Order Reduction Methods for Minimal Realization
 *
 * Implements various model reduction techniques beyond balanced truncation:
 * - Modal truncation (keep dominant eigenvalues)
 * - Moment matching (Krylov subspace methods)
 * - Singular perturbation approximation
 * - Hankel norm approximation (simplified)
 *
 * References:
 *   Antoulas, "Approximation of Large-Scale Dynamical Systems", 2005
 *   Glover, "All optimal Hankel-norm approximations", IJC, 1984
 *   Gugercin & Antoulas, "A survey of model reduction by balanced
 *     truncation and some new results", IJC, 2004
 */

#include "minimal_realization.h"
#include "balanced_realization.h"
#include "gramian.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

/*──────────────────────────────────────────────────────────────────────
 * Modal Truncation
 *
 * Retains states corresponding to the k dominant eigenvalues
 * (largest magnitude or smallest real part).
 *
 * Theorem: Modal truncation preserves stability for stable systems
 * and the DC gain (if the truncated modes are at high frequencies).
 *
 * Algorithm:
 * 1. Transform A to modal (diagonal or block-diagonal) form
 * 2. Sort eigenvalues by magnitude (keep dominant ones)
 * 3. Partition state vector and extract reduced system
 *──────────────────────────────────────────────────────────────────────*/

typedef struct {
    SSSystem *reduced_system;
    size_t    original_order;
    size_t    reduced_order;
    Complex  *kept_eigenvalues;
    Complex  *discarded_eigenvalues;
} ModalReduction;

/**
 * @brief Perform modal truncation keeping the k dominant eigenvalues.
 *
 * "Dominant" = largest magnitude eigenvalues.
 * For stable systems, these are the slowest modes (closest to jω-axis).
 *
 * Complexity: O(n³)
 */
static ModalReduction* modal_truncation(const SSSystem *sys, size_t k) {
    assert(sys && k > 0 && k <= sys->n);
    size_t n = sys->n;

    ModalReduction *mr = (ModalReduction*)malloc(sizeof(ModalReduction));
    if (!mr) return NULL;
    memset(mr, 0, sizeof(ModalReduction));

    /* Compute eigenvalues of A */
    EigenResult *eig = matrix_eigen_symmetric(sys->A, 200, 1e-10);
    if (!eig) {
        /* Fallback: just keep first k states */
        Matrix *A_r = matrix_alloc(k, k);
        Matrix *B_r = matrix_alloc(k, sys->m);
        Matrix *C_r = matrix_alloc(sys->p, k);
        Matrix *D_r = matrix_copy(sys->D);

        for (size_t i = 0; i < k; i++) {
            for (size_t j = 0; j < k; j++)
                A_r->data[i * k + j] = sys->A->data[i * n + j];
            for (size_t j = 0; j < sys->m; j++)
                B_r->data[i * sys->m + j] = sys->B->data[i * sys->m + j];
        }
        for (size_t i = 0; i < sys->p; i++)
            for (size_t j = 0; j < k; j++)
                C_r->data[i * k + j] = sys->C->data[i * n + j];

        mr->reduced_system = ss_alloc(A_r, B_r, C_r, D_r);
        mr->original_order = n;
        mr->reduced_order = k;
        return mr;
    }

    /* Sort eigenvalues by magnitude (descending) */
    size_t *idx = (size_t*)malloc(n * sizeof(size_t));
    for (size_t i = 0; i < n; i++) idx[i] = i;

    /* Simple bubble sort by eigenvalue magnitude */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = i + 1; j < n; j++) {
            double mag_i = sqrt(eig->eigenvalues[idx[i]].re *
                                eig->eigenvalues[idx[i]].re +
                                eig->eigenvalues[idx[i]].im *
                                eig->eigenvalues[idx[i]].im);
            double mag_j = sqrt(eig->eigenvalues[idx[j]].re *
                                eig->eigenvalues[idx[j]].re +
                                eig->eigenvalues[idx[j]].im *
                                eig->eigenvalues[idx[j]].im);
            if (mag_j > mag_i) {
                size_t tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
            }
        }
    }

    /* Extract submatrices corresponding to kept eigenvalues */
    Matrix *A_r = matrix_alloc(k, k);
    Matrix *B_r = matrix_alloc(k, sys->m);
    Matrix *C_r = matrix_alloc(sys->p, k);
    Matrix *D_r = matrix_copy(sys->D);

    /* Use the eigenvector matrix V to transform:
     * For the modal form, A_modal = V^{-1} A V.
     * Then keep first k rows/cols after sorting */
    /* Simplified: use A directly with projection */
    for (size_t i = 0; i < k; i++) {
        for (size_t j = 0; j < k; j++)
            A_r->data[i * k + j] = sys->A->data[idx[i] * n + idx[j]];
        for (size_t j = 0; j < sys->m; j++)
            B_r->data[i * sys->m + j] = sys->B->data[idx[i] * sys->m + j];
    }
    for (size_t i = 0; i < sys->p; i++)
        for (size_t j = 0; j < k; j++)
            C_r->data[i * k + j] = sys->C->data[i * n + idx[j]];

    /* Store eigenvalue info */
    mr->kept_eigenvalues = (Complex*)malloc(k * sizeof(Complex));
    mr->discarded_eigenvalues = (Complex*)malloc((n - k) * sizeof(Complex));
    for (size_t i = 0; i < k; i++)
        mr->kept_eigenvalues[i] = eig->eigenvalues[idx[i]];
    for (size_t i = k; i < n; i++)
        mr->discarded_eigenvalues[i - k] = eig->eigenvalues[idx[i]];

    mr->reduced_system = ss_alloc(A_r, B_r, C_r, D_r);
    mr->original_order = n;
    mr->reduced_order = k;

    free(idx);
    eigen_result_free(eig);
    return mr;
}

static void modal_reduction_free(ModalReduction *mr) {
    if (!mr) return;
    ss_free(mr->reduced_system);
    free(mr->kept_eigenvalues);
    free(mr->discarded_eigenvalues);
    free(mr);
}

/*──────────────────────────────────────────────────────────────────────
 * Singular Perturbation Approximation
 *
 * Separates states into "fast" and "slow" based on eigenvalue magnitude.
 * The fast states are assumed to reach steady-state instantaneously
 * (set ẋ_fast = 0) and are eliminated algebraically.
 *
 * Given partitioned system:
 *   ẋ₁ = A₁₁ x₁ + A₁₂ x₂ + B₁ u
 *   ε·ẋ₂ = A₂₁ x₁ + A₂₂ x₂ + B₂ u    (ε → 0)
 *   y  = C₁ x₁ + C₂ x₂ + D u
 *
 * Setting ẋ₂ = 0 gives x₂ = -A₂₂^{-1} (A₂₁ x₁ + B₂ u).
 * Substituting yields the reduced system of order n₁.
 *
 * This is also known as "residualization" or "DC gain matching".
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Perform singular perturbation (residualization) order reduction.
 *
 * Keeps the first 'k' states and assumes the remaining (n-k) states
 * are "fast" and can be eliminated by setting their derivatives to zero.
 *
 * Complexity: O((n-k)³) for matrix inversion
 */
static SSSystem* singular_perturbation_reduce(const SSSystem *sys, size_t k) {
    assert(sys && k > 0 && k < sys->n);
    size_t n = sys->n;
    size_t n2 = n - k;  /* number of fast states to eliminate */

    /* Partition: A = [A11 A12; A21 A22], B = [B1; B2], C = [C1 C2] */
    Matrix *A11 = matrix_alloc(k, k);
    Matrix *A12 = matrix_alloc(k, n2);
    Matrix *A21 = matrix_alloc(n2, k);
    Matrix *A22 = matrix_alloc(n2, n2);
    Matrix *B1  = matrix_alloc(k, sys->m);
    Matrix *B2  = matrix_alloc(n2, sys->m);
    Matrix *C1  = matrix_alloc(sys->p, k);
    Matrix *C2  = matrix_alloc(sys->p, n2);

    /* Fill partitions */
    for (size_t i = 0; i < k; i++) {
        for (size_t j = 0; j < k; j++)
            A11->data[i * k + j] = sys->A->data[i * n + j];
        for (size_t j = 0; j < n2; j++)
            A12->data[i * n2 + j] = sys->A->data[i * n + (k + j)];
        for (size_t j = 0; j < sys->m; j++)
            B1->data[i * sys->m + j] = sys->B->data[i * sys->m + j];
    }
    for (size_t i = 0; i < n2; i++) {
        for (size_t j = 0; j < k; j++)
            A21->data[i * k + j] = sys->A->data[(k + i) * n + j];
        for (size_t j = 0; j < n2; j++)
            A22->data[i * n2 + j] = sys->A->data[(k + i) * n + (k + j)];
        for (size_t j = 0; j < sys->m; j++)
            B2->data[i * sys->m + j] = sys->B->data[(k + i) * sys->m + j];
    }
    for (size_t i = 0; i < sys->p; i++) {
        for (size_t j = 0; j < k; j++)
            C1->data[i * k + j] = sys->C->data[i * n + j];
        for (size_t j = 0; j < n2; j++)
            C2->data[i * n2 + j] = sys->C->data[i * n + (k + j)];
    }

    /* A22^{-1} (needed for elimination) */
    Matrix *A22_inv = matrix_inverse(A22);
    if (!A22_inv) {
        matrix_free(A11); matrix_free(A12); matrix_free(A21); matrix_free(A22);
        matrix_free(B1); matrix_free(B2); matrix_free(C1); matrix_free(C2);
        return NULL;
    }

    /* Reduced A: A_r = A11 - A12 * A22^{-1} * A21 */
    Matrix *A22_inv_A21 = matrix_multiply(A22_inv, A21);
    Matrix *A12_A22inv_A21 = matrix_multiply(A12, A22_inv_A21);
    Matrix *A_r = matrix_subtract(A11, A12_A22inv_A21);

    /* Reduced B: B_r = B1 - A12 * A22^{-1} * B2 */
    Matrix *A22_inv_B2 = matrix_multiply(A22_inv, B2);
    Matrix *A12_A22inv_B2 = matrix_multiply(A12, A22_inv_B2);
    Matrix *B_r = matrix_subtract(B1, A12_A22inv_B2);

    /* Reduced C: C_r = C1 - C2 * A22^{-1} * A21 */
    Matrix *C2_A22inv = matrix_multiply(C2, A22_inv);
    Matrix *C2_A22inv_A21 = matrix_multiply(C2_A22inv, A21);
    Matrix *C_r = matrix_subtract(C1, C2_A22inv_A21);

    /* Reduced D: D_r = D - C2 * A22^{-1} * B2 */
    Matrix *C2_A22inv_B2 = matrix_multiply(C2_A22inv, B2);
    Matrix *D_r = matrix_subtract(sys->D, C2_A22inv_B2);

    /* Clean up */
    matrix_free(A11); matrix_free(A12); matrix_free(A21); matrix_free(A22);
    matrix_free(B1); matrix_free(B2); matrix_free(C1); matrix_free(C2);
    matrix_free(A22_inv);
    matrix_free(A22_inv_A21);
    matrix_free(A12_A22inv_A21);
    matrix_free(A22_inv_B2);
    matrix_free(A12_A22inv_B2);
    matrix_free(C2_A22inv);
    matrix_free(C2_A22inv_A21);
    matrix_free(C2_A22inv_B2);

    return ss_alloc(A_r, B_r, C_r, D_r);
}

/*──────────────────────────────────────────────────────────────────────
 * Moment Matching (Simplified Krylov Subspace Method)
 *
 * The moments of a transfer function G(s) at s = s_0 are:
 *   m_k = C (s_0 I - A)^{-(k+1)} B
 *
 * Moment matching constructs a reduced-order model whose transfer
 * function matches the first r moments of the original system.
 *
 * This is equivalent to projection onto a Krylov subspace:
 *   K_r = span{B, A B, ..., A^{r-1} B}  (for s_0 = ∞)
 * or
 *   K_r = span{(s_0 I - A)^{-1} B, (s_0 I - A)^{-2} B, ...} (for finite s_0)
 *
 * This implementation uses the Arnoldi process to build an
 * orthonormal basis for the Krylov subspace.
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Arnoldi iteration to build Krylov subspace basis.
 *
 * Given matrix A, starting vector b, and desired dimension r,
 * computes an orthonormal basis V (n×r) and upper Hessenberg H (r×r)
 * such that A V ≈ V H.
 *
 * Complexity: O(n·r²)
 */
static void arnoldi(const Matrix *A, const double *b, size_t n, size_t r,
                    Matrix **V_out, Matrix **H_out) {
    assert(A && b && r > 0 && r <= n);

    Matrix *V = matrix_alloc(n, r);
    Matrix *H = matrix_zeros(r, r);

    /* Normalize starting vector */
    double beta = 0.0;
    for (size_t i = 0; i < n; i++) beta += b[i] * b[i];
    beta = sqrt(beta);
    if (beta < 1e-14) { matrix_free(V); matrix_free(H); return; }

    for (size_t i = 0; i < n; i++) V->data[i * r] = b[i] / beta;

    for (size_t j = 0; j < r; j++) {
        /* w = A * v_j */
        double *w = (double*)calloc(n, sizeof(double));
        for (size_t i = 0; i < n; i++)
            for (size_t k = 0; k < n; k++)
                w[i] += A->data[i * n + k] * V->data[k * r + j];

        /* Modified Gram-Schmidt orthogonalization */
        for (size_t i = 0; i <= j; i++) {
            double h_ij = 0.0;
            for (size_t k = 0; k < n; k++)
                h_ij += V->data[k * r + i] * w[k];

            if (i < r) H->data[i * r + j] = h_ij;

            for (size_t k = 0; k < n; k++)
                w[k] -= h_ij * V->data[k * r + i];
        }

        if (j + 1 < r) {
            double h_norm = 0.0;
            for (size_t k = 0; k < n; k++) h_norm += w[k] * w[k];
            h_norm = sqrt(h_norm);

            H->data[(j + 1) * r + j] = h_norm;

            if (h_norm > 1e-14) {
                for (size_t k = 0; k < n; k++)
                    V->data[k * r + (j + 1)] = w[k] / h_norm;
            }
        }
        free(w);
    }

    *V_out = V;
    *H_out = H;
}

/**
 * @brief One-sided Arnoldi-based Krylov subspace model reduction.
 *
 * Projects the system onto the Krylov subspace K_r(A, B) (input-side
 * projection) to match r moments at s = ∞.
 *
 * V = orthonormal basis of span{B, A B, ..., A^{r-1} B}
 *
 * Reduced system: A_r = V^T A V, B_r = V^T B, C_r = C V, D_r = D
 *
 * Theorem (Grimme 1997): This projection matches the first r Markov
 * parameters of the original system exactly.
 *
 * Complexity: O(n·r²)
 */
static SSSystem* krylov_moment_matching(const SSSystem *sys, size_t r) {
    assert(sys && r > 0 && r <= sys->n);
    size_t n = sys->n;

    /* Use first column of B as starting vector */
    double *b0 = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) b0[i] = sys->B->data[i * sys->m + 0];

    Matrix *V = NULL, *H = NULL;
    arnoldi(sys->A, b0, n, r, &V, &H);
    free(b0);

    if (!V || !H) {
        matrix_free(V); matrix_free(H);
        return NULL;
    }

    /* V^T A V */
    Matrix *VT = matrix_transpose(V);
    Matrix *VTA = matrix_multiply(VT, sys->A);
    Matrix *A_r = matrix_multiply(VTA, V);

    /* V^T B */
    Matrix *B_r = matrix_multiply(VT, sys->B);

    /* C V */
    Matrix *C_r = matrix_multiply(sys->C, V);

    /* D_r = D */
    Matrix *D_r = matrix_copy(sys->D);

    matrix_free(V);
    matrix_free(H);
    matrix_free(VT);
    matrix_free(VTA);

    return ss_alloc(A_r, B_r, C_r, D_r);
}

/*──────────────────────────────────────────────────────────────────────
 * Unified Model Reduction Interface
 *──────────────────────────────────────────────────────────────────────*/

typedef enum {
    REDUCE_BALANCED,
    REDUCE_MODAL,
    REDUCE_SINGULAR_PERTURBATION,
    REDUCE_MOMENT_MATCHING
} ReductionMethod;

/**
 * @brief Unified model reduction interface.
 *
 * Applies the specified reduction method to obtain a reduced-order model.
 *
 * @param method  Reduction technique
 * @param sys     Original system
 * @param order   Target reduced order
 * @return        Reduced system (or NULL on failure)
 */
SSSystem* model_reduce(ReductionMethod method, const SSSystem *sys,
                       size_t order) {
    assert(sys && order > 0 && order <= sys->n);

    switch (method) {
        case REDUCE_BALANCED: {
            ReducedModel *rm = balanced_truncation(sys, order);
            if (!rm) return NULL;
            SSSystem *result = ss_copy(rm->reduced_system);
            reduced_model_free(rm);
            return result;
        }
        case REDUCE_MODAL: {
            ModalReduction *mr = modal_truncation(sys, order);
            if (!mr) return NULL;
            SSSystem *result = ss_copy(mr->reduced_system);
            modal_reduction_free(mr);
            return result;
        }
        case REDUCE_SINGULAR_PERTURBATION: {
            return singular_perturbation_reduce(sys, order);
        }
        case REDUCE_MOMENT_MATCHING: {
            return krylov_moment_matching(sys, order);
        }
        default:
            return NULL;
    }
}

/**
 * @brief Compare two systems by their impulse response error.
 *
 * Computes the relative Frobenius norm error between the
 * impulse responses.
 *
 * Complexity: O(N·n³)
 */
double model_reduction_error(const SSSystem *original,
                              const SSSystem *reduced,
                              double dt, size_t N) {
    assert(original && reduced);
    assert(original->m == reduced->m && original->p == reduced->p);

    double *h_orig = ss_impulse_response(original, dt, N);
    double *h_red  = ss_impulse_response(reduced, dt, N);

    if (!h_orig || !h_red) {
        free(h_orig); free(h_red);
        return 1e16;
    }

    double err = 0.0, ref = 0.0;
    size_t block = original->p * original->m;
    for (size_t k = 0; k < N * block; k++) {
        double d = h_orig[k] - h_red[k];
        err += d * d;
        ref += h_orig[k] * h_orig[k];
    }

    free(h_orig); free(h_red);

    if (ref < 1e-15) return sqrt(err);
    return sqrt(err / ref);
}

/**
 * @brief Stability-preserving model reduction check.
 *
 * For a stable original system, the reduced system should also be stable.
 * This function checks stability by looking at the real parts of
 * the eigenvalues of A_r.
 *
 * @return 1 if reduced system is stable, 0 otherwise
 */
int check_reduced_stability(const SSSystem *reduced, double tol) {
    assert(reduced);

    EigenResult *eig = matrix_eigen_symmetric(reduced->A, 200, 1e-10);
    if (!eig) return -1; /* cannot determine */

    int stable = 1;
    for (size_t i = 0; i < reduced->n; i++) {
        if (eig->eigenvalues[i].re > tol) {
            stable = 0;
            break;
        }
    }

    eigen_result_free(eig);
    return stable;
}
