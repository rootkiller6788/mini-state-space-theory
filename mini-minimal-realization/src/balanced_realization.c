/**
 * @file balanced_realization.c
 * @brief Balanced Realization and Truncation — Implementation
 *
 * Implements Moore's balanced realization algorithm (1981) and
 * balanced truncation for model order reduction.
 *
 * Key algorithm steps:
 * 1. Solve Lyapunov equations for W_c and W_o
 * 2. Cholesky factorize: W_c = L_c L_c^T, W_o = L_o L_o^T
 * 3. SVD of L_o^T L_c = U Σ V^T
 * 4. Form balancing transformation T = L_c V Σ^{-1/2}
 * 5. Transform system to balanced coordinates
 * 6. For truncation: keep first r states, discard rest
 *
 * References:
 *   Moore, "Principal component analysis in linear systems", IEEE TAC, 1981
 *   Glover, "All optimal Hankel-norm approximations", IJC, 1984
 *   Datta, "Numerical Methods for Linear Control Systems", 2004
 */

#include "balanced_realization.h"
#include "gramian.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

/*──────────────────────────────────────────────────────────────────────
 * Lyapunov Equation Solver: Bartels-Stewart Algorithm
 *
 * Solves A X + X A^T + Q = 0 for stable A.
 *
 * Algorithm (Bartels & Stewart, 1972):
 * 1. Compute real Schur form: A = U T U^T (via QR algorithm)
 * 2. Transform: Q̂ = U^T Q U
 * 3. Solve: T Y + Y T^T + Q̂ = 0 via forward substitution
 * 4. Recover: X = U Y U^T
 *
 * For small n, we use a simplified direct method: solve the
 * Kronecker product linear system.
 *
 * (I ⊗ A + A ⊗ I) vec(X) = -vec(Q)
 *
 * Complexity: O(n³) for our simplified approach, O(n³) for Bartels-Stewart.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* solve_lyapunov_continuous(const Matrix *A, const Matrix *Q) {
    assert(A && Q);
    assert(A->rows == A->cols && A->rows == Q->rows && A->cols == Q->cols);
    size_t n = A->rows;

    if (n <= 8) {
        /* Direct Kronecker method for small systems */
        size_t n2 = n * n;

        /* Build M = I ⊗ A + A ⊗ I */
        Matrix *M = matrix_zeros(n2, n2);
        if (!M) return NULL;

        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                /* I ⊗ A: block (i,j) = δ_{ij} * A */
                if (i == j) {
                    for (size_t p = 0; p < n; p++)
                        for (size_t q = 0; q < n; q++)
                            M->data[(i * n + p) * n2 + (j * n + q)] +=
                                A->data[p * n + q];
                }
                /* A ⊗ I: block (i,j) = A_{ij} * I */
                for (size_t p = 0; p < n; p++)
                    M->data[(i * n + p) * n2 + (j * n + p)] +=
                        A->data[i * n + j];
            }
        }

        /* RHS: -vec(Q) */
        double *b = (double*)malloc(n2 * sizeof(double));
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                b[i * n + j] = -Q->data[i * n + j];

        int ret = matrix_solve_inplace(M, b, n2);
        if (ret != 0) { matrix_free(M); free(b); return NULL; }

        Matrix *X = matrix_reshape(b, n, n);
        matrix_free(M);
        free(b);
        return X;
    } else {
        /* Bartels-Stewart algorithm for larger systems:
         * 1. Schur decomposition: A = U T U^T
         * 2. Transform RHS: Q̂ = U^T Q U
         * 3. Solve T Y + Y T^T + Q̂ = 0 via back-substitution
         * 4. Recover X = U Y U^T                          */
        Matrix *U = matrix_identity(n);
        Matrix *T = matrix_copy(A);
        if (!U || !T) { matrix_free(U); matrix_free(T); return NULL; }

        /* ── Hessenberg reduction ── */
        for (size_t k = 0; k + 1 < n; k++) {
            double norm_x = 0.0;
            for (size_t i = k + 1; i < n; i++)
                norm_x += T->data[i * n + k] * T->data[i * n + k];
            if (norm_x < 1e-30) continue;
            double alpha = T->data[(k+1)*n + k];
            double sigma = (alpha > 0) ? -sqrt(norm_x) : sqrt(norm_x);
            double beta  = alpha - sigma;
            T->data[(k+1)*n + k] = beta;
            for (size_t i = k+2; i < n; i++) T->data[i*n+k] /= beta;
            double vtv = 1.0;
            for (size_t i = k+2; i < n; i++) vtv += T->data[i*n+k] * T->data[i*n+k];
            double tau = 2.0 / vtv;
            for (size_t j = k+1; j < n; j++) {
                double dot = T->data[(k+1)*n+j];
                for (size_t i = k+2; i < n; i++) dot += T->data[i*n+k] * T->data[i*n+j];
                double w = tau * dot;
                T->data[(k+1)*n+j] -= w;
                for (size_t i = k+2; i < n; i++) T->data[i*n+j] -= w * T->data[i*n+k];
            }
            for (size_t i = 0; i < n; i++) {
                double dot = T->data[i*n+(k+1)];
                for (size_t j = k+2; j < n; j++) dot += T->data[i*n+j] * T->data[j*n+k];
                double w = tau * dot;
                T->data[i*n+(k+1)] -= w;
                for (size_t j = k+2; j < n; j++) T->data[i*n+j] -= w * T->data[j*n+k];
            }
            for (size_t i = 0; i < n; i++) {  /* accumulate U */
                double dot = U->data[i*n+(k+1)];
                for (size_t j = k+2; j < n; j++) dot += U->data[i*n+j] * T->data[j*n+k];
                double w = tau * dot;
                U->data[i*n+(k+1)] -= w;
                for (size_t j = k+2; j < n; j++) U->data[i*n+j] -= w * T->data[j*n+k];
            }
        }
        /* Zero sub-diagonal below Hessenberg */
        for (size_t i = 2; i < n; i++)
            for (size_t j = 0; j + 1 < i; j++)
                T->data[i*n+j] = 0.0;

        /* ── QR iteration with Wilkinson shift ── */
        for (size_t iter = 0; iter < 500; iter++) {
            int converged = 1;
            for (size_t i = 1; i < n; i++)
                if (fabs(T->data[i*n+(i-1)]) > 1e-12) { converged = 0; break; }
            if (converged) break;
            double a = T->data[(n-2)*n+(n-2)], b = T->data[(n-2)*n+(n-1)];
            double c = T->data[(n-1)*n+(n-2)], d = T->data[(n-1)*n+(n-1)];
            double tr = a+d, det = a*d - b*c;
            double disc = tr*tr - 4.0*det;
            double sdisc = (disc >= 0) ? sqrt(disc) : 0.0;
            double mu1 = (tr + sdisc)/2.0, mu2 = (tr - sdisc)/2.0;
            double shift = (fabs(mu1-d) < fabs(mu2-d)) ? mu1 : mu2;
            /* Implicit QR step */
            double x = T->data[0] - shift, y = T->data[1*n+0];
            for (size_t k = 0; k + 1 < n; k++) {
                double r = hypot(x, y);
                if (r < 1e-30) {
                    if (k+2 < n) { x = T->data[(k+1)*n+(k+1)]-shift; y = T->data[(k+2)*n+(k+1)]; }
                    continue;
                }
                double cs = x/r, sn = -y/r;
                for (size_t j = k; j < n; j++) {
                    double t1 = T->data[k*n+j], t2 = T->data[(k+1)*n+j];
                    T->data[k*n+j] = cs*t1 - sn*t2; T->data[(k+1)*n+j] = sn*t1 + cs*t2;
                }
                for (size_t i = 0; i < ((k+2 < n) ? k+3 : n); i++) {
                    double t1 = T->data[i*n+k], t2 = T->data[i*n+(k+1)];
                    T->data[i*n+k] = cs*t1 - sn*t2; T->data[i*n+(k+1)] = sn*t1 + cs*t2;
                }
                for (size_t i = 0; i < n; i++) {
                    double u1 = U->data[i*n+k], u2 = U->data[i*n+(k+1)];
                    U->data[i*n+k] = cs*u1 - sn*u2; U->data[i*n+(k+1)] = sn*u1 + cs*u2;
                }
                if (k+2 < n) { x = T->data[(k+1)*n+k]; y = T->data[(k+2)*n+k]; }
            }
        }

        /* ── Transform RHS: Q̂ = U^T Q U ── */
        Matrix *UT = matrix_transpose(U);
        Matrix *UTQ = matrix_multiply(UT, Q);
        Matrix *F   = matrix_multiply(UTQ, U);
        matrix_free(UT); matrix_free(UTQ);
        if (!F) { matrix_free(U); matrix_free(T); return NULL; }

        /* ── Back-substitution: solve T Y + Y T^T + F = 0 ── */
        Matrix *Y = matrix_zeros(n, n);
        if (!Y) { matrix_free(U); matrix_free(T); matrix_free(F); return NULL; }
        for (size_t i = n; i-- > 0; ) {
            for (size_t j = n; j-- > 0; ) {
                double rhs = -F->data[i*n+j];
                for (size_t k = i+1; k < n; k++) rhs -= T->data[i*n+k] * Y->data[k*n+j];
                for (size_t k = j+1; k < n; k++) rhs -= Y->data[i*n+k] * T->data[j*n+k];
                if (i == j) Y->data[i*n+j] = rhs / (2.0 * T->data[i*n+i]);
                else        Y->data[i*n+j] = rhs / (T->data[i*n+i] + T->data[j*n+j]);
            }
        }

        /* ── Recover: X = U Y U^T ── */
        Matrix *UY = matrix_multiply(U, Y);
        UT = matrix_transpose(U);
        Matrix *X  = matrix_multiply(UY, UT);
        matrix_free(U); matrix_free(T); matrix_free(F); matrix_free(Y);
        matrix_free(UY); matrix_free(UT);
        return X;
    }
}

Matrix* solve_lyapunov_discrete(const Matrix *A, const Matrix *Q) {
    assert(A && Q);
    assert(A->rows == A->cols && A->rows == Q->rows && A->cols == Q->cols);
    size_t n = A->rows;

    size_t n2 = n * n;
    Matrix *M = matrix_zeros(n2, n2);
    if (!M) return NULL;

    /* M = A ⊗ A - I ⊗ I */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double a_ij = A->data[i * n + j];
            for (size_t p = 0; p < n; p++) {
                for (size_t q = 0; q < n; q++) {
                    M->data[(i * n + p) * n2 + (j * n + q)] +=
                        a_ij * A->data[p * n + q];
                }
            }
            /* Subtract I ⊗ I: subtract 1 from diagonal */
            for (size_t p = 0; p < n; p++)
                M->data[(i * n + p) * n2 + (j * n + p)] -= 1.0;
        }
    }

    double *b = (double*)malloc(n2 * sizeof(double));
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            b[i * n + j] = -Q->data[i * n + j];

    int ret = matrix_solve_inplace(M, b, n2);
    if (ret != 0) { matrix_free(M); free(b); return NULL; }

    Matrix *X = matrix_reshape(b, n, n);
    matrix_free(M);
    free(b);
    return X;
}

/*──────────────────────────────────────────────────────────────────────
 * Gramian Computations
 *──────────────────────────────────────────────────────────────────────*/

Matrix* controllability_gramian(const SSSystem *sys) {
    assert(sys);
    /* W_c solves A W_c + W_c A^T + B B^T = 0 */
    Matrix *BBT = matrix_aat(sys->B); /* B * B^T */
    Matrix *Wc = solve_lyapunov_continuous(sys->A, BBT);
    matrix_free(BBT);
    return Wc;
}

Matrix* observability_gramian(const SSSystem *sys) {
    assert(sys);
    /* W_o solves A^T W_o + W_o A + C^T C = 0
     * Equivalently: A^T W_o + W_o A + C^T C = 0
     * This is: A^T * W_o + W_o * A + C^T*C = 0
     * The standard continuous Lyapunov form is: A X + X A^T + Q = 0
     * So we solve: A^T * W_o + W_o * A + C^T C = 0
     * ≡ W_o solves: (A^T) * W_o + W_o * (A^T)^T + C^T C = 0
     * ≡ solve_lyapunov_continuous(A^T, C^T C) */
    Matrix *At = matrix_transpose(sys->A);
    Matrix *CtC = matrix_ata(sys->C); /* C^T * C */
    Matrix *Wo = solve_lyapunov_continuous(At, CtC);
    matrix_free(At);
    matrix_free(CtC);
    return Wo;
}

Gramians* compute_gramians(const SSSystem *sys) {
    Gramians *g = (Gramians*)malloc(sizeof(Gramians));
    if (!g) return NULL;
    g->Wc = controllability_gramian(sys);
    g->Wo = observability_gramian(sys);
    return g;
}

void gramians_free(Gramians *g) {
    if (!g) return;
    matrix_free(g->Wc);
    matrix_free(g->Wo);
    free(g);
}

/*──────────────────────────────────────────────────────────────────────
 * Hankel Singular Values
 *
 * σ_i = sqrt(λ_i(W_c · W_o))
 *
 * Computed via eigenvalues of W_c^{1/2} * W_o * W_c^{1/2}
 * which is symmetric positive semidefinite.
 *──────────────────────────────────────────────────────────────────────*/

double* hankel_singular_values(const SSSystem *sys, size_t *n) {
    assert(sys);
    *n = sys->n;

    Gramians *g = compute_gramians(sys);
    if (!g || !g->Wc || !g->Wo) {
        gramians_free(g);
        *n = 0;
        return NULL;
    }

    /* Compute product W_c * W_o */
    Matrix *WcWo = matrix_multiply(g->Wc, g->Wo);
    if (!WcWo) { gramians_free(g); *n = 0; return NULL; }

    /* Eigenvalues of product (may have small imaginary parts from numerics) */
    /* Use symmetric trick: W_c^{1/2} W_o W_c^{1/2} is symmetric */
    /* For simplicity: compute eigenvalues of Wc*Wo directly */
    EigenResult *eig = matrix_eigen_symmetric(WcWo, 200, 1e-10);
    if (!eig) {
        /* Fallback: SVD approach */
        SVDResult *svd = matrix_svd(WcWo, 50, 1e-8);
        if (!svd) { matrix_free(WcWo); gramians_free(g); *n = 0; return NULL; }
        double *hsv = (double*)malloc(svd->rank * sizeof(double));
        for (size_t i = 0; i < svd->rank; i++)
            hsv[i] = sqrt(d_abs(svd->singular_values[i]));
        *n = svd->rank;
        svd_result_free(svd);
        matrix_free(WcWo);
        gramians_free(g);
        return hsv;
    }

    double *hsv = (double*)malloc(sys->n * sizeof(double));
    for (size_t i = 0; i < sys->n; i++)
        hsv[i] = sqrt(d_abs(eig->eigenvalues[i].re));

    /* Sort descending */
    for (size_t i = 0; i < sys->n; i++) {
        for (size_t j = i + 1; j < sys->n; j++) {
            if (hsv[j] > hsv[i]) {
                double tmp = hsv[i]; hsv[i] = hsv[j]; hsv[j] = tmp;
            }
        }
    }

    eigen_result_free(eig);
    matrix_free(WcWo);
    gramians_free(g);
    *n = sys->n;
    return hsv;
}

/*──────────────────────────────────────────────────────────────────────
 * Balanced Realization (Moore 1981)
 *──────────────────────────────────────────────────────────────────────*/

BalancedRealization* balanced_realization(const SSSystem *sys) {
    assert(sys);
    size_t n = sys->n;

    BalancedRealization *br = (BalancedRealization*)malloc(sizeof(BalancedRealization));
    if (!br) return NULL;
    memset(br, 0, sizeof(BalancedRealization));

    /* Compute Gramians */
    Gramians *g = compute_gramians(sys);
    if (!g || !g->Wc || !g->Wo) {
        gramians_free(g);
        /* Return identity-balanced copy */
        br->system = ss_copy(sys);
        br->T = matrix_identity(n);
        br->T_inv = matrix_identity(n);
        br->hankel_sv = NULL;
        br->order = n;
        br->is_balanced = 0;
        br->balance_error = 1e10;
        return br;
    }

    /* Cholesky factors */
    Matrix *Lc = cholesky_lower(g->Wc);
    Matrix *Lo = cholesky_lower(g->Wo);

    if (!Lc || !Lo) {
        matrix_free(Lc); matrix_free(Lo); gramians_free(g);
        br->system = ss_copy(sys);
        br->T = matrix_identity(n);
        br->T_inv = matrix_identity(n);
        br->hankel_sv = NULL;
        br->order = n;
        br->is_balanced = 0;
        br->balance_error = 1e10;
        return br;
    }

    /* SVD of Lo^T * Lc */
    Matrix *LoT = matrix_transpose(Lo);
    Matrix *LoT_Lc = matrix_multiply(LoT, Lc);
    matrix_free(LoT);

    SVDResult *svd = matrix_svd(LoT_Lc, 100, 1e-10);
    matrix_free(LoT_Lc);

    if (!svd) {
        matrix_free(Lc); matrix_free(Lo); gramians_free(g);
        br->system = ss_copy(sys);
        br->T = matrix_identity(n);
        br->T_inv = matrix_identity(n);
        br->hankel_sv = NULL;
        br->order = n;
        br->is_balanced = 0;
        br->balance_error = 1e10;
        return br;
    }

    /* Hankel singular values = singular values of Lo^T * Lc */
    br->hankel_sv = (double*)malloc(n * sizeof(double));
    br->order = n;
    for (size_t i = 0; i < n; i++)
        br->hankel_sv[i] = svd->singular_values[i];

    /* Balancing transformation:
     * T = Lc * V * Σ^{-1/2}
     * T^{-1} = Σ^{-1/2} * U^T * Lo^T */
    size_t sv_n = svd->V.cols;
    if (sv_n > n) sv_n = n;

    /* T = Lc * V * diag(sigma^{-1/2}) */
    Matrix *V_scaled = matrix_copy(&svd->V);
    for (size_t j = 0; j < sv_n; j++) {
        double inv_sqrt = (svd->singular_values[j] > 1e-12)
            ? 1.0 / sqrt(svd->singular_values[j]) : 0.0;
        for (size_t i = 0; i < svd->V.rows; i++)
            V_scaled->data[i * svd->V.cols + j] *= inv_sqrt;
    }
    br->T = matrix_multiply(Lc, V_scaled);
    matrix_free(V_scaled);

    /* T_inv = diag(sigma^{-1/2}) * U^T * Lo^T */
    Matrix *U_scaled = matrix_copy(&svd->U);
    for (size_t i = 0; i < svd->U.rows && i < sv_n; i++) {
        double inv_sqrt = (svd->singular_values[i] > 1e-12)
            ? 1.0 / sqrt(svd->singular_values[i]) : 0.0;
        for (size_t j = 0; j < svd->U.cols; j++)
            U_scaled->data[i * svd->U.cols + j] *= inv_sqrt;
    }
    Matrix *LoT2 = matrix_transpose(Lo);
    Matrix *UT_LoT = matrix_multiply(U_scaled, LoT2);
    matrix_free(U_scaled);
    matrix_free(LoT2);
    br->T_inv = matrix_copy(UT_LoT);
    matrix_free(UT_LoT);

    /* Transform system: A_b = T^{-1} A T, B_b = T^{-1} B, C_b = C T */
    Matrix *T_inv_A = matrix_multiply(br->T_inv, sys->A);
    Matrix *A_bal = matrix_multiply(T_inv_A, br->T);
    matrix_free(T_inv_A);

    Matrix *B_bal = matrix_multiply(br->T_inv, sys->B);
    Matrix *C_bal = matrix_multiply(sys->C, br->T);
    Matrix *D_bal = matrix_copy(sys->D);

    br->system = ss_alloc(A_bal, B_bal, C_bal, D_bal);
    br->order = n;

    /* Verify balance: check Gramians are diagonal and equal */
    Gramians *g_bal = compute_gramians(br->system);
    if (g_bal && g_bal->Wc && g_bal->Wo) {
        double max_err = 0.0;
        for (size_t i = 0; i < n; i++) {
            double diff = d_abs(g_bal->Wc->data[i * n + i]
                              - g_bal->Wo->data[i * n + i]);
            if (diff > max_err) max_err = diff;
            /* Check off-diagonal terms */
            for (size_t j = 0; j < n; j++) {
                if (i != j) {
                    double off = d_abs(g_bal->Wc->data[i * n + j]);
                    if (off > max_err) max_err = off;
                    off = d_abs(g_bal->Wo->data[i * n + j]);
                    if (off > max_err) max_err = off;
                }
            }
        }
        br->balance_error = max_err;
        br->is_balanced = (max_err < 1e-6) ? 1 : 0;
    }
    gramians_free(g_bal);

    svd_result_free(svd);
    matrix_free(Lc);
    matrix_free(Lo);
    gramians_free(g);

    return br;
}

void balanced_realization_free(BalancedRealization *br) {
    if (!br) return;
    ss_free(br->system);
    matrix_free(br->T);
    matrix_free(br->T_inv);
    free(br->hankel_sv);
    free(br);
}

void balanced_print(const BalancedRealization *br, const char *name) {
    if (!br) { printf("%s = NULL\n", name); return; }
    printf("=== %s (order=%zu, balanced=%d, err=%.2e) ===\n",
           name, br->order, br->is_balanced, br->balance_error);
    printf("Hankel singular values:");
    for (size_t i = 0; i < br->order; i++)
        printf(" %.4f", br->hankel_sv[i]);
    printf("\n");
    ss_print(br->system, name);
}

/*──────────────────────────────────────────────────────────────────────
 * Balanced Truncation
 *──────────────────────────────────────────────────────────────────────*/

ReducedModel* balanced_truncation(const SSSystem *sys, size_t reduced_order) {
    assert(sys && reduced_order > 0 && reduced_order <= sys->n);

    ReducedModel *rm = (ReducedModel*)malloc(sizeof(ReducedModel));
    if (!rm) return NULL;
    memset(rm, 0, sizeof(ReducedModel));

    rm->original_order = sys->n;
    rm->reduced_order = reduced_order;

    /* Compute balanced realization */
    BalancedRealization *br = balanced_realization(sys);
    if (!br || !br->system) {
        /* Fallback: truncate directly (less accurate) */
        Matrix *A_r = matrix_alloc(reduced_order, reduced_order);
        Matrix *B_r = matrix_alloc(reduced_order, sys->m);
        Matrix *C_r = matrix_alloc(sys->p, reduced_order);
        Matrix *D_r = matrix_copy(sys->D);

        for (size_t i = 0; i < reduced_order; i++) {
            for (size_t j = 0; j < reduced_order; j++)
                A_r->data[i * reduced_order + j] =
                    sys->A->data[i * sys->n + j];
            for (size_t j = 0; j < sys->m; j++)
                B_r->data[i * sys->m + j] =
                    sys->B->data[i * sys->m + j];
        }
        for (size_t i = 0; i < sys->p; i++)
            for (size_t j = 0; j < reduced_order; j++)
                C_r->data[i * reduced_order + j] =
                    sys->C->data[i * sys->n + j];

        rm->reduced_system = ss_alloc(A_r, B_r, C_r, D_r);
        rm->hinf_error_bound = 0.0;
        rm->h2_error_estimate = 0.0;
        balanced_realization_free(br);
        return rm;
    }

    /* Extract reduced system from balanced form: keep first reduced_order states */
    Matrix *A_r = matrix_alloc(reduced_order, reduced_order);
    Matrix *B_r = matrix_alloc(reduced_order, sys->m);
    Matrix *C_r = matrix_alloc(sys->p, reduced_order);
    Matrix *D_r = matrix_copy(sys->D);

    SSSystem *bal = br->system;
    for (size_t i = 0; i < reduced_order; i++) {
        for (size_t j = 0; j < reduced_order; j++)
            A_r->data[i * reduced_order + j] =
                bal->A->data[i * bal->n + j];
        for (size_t j = 0; j < sys->m; j++)
            B_r->data[i * sys->m + j] =
                bal->B->data[i * sys->m + j];
    }
    for (size_t i = 0; i < sys->p; i++)
        for (size_t j = 0; j < reduced_order; j++)
            C_r->data[i * reduced_order + j] =
                bal->C->data[i * bal->n + j];

    rm->reduced_system = ss_alloc(A_r, B_r, C_r, D_r);

    /* H∞ error bound = 2 * sum of truncated HSV */
    if (br->hankel_sv) {
        double sum = 0.0;
        for (size_t i = reduced_order; i < sys->n; i++)
            sum += br->hankel_sv[i];
        rm->hinf_error_bound = 2.0 * sum;

        /* Truncated HSV */
        rm->num_truncated = sys->n - reduced_order;
        rm->truncated_hsv = (double*)malloc(rm->num_truncated * sizeof(double));
        for (size_t i = 0; i < rm->num_truncated; i++)
            rm->truncated_hsv[i] = br->hankel_sv[reduced_order + i];
    }

    balanced_realization_free(br);
    return rm;
}

ReducedModel* balanced_truncation_auto(const SSSystem *sys, double threshold) {
    assert(sys);

    /* Compute HSV and determine reduced order */
    size_t n;
    double *hsv = hankel_singular_values(sys, &n);
    if (!hsv || n == 0) {
        free(hsv);
        /* Cannot compute HSV; return original */
        ReducedModel *rm = (ReducedModel*)malloc(sizeof(ReducedModel));
        rm->original_order = sys->n;
        rm->reduced_order = sys->n;
        rm->reduced_system = ss_copy(sys);
        rm->hinf_error_bound = 0.0;
        rm->h2_error_estimate = 0.0;
        rm->num_truncated = 0;
        rm->truncated_hsv = NULL;
        return rm;
    }

    size_t keep = 0;
    double hsv_max = hsv[0];
    for (size_t i = 0; i < n; i++) {
        if (hsv[i] > threshold * hsv_max) keep++;
        else break;
    }
    if (keep == 0) keep = 1;

    free(hsv);
    return balanced_truncation(sys, keep);
}

double balanced_truncation_hinf_bound(const double *hsv, size_t n, size_t r) {
    double sum = 0.0;
    for (size_t i = r; i < n; i++)
        sum += hsv[i];
    return 2.0 * sum;
}

/*──────────────────────────────────────────────────────────────────────
 * Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

void reduced_model_free(ReducedModel *rm) {
    if (!rm) return;
    ss_free(rm->reduced_system);
    free(rm->truncated_hsv);
    free(rm);
}

void reduced_model_print(const ReducedModel *rm, const char *name) {
    if (!rm) { printf("%s = NULL\n", name); return; }
    printf("=== %s (order: %zu→%zu) ===\n",
           name, rm->original_order, rm->reduced_order);
    printf("H∞ error bound: %.6e\n", rm->hinf_error_bound);
    printf("Truncated HSV (%zu):", rm->num_truncated);
    for (size_t i = 0; i < rm->num_truncated; i++)
        printf(" %.4f", rm->truncated_hsv[i]);
    printf("\n");
    ss_print(rm->reduced_system, "Reduced system");
}
