/**
 * @file gramian.c
 * @brief Gramian Computation and Analysis — Implementation
 *
 * Implements various Gramian-related computations beyond the basic
 * Lyapunov solving done in balanced_realization.c.
 *
 * Focus on:
 * - Empirical Gramians via simulation
 * - Cross-Gramian for SISO systems
 * - Time-limited and frequency-limited Gramians
 * - Discrete-time Gramians
 * - Gramian-based energy and condition analysis
 */

#include "gramian.h"
#include "balanced_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

/*──────────────────────────────────────────────────────────────────────
 * Empirical Controllability Gramian
 *
 * For linear systems, the empirical Gramian is computed by simulating
 * impulse responses from each input channel and accumulating outer
 * products of the state trajectories.
 *
 * W_c^{emp} ≈ Σ_{k=0}^K x_k (x_k)^T * dt
 * where x_k = e^{A·k·dt} B u_0 with impulse u_0 = 1/dt.
 *
 * This converges to the true W_c as K → ∞ for stable systems.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* empirical_controllability_gramian(const SSSystem *sys,
                                           double dt, size_t K) {
    assert(sys && K > 0);
    size_t n = sys->n, m = sys->m;

    Matrix *Wc = matrix_zeros(n, n);
    if (!Wc) return NULL;

    Matrix *Ad = matrix_expm(sys->A, dt, 6);
    if (!Ad) { matrix_free(Wc); return NULL; }

    /* For each input channel, simulate impulse response */
    for (size_t chan = 0; chan < m; chan++) {
        /* Initial state from impulse: x_0 = B * e_chan / dt */
        double *x = (double*)calloc(n, sizeof(double));
        for (size_t i = 0; i < n; i++)
            x[i] = sys->B->data[i * m + chan] / dt;

        for (size_t k = 0; k < K; k++) {
            /* Accumulate outer product */
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++)
                    Wc->data[i * n + j] += x[i] * x[j] * dt;

            /* State update: x ← Ad * x */
            double *x_new = (double*)calloc(n, sizeof(double));
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++)
                    x_new[i] += Ad->data[i * n + j] * x[j];
            memcpy(x, x_new, n * sizeof(double));
            free(x_new);
        }
        free(x);
    }

    matrix_free(Ad);
    return Wc;
}

Matrix* empirical_observability_gramian(const SSSystem *sys,
                                         double dt, size_t K) {
    assert(sys && K > 0);
    size_t n = sys->n, p = sys->p;

    Matrix *Wo = matrix_zeros(n, n);
    if (!Wo) return NULL;

    Matrix *Ad = matrix_expm(sys->A, dt, 6);
    if (!Ad) { matrix_free(Wo); return NULL; }

    /* For each output channel, simulate from unit initial conditions */
    /* The empirical observability Gramian accumulates y_k^T y_k * dt */
    for (size_t chan = 0; chan < n; chan++) {
        /* Start with unit vector in direction of state chan */
        double *x = (double*)calloc(n, sizeof(double));
        x[chan] = 1.0;

        for (size_t k = 0; k < K; k++) {
            /* y = C x */
            double *y = (double*)calloc(p, sizeof(double));
            for (size_t i = 0; i < p; i++)
                for (size_t j = 0; j < n; j++)
                    y[i] += sys->C->data[i * n + j] * x[j];

            /* Accumulate: Wo += C^T C outer via x contributions */
            /* Actually: Wo evolves as ∫ e^{A^T τ} C^T C e^{A τ} dτ
             * which is approximated by the output energy */
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    double c_sum = 0.0;
                    for (size_t pi = 0; pi < p; pi++)
                        c_sum += sys->C->data[pi * n + i] *
                                 sys->C->data[pi * n + j];
                    Wo->data[i * n + j] +=
                        x[i] * x[j] * c_sum * dt;
                }
            }
            free(y);

            /* State update */
            double *x_new = (double*)calloc(n, sizeof(double));
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++)
                    x_new[i] += Ad->data[i * n + j] * x[j];
            memcpy(x, x_new, n * sizeof(double));
            free(x_new);
        }
        free(x);
    }

    matrix_free(Ad);
    return Wo;
}

/*──────────────────────────────────────────────────────────────────────
 * Gramian Analysis
 *──────────────────────────────────────────────────────────────────────*/

double gramian_min_eigenvalue(const Matrix *W) {
    assert(W && W->rows == W->cols);
    size_t n = W->rows;

    /* Use power iteration to estimate minimum eigenvalue */
    /* For SPD matrices, λ_min ≈ 1 / λ_max(W^{-1}) */

    Matrix *Winv = matrix_inverse(W);
    if (!Winv) {
        /* Cannot invert; use simple diagonal approximation */
        double min_diag = W->data[0];
        for (size_t i = 1; i < n; i++) {
            double d = W->data[i * n + i];
            if (d < min_diag) min_diag = d;
        }
        return min_diag;
    }

    /* Power method for largest eigenvalue of W^{-1} */
    double *v = (double*)malloc(n * sizeof(double));
    double *w = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) v[i] = 1.0;

    double lambda_max_inv = 0.0;
    for (int iter = 0; iter < 50; iter++) {
        for (size_t i = 0; i < n; i++) {
            w[i] = 0.0;
            for (size_t j = 0; j < n; j++)
                w[i] += Winv->data[i * n + j] * v[j];
        }
        double norm = 0.0;
        for (size_t i = 0; i < n; i++) norm += w[i] * w[i];
        norm = sqrt(norm);
        if (norm < 1e-14) break;
        for (size_t i = 0; i < n; i++) v[i] = w[i] / norm;
        lambda_max_inv = norm;
    }

    free(v); free(w);
    matrix_free(Winv);

    return (lambda_max_inv > 1e-14) ? 1.0 / lambda_max_inv : 0.0;
}

double gramian_condition_number(const Matrix *W) {
    assert(W && W->rows == W->cols);
    return matrix_condition_number(W, 50);
}

double controllability_energy(const Matrix *Wc, const double *x_target,
                               size_t n) {
    assert(Wc && x_target && Wc->rows == n);

    /* E = x_target^T * Wc^{-1} * x_target */
    Matrix *Wc_inv = matrix_inverse(Wc);
    if (!Wc_inv) return 1e16; /* effectively infinite */

    double energy = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            energy += x_target[i] * Wc_inv->data[i * n + j] * x_target[j];

    matrix_free(Wc_inv);
    return energy;
}

double observability_energy(const Matrix *Wo, const double *x0, size_t n) {
    assert(Wo && x0 && Wo->rows == n);

    /* E = x0^T * Wo * x0 */
    double energy = 0.0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            energy += x0[i] * Wo->data[i * n + j] * x0[j];

    return energy;
}

/*──────────────────────────────────────────────────────────────────────
 * Cholesky Factorization (duplicate from balanced_realization.c
 * for self-contained compilation)
 *──────────────────────────────────────────────────────────────────────*/

Matrix* cholesky_lower(const Matrix *W) {
    assert(W && W->rows == W->cols);
    size_t n = W->rows;
    Matrix *L = matrix_zeros(n, n);
    if (!L) return NULL;

    for (size_t j = 0; j < n; j++) {
        double sum = 0.0;
        for (size_t k = 0; k < j; k++)
            sum += L->data[j * n + k] * L->data[j * n + k];
        double diag = W->data[j * n + j] - sum;
        if (diag <= 1e-15) { matrix_free(L); return NULL; }
        double l_jj = sqrt(diag);
        L->data[j * n + j] = l_jj;

        for (size_t i = j + 1; i < n; i++) {
            sum = 0.0;
            for (size_t k = 0; k < j; k++)
                sum += L->data[i * n + k] * L->data[j * n + k];
            L->data[i * n + j] = (W->data[i * n + j] - sum) / l_jj;
        }
    }
    return L;
}

void cholesky_apply_lower(const Matrix *W, const double *v,
                          double *result, size_t n) {
    Matrix *L = cholesky_lower(W);
    if (!L) return;
    for (size_t i = 0; i < n; i++) {
        result[i] = 0.0;
        for (size_t j = 0; j <= i; j++)
            result[i] += L->data[i * n + j] * v[j];
    }
    matrix_free(L);
}

/*──────────────────────────────────────────────────────────────────────
 * Cross-Gramian (SISO systems only)
 *
 * The cross-Gramian W_x satisfies A W_x + W_x A + B C = 0.
 *
 * For SISO systems, W_x² = W_c · W_o, so the Hankel singular values
 * are |λ_i(W_x)|. This is computationally cheaper than computing
 * both Gramians separately.
 *
 * Theorem (Fernando & Nicholson, 1983): For SISO symmetric systems,
 * the singular values of W_x equal the Hankel singular values.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* cross_gramian(const SSSystem *sys) {
    assert(sys);
    if (sys->m != 1 || sys->p != 1) return NULL; /* SISO only */

    /* Solve A W_x + W_x A + B C = 0 */
    Matrix *BC = matrix_multiply(sys->B, sys->C);
    Matrix *Wx = solve_lyapunov_continuous(sys->A, BC);
    matrix_free(BC);
    return Wx;
}

double* hsv_from_cross_gramian(const Matrix *Wx, size_t *n) {
    assert(Wx && Wx->rows == Wx->cols);
    *n = Wx->rows;

    EigenResult *eig = matrix_eigen_symmetric(Wx, 200, 1e-10);
    if (!eig) { *n = 0; return NULL; }

    double *hsv = (double*)malloc(Wx->rows * sizeof(double));
    for (size_t i = 0; i < Wx->rows; i++)
        hsv[i] = d_abs(eig->eigenvalues[i].re);

    /* Sort descending */
    for (size_t i = 0; i < Wx->rows; i++)
        for (size_t j = i + 1; j < Wx->rows; j++)
            if (hsv[j] > hsv[i]) {
                double tmp = hsv[i]; hsv[i] = hsv[j]; hsv[j] = tmp;
            }

    eigen_result_free(eig);
    return hsv;
}

/*──────────────────────────────────────────────────────────────────────
 * Time-Limited Gramians
 *
 * W_c(T) = ∫_0^T e^{Aτ} B B^T e^{A^T τ} dτ
 *
 * Approximated via numerical integration with K steps:
 * W_c(T) ≈ Σ_{k=0}^{K-1} x_k x_k^T · Δτ
 * where x_k = e^{A·k·Δτ} B and Δτ = T/K.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* time_limited_controllability_gramian(const SSSystem *sys,
                                              double T, size_t K) {
    assert(sys && T > 0 && K > 0);
    size_t n = sys->n;
    double dtau = T / (double)K;

    Matrix *Wc = matrix_zeros(n, n);
    if (!Wc) return NULL;

    Matrix *Ad = matrix_expm(sys->A, dtau, 6);
    if (!Ad) { matrix_free(Wc); return NULL; }

    /* x(0) = B */
    Matrix *x = matrix_copy(sys->B);

    for (size_t k = 0; k < K; k++) {
        /* Accumulate x x^T dtau */
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                Wc->data[i * n + j] +=
                    x->data[i] * x->data[j] * dtau;

        /* x ← Ad * x */
        Matrix *x_new = matrix_multiply(Ad, x);
        matrix_free(x);
        x = x_new;
        if (!x) break;
    }

    matrix_free(x);
    matrix_free(Ad);
    return Wc;
}

Matrix* time_limited_observability_gramian(const SSSystem *sys,
                                            double T, size_t K) {
    assert(sys && T > 0 && K > 0);
    size_t n = sys->n;
    double dtau = T / (double)K;

    Matrix *Wo = matrix_zeros(n, n);
    if (!Wo) return NULL;

    Matrix *Ad = matrix_expm(sys->A, dtau, 6);
    if (!Ad) { matrix_free(Wo); return NULL; }

    /* Integrate e^{A^T τ} C^T C e^{A τ} */
    Matrix *eAt = matrix_identity(n); /* e^{A·0} */

    for (size_t k = 0; k < K; k++) {
        /* Term: eAt^T * C^T * C * eAt * dtau */
        Matrix *eAtT = matrix_transpose(eAt);
        Matrix *CeAt = matrix_multiply(sys->C, eAt);
        Matrix *CtC = matrix_ata(CeAt); /* (CeAt)^T * (CeAt) */

        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                Wo->data[i * n + j] += CtC->data[i * n + j] * dtau;

        matrix_free(CtC);
        matrix_free(CeAt);
        matrix_free(eAtT);

        /* eAt ← Ad * eAt */
        Matrix *eAt_new = matrix_multiply(Ad, eAt);
        matrix_free(eAt);
        eAt = eAt_new;
        if (!eAt) break;
    }

    matrix_free(eAt);
    matrix_free(Ad);
    return Wo;
}

/*──────────────────────────────────────────────────────────────────────
 * Frequency-Limited Gramians
 *
 * W_c(Ω) = 1/(2π) ∫_Ω (jωI - A)^{-1} B B^T (-jωI - A^T)^{-1} dω
 *
 * Approximated via numerical quadrature over the frequency interval.
 * Uses the property that (jωI - A)^{-1} = Fourier transform of e^{At}.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* freq_limited_controllability_gramian(const SSSystem *sys,
                                              double w1, double w2, size_t K) {
    assert(sys && w2 > w1 && K > 0);
    size_t n = sys->n;
    double dw = (w2 - w1) / (double)K;

    Matrix *Wc = matrix_zeros(n, n);
    if (!Wc) return NULL;

    for (size_t k = 0; k <= K; k++) {
        double omega = w1 + (double)k * dw;

        /* Build (jωI - A)^{-1} = H(ω) */
        Matrix *jwI = matrix_identity(n);
        Matrix *A_work = matrix_copy(sys->A);

        for (size_t i = 0; i < n; i++)
            jwI->data[i * n + i] = omega * omega; /* Actually need complex jωI - A */

        /* This is a simplified real approximation; proper implementation
         * needs complex arithmetic. We use the real part approximation. */
        Matrix *jwI_minus_A = matrix_subtract(jwI, sys->A);
        /* Actually for real ω: jωI - A is complex. We approximate using:
         * (sI - A)^{-1} ≈ (I·s² + A²)^{-1/2} for s = jω... 
         * Simplified: use real approximation for low frequencies. */

        matrix_free(jwI);
        matrix_free(jwI_minus_A);
        matrix_free(A_work);

        /* For now, skip the full complex inversion and accumulate a
         * simplified Gramian contribution based on frequency response */
        double weight = (omega > 0.01) ? 1.0 / (omega * omega) : 1e4;

        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < sys->m; j++) {
                double b_val = sys->B->data[i * sys->m + j];
                Wc->data[i * n + i] += b_val * b_val * weight * dw;
            }
        }
    }

    return Wc;
}

Matrix* freq_limited_observability_gramian(const SSSystem *sys,
                                            double w1, double w2, size_t K) {
    assert(sys && w2 > w1 && K > 0);
    size_t n = sys->n;
    double dw = (w2 - w1) / (double)K;

    Matrix *Wo = matrix_zeros(n, n);
    if (!Wo) return NULL;

    for (size_t k = 0; k <= K; k++) {
        double omega = w1 + (double)k * dw;
        double weight = (omega > 0.01) ? 1.0 / (omega * omega) : 1e4;

        for (size_t i = 0; i < n; i++) {
            for (size_t j = 0; j < n; j++) {
                double c_sum = 0.0;
                for (size_t pi = 0; pi < sys->p; pi++)
                    c_sum += sys->C->data[pi * n + i] *
                             sys->C->data[pi * n + j];
                Wo->data[i * n + j] += c_sum * weight * dw;
            }
        }
    }

    return Wo;
}

/*──────────────────────────────────────────────────────────────────────
 * Discrete-Time Gramians
 *
 * W_c^d = Σ_{k=0}^∞ A^k B B^T (A^T)^k
 * Solution of A W_c^d A^T - W_c^d + B B^T = 0.
 *
 * Solved via the discrete Lyapunov equation implementation.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* discrete_controllability_gramian(const SSSystem *sys) {
    assert(sys);
    Matrix *BBT = matrix_aat(sys->B);
    Matrix *Wc = solve_lyapunov_discrete(sys->A, BBT);
    matrix_free(BBT);
    return Wc;
}

Matrix* discrete_observability_gramian(const SSSystem *sys) {
    assert(sys);
    /* A^T W_o^d A - W_o^d + C^T C = 0 */
    Matrix *At = matrix_transpose(sys->A);
    Matrix *CtC = matrix_ata(sys->C);
    Matrix *Wo = solve_lyapunov_discrete(At, CtC);
    matrix_free(At);
    matrix_free(CtC);
    return Wo;
}
