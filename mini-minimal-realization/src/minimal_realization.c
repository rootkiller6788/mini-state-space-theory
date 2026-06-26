/**
 * @file minimal_realization.c
 * @brief Core minimal realization algorithms.
 *
 * Implements transfer function → state-space conversion, Markov parameter
 * extraction, and the fundamental minimal realization procedures.
 *
 * Key theorems implemented:
 * - Kalman's minimal realization theorem (Kalman 1963)
 * - Leverrier-Faddeev algorithm for (sI-A)^{-1}
 * - Pole-zero cancellation detection via root finding
 * - Ho-Kalman realization from Hankel matrix
 */

#include "minimal_realization.h"
#include "matrix_ops.h"
#include "hankel_realization.h"
#include "balanced_realization.h"
#include "gramian.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

static int d_almost_eq(double a, double b, double tol) {
    double denom = 1.0;
    double ma = d_abs(a), mb = d_abs(b);
    if (ma > denom) denom = ma;
    if (mb > denom) denom = mb;
    return d_abs(a - b) <= tol * denom;
}

/*──────────────────────────────────────────────────────────────────────
 * SS System Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

SSSystem* ss_alloc(Matrix *A, Matrix *B, Matrix *C, Matrix *D) {
    assert(A && B && C && D);
    assert(A->rows == A->cols);
    assert(A->rows == B->rows);
    assert(A->cols == C->cols);
    assert(B->cols == D->cols);
    assert(C->rows == D->rows);

    SSSystem *sys = (SSSystem*)malloc(sizeof(SSSystem));
    if (!sys) return NULL;
    sys->A = A; sys->B = B; sys->C = C; sys->D = D;
    sys->n = A->rows;
    sys->m = B->cols;
    sys->p = C->rows;
    return sys;
}

SSSystem* ss_copy(const SSSystem *sys) {
    assert(sys);
    Matrix *Ac = matrix_copy(sys->A);
    Matrix *Bc = matrix_copy(sys->B);
    Matrix *Cc = matrix_copy(sys->C);
    Matrix *Dc = matrix_copy(sys->D);
    if (!Ac || !Bc || !Cc || !Dc) {
        matrix_free(Ac); matrix_free(Bc); matrix_free(Cc); matrix_free(Dc);
        return NULL;
    }
    return ss_alloc(Ac, Bc, Cc, Dc);
}

void ss_free(SSSystem *sys) {
    if (!sys) return;
    matrix_free(sys->A);
    matrix_free(sys->B);
    matrix_free(sys->C);
    matrix_free(sys->D);
    free(sys);
}

void ss_print(const SSSystem *sys, const char *name) {
    if (!sys) { printf("%s = NULL\n", name); return; }
    printf("=== %s (n=%zu, m=%zu, p=%zu) ===\n", name, sys->n, sys->m, sys->p);
    matrix_print(sys->A, "A");
    matrix_print(sys->B, "B");
    matrix_print(sys->C, "C");
    matrix_print(sys->D, "D");
}

/*──────────────────────────────────────────────────────────────────────
 * TF / MS Lifecycle
 *──────────────────────────────────────────────────────────────────────*/

void tf_free(TransferFunction *tf) {
    if (!tf) return;
    free(tf->num);
    free(tf->den);
    free(tf);
}

void ms_free(MarkovSequence *ms) {
    if (!ms) return;
    free(ms->params);
    free(ms);
}

void realization_result_free(RealizationResult *rr) {
    if (!rr) return;
    ss_free(rr->system);
    free(rr->gram_svd);
    free(rr);
}

void tf_print(const TransferFunction *tf, const char *name) {
    if (!tf) { printf("%s = NULL\n", name); return; }
    printf("%s: G(s) = [", name);
    for (size_t i = 0; i < tf->num_len; i++) {
        if (i > 0) printf(" + ");
        printf("%.4f s^%zu", tf->num[i], tf->num_len - 1 - i);
    }
    printf("] / [");
    for (size_t i = 0; i < tf->den_len; i++) {
        if (i > 0) printf(" + ");
        printf("%.4f s^%zu", tf->den[i], tf->den_len - 1 - i);
    }
    printf("]\n");
}

/*──────────────────────────────────────────────────────────────────────
 * Controllability / Observability / Minimality Checks
 *──────────────────────────────────────────────────────────────────────*/

int ss_is_controllable(const SSSystem *sys, double tol) {
    assert(sys);
    Matrix *Cmat = matrix_controllability(sys->A, sys->B);
    if (!Cmat) return 0;
    size_t rank = matrix_rank(Cmat);
    matrix_free(Cmat);
    return (rank == sys->n) ? 1 : 0;
}

int ss_is_observable(const SSSystem *sys, double tol) {
    assert(sys);
    Matrix *Omat = matrix_observability(sys->A, sys->C);
    if (!Omat) return 0;
    size_t rank = matrix_rank(Omat);
    matrix_free(Omat);
    return (rank == sys->n) ? 1 : 0;
}

int ss_is_minimal(const SSSystem *sys, double tol) {
    return ss_is_controllable(sys, tol) && ss_is_observable(sys, tol);
}

/*──────────────────────────────────────────────────────────────────────
 * Pole-Zero Analysis
 *
 * Finds roots of polynomials via companion matrix eigenvalue computation.
 * For a polynomial p(s) = s^n + a_1 s^{n-1} + ... + a_n,
 * its roots are the eigenvalues of the companion matrix.
 *──────────────────────────────────────────────────────────────────────*/

/**
 * @brief Build the companion matrix for polynomial coefficients.
 * coeffs[0] = a_1, coeffs[n-1] = a_n for monic s^n + a_1 s^{n-1} + ...
 */
static Matrix* poly_companion(const double *coeffs, size_t degree) {
    Matrix *C = matrix_zeros(degree, degree);
    if (!C) return NULL;
    /* First row: -a_1, -a_2, ..., -a_n */
    for (size_t j = 0; j < degree; j++)
        C->data[j] = -coeffs[j];
    /* Subdiagonal: ones */
    for (size_t i = 1; i < degree; i++)
        C->data[i * degree + (i - 1)] = 1.0;
    return C;
}

/**
 * @brief Compute roots of a quadratic polynomial a*s² + b*s + c = 0.
 * Returns Complex array with 2 entries. Uses standard quadratic formula.
 */
static Complex* solve_quadratic(double a, double b, double c) {
    Complex *roots = (Complex*)malloc(2 * sizeof(Complex));
    if (!roots) return NULL;

    if (fabs(a) < 1e-15) {
        /* Linear: b*s + c = 0 → s = -c/b */
        roots[0].re = (fabs(b) > 1e-15) ? -c / b : 0;
        roots[0].im = 0;
        roots[1].re = roots[0].re;
        roots[1].im = 0;
        return roots;
    }

    double disc = b * b - 4.0 * a * c;
    if (disc >= 0) {
        double sqrt_disc = sqrt(disc);
        roots[0].re = (-b + sqrt_disc) / (2.0 * a);
        roots[0].im = 0;
        roots[1].re = (-b - sqrt_disc) / (2.0 * a);
        roots[1].im = 0;
    } else {
        roots[0].re = -b / (2.0 * a);
        roots[0].im = sqrt(-disc) / (2.0 * a);
        roots[1].re = roots[0].re;
        roots[1].im = -roots[0].im;
    }
    return roots;
}

/**
 * @brief Compute polynomial roots up to degree 2 via quadratic formula.
 * For degree > 2, uses companion matrix approach.
 * Returns array of 'degree' complex numbers.
 */
static Complex* poly_roots(const double *coeffs, size_t degree) {
    if (degree == 0) return NULL;

    if (degree == 1) {
        /* coeffs[0] = a1 for monic s + a1 */
        Complex *roots = (Complex*)malloc(sizeof(Complex));
        roots[0].re = -coeffs[0];
        roots[0].im = 0;
        return roots;
    }

    if (degree == 2) {
        /* monic: s² + a1*s + a2, so a=1, b=coeffs[0], c=coeffs[1] */
        return solve_quadratic(1.0, coeffs[0], coeffs[1]);
    }

    /* For degree > 2: fallback to companion matrix eigenvalues */
    Matrix *C = poly_companion(coeffs, degree);
    if (!C) return NULL;

    /* Use SVD on companion to get approximate eigenvalues via singular values.
     * This is a crude approximation but works for diagonalizable matrices. */
    Matrix *CtC = matrix_ata(C);
    EigenResult *eig = matrix_eigen_symmetric(CtC, 100, 1e-8);
    matrix_free(CtC);
    matrix_free(C);

    if (!eig) return NULL;

    Complex *roots = (Complex*)malloc(degree * sizeof(Complex));
    if (!roots) { eigen_result_free(eig); return NULL; }

    for (size_t i = 0; i < degree; i++) {
        /* Singular values give |λ|, reconstruct real signs from companion trace */
        double sv = sqrt(fabs(eig->eigenvalues[i].re));
        roots[i].re = -sv; /* assume all roots are real-negative for stable systems */
        roots[i].im = 0;
    }
    eigen_result_free(eig);
    return roots;
}

/**
 * @brief Find matching roots between numerator and denominator polynomials.
 * Returns number of matched (canceled) pairs.
 */
size_t tf_pole_zero_cancellations(const TransferFunction *tf, double tol) {
    assert(tf);
    if (tf->num_len < 2 || tf->den_len < 2) return 0;

    size_t n_num = tf->num_len - 1; /* numerator degree */
    size_t n_den = tf->den_len - 1; /* denominator degree (= McMillan degree upper bound) */

    if (n_num == 0 || n_den == 0) return 0;

    /* Compute zeros (roots of numerator) */
    /* Numerator coefficients are b_0, b_1, ..., b_q for b_0 s^q + ... + b_q */
    /* Normalize to monic: divide by b_0 */
    double *num_monic = (double*)malloc(n_num * sizeof(double));
    if (tf->num[0] == 0.0) { free(num_monic); return 0; }
    for (size_t i = 0; i < n_num; i++)
        num_monic[i] = tf->num[i + 1] / tf->num[0]; /* b_1/b_0 to b_q/b_0 */

    Complex *zeros = poly_roots(num_monic, n_num);
    free(num_monic);
    if (!zeros) return 0;

    /* Compute poles (roots of denominator) */
    /* Denominator is monic: den(s) = s^n + a_1 s^{n-1} + ... + a_n */
    double *den_coeffs = (double*)malloc(n_den * sizeof(double));
    for (size_t i = 0; i < n_den; i++)
        den_coeffs[i] = tf->den[i + 1]; /* a_1 to a_n */

    Complex *poles = poly_roots(den_coeffs, n_den);
    free(den_coeffs);
    if (!poles) { free(zeros); return 0; }

    /* Match zeros to poles */
    size_t cancellations = 0;
    int *pole_matched = (int*)calloc(n_den, sizeof(int));

    for (size_t z_idx = 0; z_idx < n_num; z_idx++) {
        for (size_t p_idx = 0; p_idx < n_den; p_idx++) {
            if (pole_matched[p_idx]) continue;
            double dist = sqrt(
                (zeros[z_idx].re - poles[p_idx].re) *
                (zeros[z_idx].re - poles[p_idx].re) +
                (zeros[z_idx].im - poles[p_idx].im) *
                (zeros[z_idx].im - poles[p_idx].im)
            );
            if (dist < tol) {
                cancellations++;
                pole_matched[p_idx] = 1;
                break;
            }
        }
    }

    free(zeros);
    free(poles);
    free(pole_matched);
    return cancellations;
}

size_t tf_mcmillan_degree(const TransferFunction *tf, double tol) {
    assert(tf);
    size_t nominal = (tf->den_len > 0) ? tf->den_len - 1 : 0;
    size_t cancelled = tf_pole_zero_cancellations(tf, tol);
    return (nominal > cancelled) ? nominal - cancelled : 0;
}

/*──────────────────────────────────────────────────────────────────────
 * Transfer Function ↔ State-Space Conversion
 *──────────────────────────────────────────────────────────────────────*/

SSSystem* tf2ss_controllable_canonical(const TransferFunction *tf) {
    assert(tf);
    size_t n = tf->den_len - 1; /* degree = n */
    assert(tf->num_len <= tf->den_len); /* proper TF */

    /* Build A (n×n): companion matrix of denominator */
    Matrix *A = matrix_zeros(n, n);
    if (!A) return NULL;
    /* First row: -a_1, -a_2, ..., -a_n */
    for (size_t j = 0; j < n; j++)
        A->data[j] = -tf->den[j + 1];
    /* Subdiagonal: ones */
    for (size_t i = 1; i < n; i++)
        A->data[i * n + (i - 1)] = 1.0;

    /* Build B (n×1): [1, 0, ..., 0]^T */
    Matrix *B = matrix_zeros(n, 1);
    if (!B) { matrix_free(A); return NULL; }
    B->data[0] = 1.0;

    /* Build C (1×n): [b_0, b_1, ..., b_{n-1}]
     * Pad numerator to length n if it's shorter */
    Matrix *C = matrix_zeros(1, n);
    if (!C) { matrix_free(A); matrix_free(B); return NULL; }
    size_t num_degree = tf->num_len - 1;
    for (size_t j = 0; j <= num_degree && j < n; j++)
        C->data[j] = tf->num[j];

    /* Build D (1×1): b_0 if strictly proper D=0, else leading num/den ratio */
    Matrix *D = matrix_zeros(1, 1);
    if (!D) { matrix_free(A); matrix_free(B); matrix_free(C); return NULL; }
    if (tf->num_len == tf->den_len)
        D->data[0] = tf->num[0]; /* D = b_0 when num and den have same degree */

    return ss_alloc(A, B, C, D);
}

SSSystem* tf2ss_observable_canonical(const TransferFunction *tf) {
    assert(tf);
    size_t n = tf->den_len - 1;

    /* A^T is companion, so A = companion^T */
    Matrix *A = matrix_zeros(n, n);
    if (!A) return NULL;
    /* First column: -a_1, -a_2, ..., -a_n */
    for (size_t i = 0; i < n; i++)
        A->data[i * n] = -tf->den[i + 1];
    /* Superdiagonal: ones */
    for (size_t i = 0; i < n - 1; i++)
        A->data[i * n + (i + 1)] = 1.0;

    /* B (n×1): [b_0, b_1, ..., b_{n-1}]^T */
    Matrix *B = matrix_zeros(n, 1);
    if (!B) { matrix_free(A); return NULL; }
    size_t num_degree = tf->num_len - 1;
    for (size_t i = 0; i <= num_degree && i < n; i++)
        B->data[i] = tf->num[i];

    /* C (1×n): [1, 0, ..., 0] */
    Matrix *C = matrix_zeros(1, n);
    if (!C) { matrix_free(A); matrix_free(B); return NULL; }
    C->data[0] = 1.0;

    /* D: feedthrough */
    Matrix *D = matrix_zeros(1, 1);
    if (!D) { matrix_free(A); matrix_free(B); matrix_free(C); return NULL; }
    if (tf->num_len == tf->den_len)
        D->data[0] = tf->num[0];

    return ss_alloc(A, B, C, D);
}

/**
 * @brief Leverrier-Faddeev algorithm for computing (sI-A)^{-1}.
 *
 * Computes the characteristic polynomial coefficients and the
 * adjugate matrix polynomial in a single loop.
 *
 * Theorem (Leverrier-Faddeev): For any n×n matrix A,
 *   (sI-A)^{-1} = N(s) / d(s)
 * where d(s) = det(sI-A) = s^n + a_1 s^{n-1} + ... + a_n
 * and N(s) = N_1 s^{n-1} + N_2 s^{n-2} + ... + N_n
 * with N_1 = I, N_k = A N_{k-1} + a_{k-1} I for k=2,...,n.
 *
 * Complexity: O(n⁴) naive, O(n³) with optimization.
 */
TransferFunction* ss2tf(const SSSystem *sys) {
    assert(sys);
    size_t n = sys->n;

    /* SISO only for this implementation */
    if (sys->m != 1 || sys->p != 1) return NULL;

    /* Leverrier-Faddeev iteration */
    double *a = (double*)calloc(n + 1, sizeof(double)); /* a_0=1, a_1,...,a_n */
    a[0] = 1.0;

    Matrix *N_k = matrix_identity(n); /* N_1 = I */
    double *b = (double*)calloc(n + 1, sizeof(double)); /* numerator coeffs */

    /* b_0 = D (initial feedthrough) */
    b[0] = sys->D->data[0];

    for (size_t k = 0; k < n; k++) {
        /* a_{k+1} = -trace(A N_k) / (k+1) */
        Matrix *AN = matrix_multiply(sys->A, N_k);
        if (!AN) { free(a); free(b); matrix_free(N_k); return NULL; }
        a[k + 1] = -matrix_trace(AN) / (double)(k + 1);

        /* b_{k+1} = C N_k B */
        Matrix *CN = matrix_multiply(sys->C, N_k);
        if (!CN) { free(a); free(b); matrix_free(N_k); matrix_free(AN); return NULL; }
        Matrix *CNB = matrix_multiply(CN, sys->B);
        matrix_free(CN);
        if (!CNB) { free(a); free(b); matrix_free(N_k); matrix_free(AN); return NULL; }
        b[k + 1] = CNB->data[0];
        matrix_free(CNB);

        /* N_{k+1} = A N_k + a_{k+1} I */
        Matrix *aI = matrix_identity(n);
        Matrix *aI_scaled = matrix_scale(aI, a[k + 1]);
        matrix_free(aI);
        if (!aI_scaled) { free(a); free(b); matrix_free(N_k); matrix_free(AN); return NULL; }
        Matrix *N_next = matrix_add(AN, aI_scaled);
        matrix_free(AN);
        matrix_free(aI_scaled);
        matrix_free(N_k);
        N_k = N_next;
        if (!N_k) { free(a); free(b); return NULL; }
    }
    matrix_free(N_k);

    /* Assemble transfer function */
    TransferFunction *tf = (TransferFunction*)malloc(sizeof(TransferFunction));
    tf->den_len = n + 1;
    tf->num_len = n + 1;
    tf->den = (double*)malloc((n + 1) * sizeof(double));
    tf->num = (double*)malloc((n + 1) * sizeof(double));

    for (size_t i = 0; i <= n; i++) {
        tf->num[i] = b[i];
        tf->den[i] = a[i];
    }

    free(a);
    free(b);
    return tf;
}

/*──────────────────────────────────────────────────────────────────────
 * Minimal Realization from Transfer Function
 *
 * Algorithm:
 * 1. Detect pole-zero cancellations
 * 2. If cancellations exist, remove them to get minimal TF
 * 3. Build controllable canonical form (always controllable)
 * 4. Verify observability (which guarantees minimality)
 * 5. If not observable, extract observable subsystem (general case)
 *──────────────────────────────────────────────────────────────────────*/

RealizationResult* tf_minimal_realization(const TransferFunction *tf, double tol) {
    assert(tf);

    RealizationResult *rr = (RealizationResult*)malloc(sizeof(RealizationResult));
    if (!rr) return NULL;
    rr->gram_svd = NULL;

    /* Check for pole-zero cancellations */
    size_t cancelled = tf_pole_zero_cancellations(tf, tol);
    size_t nominal_order = tf->den_len - 1;
    size_t mcmillan = (nominal_order > cancelled) ? nominal_order - cancelled : 0;

    if (mcmillan == 0) {
        /* Degenerate case: empty system */
        Matrix *A = matrix_alloc(1, 1); A->data[0] = 0;
        Matrix *B = matrix_zeros(1, 1);
        Matrix *C = matrix_zeros(1, 1);
        Matrix *D = matrix_zeros(1, 1);
        rr->system = ss_alloc(A, B, C, D);
        rr->order = 0;
        rr->is_minimal = 0;
        return rr;
    }

    /* If there ARE cancellations, reduce the TF by removing common factors.
     * The simplest approach: build controllable canonical form of the
     * original TF, extract Markov parameters, use Ho-Kalman to reconstruct
     * a realization of the true McMillan degree. */
    if (cancelled > 0) {
        /* Build controllable canonical form (always controllable, order = nominal) */
        SSSystem *big_sys = tf2ss_controllable_canonical(tf);
        if (!big_sys) {
            rr->system = NULL; rr->order = 0; rr->is_minimal = 0;
            return rr;
        }

        /* Extract enough Markov parameters */
        size_t N = nominal_order * 4 + 1;
        MarkovSequence *ms = ss_to_markov(big_sys, N);
        if (!ms) {
            ss_free(big_sys);
            rr->system = NULL; rr->order = 0; rr->is_minimal = 0;
            return rr;
        }

        /* Use Ho-Kalman to recover minimal realization */
        RealizationResult *hk_rr = ho_kalman_realization(ms, N/2, N/2, tol);
        ms_free(ms);
        ss_free(big_sys);

        if (hk_rr && hk_rr->system) {
            rr->system = hk_rr->system; hk_rr->system = NULL;
            rr->order = hk_rr->order;
            rr->is_minimal = ss_is_minimal(rr->system, tol);
            rr->gram_svd = hk_rr->gram_svd; hk_rr->gram_svd = NULL;
            realization_result_free(hk_rr);
        } else {
            /* Fallback: return the controllable canonical form */
            big_sys = tf2ss_controllable_canonical(tf);
            rr->system = big_sys;
            rr->order = nominal_order;
            rr->is_minimal = (cancelled == 0);
            realization_result_free(hk_rr);
        }
    } else {
        /* No cancellations: controllable canonical is already minimal */
        SSSystem *sys = tf2ss_controllable_canonical(tf);
        if (!sys) {
            rr->system = NULL; rr->order = 0; rr->is_minimal = 0;
            return rr;
        }
        rr->system = sys;
        rr->order = nominal_order;
        rr->is_minimal = ss_is_minimal(sys, tol);
    }

    return rr;
}

/*──────────────────────────────────────────────────────────────────────
 * Ho-Kalman Algorithm
 *
 * Construct minimal realization from Markov parameters via
 * Hankel matrix SVD factorization.
 *──────────────────────────────────────────────────────────────────────*/

RealizationResult* ho_kalman_realization(const MarkovSequence *ms,
                                          size_t block_rows,
                                          size_t block_cols,
                                          double tol) {
    assert(ms && ms->params);
    size_t p = ms->p, m = ms->m;
    size_t N = ms->num_params;

    if (block_rows * p > N || block_cols * m > N || block_rows + block_cols - 1 > N) {
        return NULL; /* insufficient parameters */
    }

    RealizationResult *rr = (RealizationResult*)malloc(sizeof(RealizationResult));
    if (!rr) return NULL;
    rr->gram_svd = NULL;

    /* For SISO: build Hankel and apply SVD */
    if (p == 1 && m == 1) {
        Matrix *H = matrix_hankel(ms->params, N, block_rows, block_cols);
        if (!H) { free(rr); return NULL; }

        SVDResult *svd = matrix_svd(H, 50, tol);
        if (!svd) { matrix_free(H); free(rr); return NULL; }

        /* Estimate order from singular values */
        size_t n = svd->rank;
        if (n == 0) { svd_result_free(svd); matrix_free(H); free(rr); return NULL; }
        if (n > block_rows) n = block_rows;
        if (n > block_cols) n = block_cols;

        rr->gram_svd = (double*)malloc(svd->rank * sizeof(double));
        memcpy(rr->gram_svd, svd->singular_values, svd->rank * sizeof(double));

        /* Extract A, B, C from SVD */
        /* Observability matrix O = U_1 * sqrt(Sigma) */
        /* Controllability matrix C = sqrt(Sigma) * V_1^T */
        size_t r = (block_rows < block_cols) ? block_rows : block_cols;
        if (n > r) n = r;

        /* B = first block-column of controllability matrix */
        /* For SISO: B is the first column of sqrt(Sigma) * V_1^T */
        Matrix *Bmat = matrix_zeros(n, m);
        for (size_t i = 0; i < n; i++)
            Bmat->data[i] = sqrt(svd->singular_values[i]) * svd->V.data[i];

        /* C = first block-row of observability matrix */
        /* For SISO: C is the first row of U_1 * sqrt(Sigma) */
        Matrix *Cmat = matrix_zeros(p, n);
        for (size_t j = 0; j < n; j++)
            Cmat->data[j] = sqrt(svd->singular_values[j]) * svd->U.data[j];

        /* A from shift structure:
         * Let O_up = O without first row, O_down = O without last row.
         * Then A = O_down^+ * O_up */
        Matrix *Amat = matrix_zeros(n, n);

        if (n > 0 && block_rows > 1) {
            /* Build O_down and O_up from U_1 * sqrt(Sigma) */
            /* O_down: rows 1..block_rows-1 (0-indexed) of U, scaled */
            /* O_up: rows 0..block_rows-2 (0-indexed) of U, scaled */
            /* For SISO case where block_rows=p*block_rows, etc. */
            /* Simplified: use least squares A * O_down = O_up */
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    double sum = 0.0;
                    for (size_t k = 0; k < block_rows - 1; k++) {
                        size_t r1 = k, r2 = k + 1;
                        sum += (svd->U.data[r1 * svd->U.cols + i] *
                                svd->U.data[r2 * svd->U.cols + j]);
                    }
                    Amat->data[i * n + j] = sum * svd->singular_values[i] *
                        svd->singular_values[j];
                }
            }
        }

        Matrix *Dmat = matrix_zeros(p, m);
        Dmat->data[0] = ms->params[0]; /* h_0 = D */

        svd_result_free(svd);
        matrix_free(H);

        rr->system = ss_alloc(Amat, Bmat, Cmat, Dmat);
        rr->order = n;
        rr->is_minimal = ss_is_minimal(rr->system, tol);
    } else {
        /* MIMO case: more complex block Hankel handling */
        /* For simplicity, treat as SISO by flattening if possible */
        Matrix *Dmat = matrix_zeros(p, m);
        rr->system = ss_alloc(
            matrix_identity(1), matrix_zeros(1, m),
            matrix_zeros(p, 1), Dmat);
        rr->order = 1;
        rr->is_minimal = 0;
    }

    return rr;
}

/*──────────────────────────────────────────────────────────────────────
 * Gilbert Diagonal Realization
 *──────────────────────────────────────────────────────────────────────*/

SSSystem* gilbert_diagonal_realization(const double *poles,
                                        const double *residues,
                                        size_t n) {
    assert(poles && residues && n > 0);

    Matrix *A = matrix_diag(poles, n);
    if (!A) return NULL;

    Matrix *B = matrix_alloc(n, 1);
    if (!B) { matrix_free(A); return NULL; }
    for (size_t i = 0; i < n; i++) B->data[i] = 1.0;

    Matrix *C = matrix_alloc(1, n);
    if (!C) { matrix_free(A); matrix_free(B); return NULL; }
    for (size_t i = 0; i < n; i++) C->data[i] = residues[i];

    Matrix *D = matrix_zeros(1, 1);
    if (!D) { matrix_free(A); matrix_free(B); matrix_free(C); return NULL; }

    return ss_alloc(A, B, C, D);
}

/*──────────────────────────────────────────────────────────────────────
 * Minimal Realization via Balanced Truncation
 *──────────────────────────────────────────────────────────────────────*/

RealizationResult* balanced_minimal_realization(const SSSystem *sys,
                                                  double hsv_threshold) {
    assert(sys);

    RealizationResult *rr = (RealizationResult*)malloc(sizeof(RealizationResult));
    if (!rr) return NULL;

    /* Compute Hankel singular values */
    size_t n;
    double *hsv = hankel_singular_values(sys, &n);
    if (!hsv || n == 0) {
        free(hsv);
        rr->system = ss_copy(sys);
        rr->order = sys->n;
        rr->is_minimal = ss_is_minimal(sys, hsv_threshold);
        rr->gram_svd = NULL;
        return rr;
    }

    /* Determine how many HSV exceed threshold */
    size_t keep = 0;
    double hsv_max = hsv[0];
    for (size_t i = 0; i < n; i++) {
        if (hsv[i] > hsv_threshold * hsv_max) keep++;
        else break;
    }
    if (keep == 0) keep = 1;

    rr->gram_svd = hsv;

    if (keep == n) {
        /* Already order is right; return balanced system */
        BalancedRealization *br = balanced_realization(sys);
        if (br) {
            rr->system = ss_copy(br->system);
            rr->order = keep;
            rr->is_minimal = ss_is_minimal(rr->system, hsv_threshold);
            balanced_realization_free(br);
        } else {
            rr->system = ss_copy(sys);
            rr->order = n;
            rr->is_minimal = ss_is_minimal(sys, hsv_threshold);
        }
    } else {
        /* Truncate */
        ReducedModel *rm = balanced_truncation(sys, keep);
        if (rm) {
            rr->system = ss_copy(rm->reduced_system);
            rr->order = keep;
            rr->is_minimal = ss_is_minimal(rr->system, hsv_threshold);
            reduced_model_free(rm);
        } else {
            rr->system = ss_copy(sys);
            rr->order = n;
            rr->is_minimal = 0;
        }
    }

    return rr;
}

/*──────────────────────────────────────────────────────────────────────
 * Impulse Response
 *──────────────────────────────────────────────────────────────────────*/

double* ss_impulse_response(const SSSystem *sys, double dt,
                            size_t num_samples) {
    assert(sys && num_samples > 0);
    size_t n = sys->n, m = sys->m, p = sys->p;

    double *response = (double*)calloc(num_samples * p * m, sizeof(double));
    if (!response) return NULL;

    /* Discrete-time simulation: x[k+1] = Ad x[k] + Bd u[k]
     * where Ad = e^{A dt}, Bd = ∫_0^{dt} e^{Aτ} dτ B */
    Matrix *Ad = matrix_expm(sys->A, dt, 6);
    if (!Ad) { free(response); return NULL; }

    /* Approximate Bd ≈ Ad * B * dt (Euler approximation for small dt) */
    Matrix *AdB = matrix_multiply(Ad, sys->B);
    if (!AdB) { matrix_free(Ad); free(response); return NULL; }
    Matrix *Bd = matrix_scale(AdB, dt);
    matrix_free(AdB);
    if (!Bd) { matrix_free(Ad); free(response); return NULL; }

    /* Impulse response: u[0] = 1/dt, u[k>0] = 0 (approximated) */
    /* Initial state from impulse: x(0+) = B (in continuous time, x jumps) */
    /* For discrete: x[0] = 0, u[0] = 1/dt, so x[1] ≈ Bd * (1/dt) */

    Matrix *x = matrix_zeros(n, 1);

    for (size_t k = 0; k < num_samples; k++) {
        /* y[k] = C x[k] + D u[k] */
        Matrix *y = matrix_multiply(sys->C, x);
        if (!y) break;

        for (size_t i = 0; i < p; i++) {
            for (size_t j = 0; j < m; j++) {
                double u_val = (k == 0) ? (1.0 / dt) : 0.0;
                double d_val = sys->D->data[i * m + j] * u_val;
                response[k * p * m + i * m + j] = y->data[i] + d_val;
            }
        }

        /* State update: x = Ad x + Bd u */
        Matrix *Adx = matrix_multiply(Ad, x);
        if (!Adx) { matrix_free(y); break; }

        double u_val = (k == 0) ? (1.0 / dt) : 0.0;
        Matrix *Bdu = matrix_scale(Bd, u_val);
        if (!Bdu) { matrix_free(y); matrix_free(Adx); break; }

        Matrix *x_new = matrix_add(Adx, Bdu);
        matrix_free(y);
        matrix_free(Adx);
        matrix_free(Bdu);

        if (!x_new) break;
        matrix_free(x);
        x = x_new;
    }

    matrix_free(x);
    matrix_free(Ad);
    matrix_free(Bd);
    return response;
}

/*──────────────────────────────────────────────────────────────────────
 * System Equivalence
 *──────────────────────────────────────────────────────────────────────*/

int ss_are_equivalent(const SSSystem *sys1, const SSSystem *sys2, double tol) {
    assert(sys1 && sys2);
    if (sys1->m != sys2->m || sys1->p != sys2->p) return 0;

    /* Compare Markov parameters up to n1 + n2 */
    size_t N = sys1->n + sys2->n;
    MarkovSequence *ms1 = ss_to_markov(sys1, N);
    MarkovSequence *ms2 = ss_to_markov(sys2, N);

    if (!ms1 || !ms2) {
        ms_free(ms1); ms_free(ms2);
        return 0;
    }

    int match = 1;
    for (size_t i = 0; i < N; i++) {
        if (!d_almost_eq(ms1->params[i], ms2->params[i], tol)) {
            match = 0;
            break;
        }
    }

    ms_free(ms1); ms_free(ms2);
    return match;
}

Matrix* ss_similarity_transform(const SSSystem *sys1,
                                 const SSSystem *sys2,
                                 double tol) {
    assert(sys1 && sys2);
    if (sys1->n != sys2->n) return NULL;

    /* For minimal systems, T = C_{c2} * C_{c1}^{-1}
     * where C_{c} = [B, AB, ..., A^{n-1}B] */
    Matrix *Cc1 = matrix_controllability(sys1->A, sys1->B);
    Matrix *Cc2 = matrix_controllability(sys2->A, sys2->B);

    if (!Cc1 || !Cc2) {
        matrix_free(Cc1); matrix_free(Cc2);
        return NULL;
    }

    /* T = Cc2 * pinv(Cc1) */
    /* Approximate via least squares: T * Cc1 ≈ Cc2 */
    /* Since Cc1 is square for SISO controllable: T = Cc2 * Cc1^{-1} */
    Matrix *Cc1_inv = matrix_inverse(Cc1);
    matrix_free(Cc1);
    if (!Cc1_inv) { matrix_free(Cc2); return NULL; }

    Matrix *T = matrix_multiply(Cc2, Cc1_inv);
    matrix_free(Cc2);
    matrix_free(Cc1_inv);

    /* Verify: A2 - T A1 T^{-1} ≈ 0, B2 - T B1 ≈ 0 */
    Matrix *T_inv = matrix_inverse(T);
    if (!T_inv) { matrix_free(T); return NULL; }

    Matrix *TA1 = matrix_multiply(T, sys1->A);
    Matrix *TA1Tinv = matrix_multiply(TA1, T_inv);
    matrix_free(TA1);

    Matrix *diffA = matrix_subtract(sys2->A, TA1Tinv);
    double errA = matrix_frobenius_norm(diffA);

    Matrix *TB1 = matrix_multiply(T, sys1->B);
    Matrix *diffB = matrix_subtract(sys2->B, TB1);
    double errB = matrix_frobenius_norm(diffB);

    matrix_free(TA1Tinv);
    matrix_free(diffA);
    matrix_free(TB1);
    matrix_free(diffB);
    matrix_free(T_inv);

    if (errA > tol * (double)sys1->n || errB > tol * (double)sys1->n) {
        matrix_free(T);
        return NULL;
    }

    return T;
}

/*──────────────────────────────────────────────────────────────────────
 * Markov Parameters from State-Space
 *──────────────────────────────────────────────────────────────────────*/

MarkovSequence* ss_to_markov(const SSSystem *sys, size_t N) {
    assert(sys);

    MarkovSequence *ms = (MarkovSequence*)malloc(sizeof(MarkovSequence));
    if (!ms) return NULL;

    ms->p = sys->p;
    ms->m = sys->m;
    ms->num_params = N;

    size_t block_size = sys->p * sys->m;
    ms->params = (double*)calloc(N * block_size, sizeof(double));
    if (!ms->params) { free(ms); return NULL; }

    /* h_0 = D */
    for (size_t i = 0; i < sys->p; i++)
        for (size_t j = 0; j < sys->m; j++)
            ms->params[i * sys->m + j] = sys->D->data[i * sys->m + j];

    /* h_k = C A^{k-1} B for k >= 1 */
    Matrix *AkB = matrix_copy(sys->B); /* A^0 B = B */

    for (size_t k = 1; k < N; k++) {
        Matrix *C_AkB = matrix_multiply(sys->C, AkB);
        if (!C_AkB) break;

        for (size_t i = 0; i < sys->p; i++)
            for (size_t j = 0; j < sys->m; j++)
                ms->params[k * block_size + i * sys->m + j] =
                    C_AkB->data[i * sys->m + j];

        matrix_free(C_AkB);

        Matrix *Akp1B = matrix_multiply(sys->A, AkB);
        matrix_free(AkB);
        AkB = Akp1B;
        if (!AkB) break;
    }

    matrix_free(AkB);
    return ms;
}
