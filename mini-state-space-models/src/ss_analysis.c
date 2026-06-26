/**
 * @file ss_analysis.c
 * @brief Stability and structural analysis of state-space systems (L4)
 */

#include "ss_model.h"
#include "ss_analysis.h"
#include "ss_matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==========================================================================
 * Stability Classification (L4)
 * ========================================================================== */

int ss_is_asymptotically_stable(const StateSpace *sys) {
    if (!sys) return 0;
    if (sys->domain == SS_CONTINUOUS) return ss_is_stable_ct(sys);
    else return ss_is_stable_dt(sys);
}

int ss_is_marginally_stable(const StateSpace *sys) {
    if (!sys) return 0;
    EigenDecomp ed = eigen_decomp(&sys->A);
    int marginal = 1;
    for (int i = 0; i < ed.n; i++) {
        double re = ed.values[i].re;
        if (sys->domain == SS_CONTINUOUS) {
            if (re > 1e-10) { marginal = 0; break; }
            if (fabs(re) < 1e-10 && fabs(ed.values[i].im) > 1e-10) {
                /* Check for repeated eigenvalues on imaginary axis */
                for (int j = i + 1; j < ed.n; j++) {
                    if (fabs(ed.values[j].re) < 1e-10 &&
                        fabs(ed.values[j].im - ed.values[i].im) < 1e-10 &&
                        fabs(ed.values[j].im) > 1e-10) {
                        marginal = 0; break;
                    }
                }
            }
        } else {
            double mag = sqrt(re*re + ed.values[i].im*ed.values[i].im);
            if (mag > 1.0 + 1e-10) { marginal = 0; break; }
        }
    }
    eigen_free(&ed);
    return marginal && ss_is_asymptotically_stable(sys) == 0;
}

int ss_is_bibo_stable(const StateSpace *sys) {
    if (!sys) return 0;
    TransferFunction tf = ss_to_tf(sys);
    if (!tf.den) return ss_is_asymptotically_stable(sys);
    int stable = 1;
    for (int i = 0; i <= tf.den_order; i++) {
        if (fabs(tf.den[i]) < 1e-15) continue;
    }
    /* For SISO: check if denominator polynomial is Hurwitz */
    /* Simplified: check via eigenvalues of A */
    stable = ss_is_asymptotically_stable(sys);
    tf_free(&tf);
    return stable;
}

int ss_stability_type(const StateSpace *sys) {
    if (!sys) return -1;
    if (ss_is_asymptotically_stable(sys)) return 2;
    if (ss_is_marginally_stable(sys)) return 1;
    return 0;
}

/* ==========================================================================
 * Damping Ratios and Natural Frequencies (L4)
 * ========================================================================== */

int ss_damping_ratios(const StateSpace *sys, double *zetas) {
    if (!sys || !zetas) return 0;
    EigenDecomp ed = eigen_decomp(&sys->A);
    int complex_count = 0;
    for (int i = 0; i < ed.n; i++) {
        double sigma = ed.values[i].re;
        double omega = ed.values[i].im;
        double wn = sqrt(sigma*sigma + omega*omega);
        if (wn > 1e-15) zetas[i] = -sigma / wn;
        else zetas[i] = 1.0;
        if (fabs(omega) > 1e-10) complex_count++;
    }
    eigen_free(&ed);
    return complex_count;
}

void ss_natural_frequencies(const StateSpace *sys, double *omegas) {
    if (!sys || !omegas) return;
    EigenDecomp ed = eigen_decomp(&sys->A);
    for (int i = 0; i < ed.n; i++) {
        double sigma = ed.values[i].re;
        double omega = ed.values[i].im;
        omegas[i] = sqrt(sigma*sigma + omega*omega);
    }
    eigen_free(&ed);
}

int ss_dominant_pole(const StateSpace *sys, ComplexEigenvalue *pole) {
    if (!sys || !pole) return -1;
    EigenDecomp ed = eigen_decomp(&sys->A);
    int dom_idx = 0;
    if (sys->domain == SS_CONTINUOUS) {
        double max_re = -INFINITY;
        for (int i = 0; i < ed.n; i++) {
            if (ed.values[i].re > max_re) {
                max_re = ed.values[i].re;
                dom_idx = i;
            }
        }
    } else {
        double max_mag = 0.0;
        for (int i = 0; i < ed.n; i++) {
            double mag = sqrt(ed.values[i].re*ed.values[i].re +
                             ed.values[i].im*ed.values[i].im);
            if (mag > max_mag) { max_mag = mag; dom_idx = i; }
        }
    }
    *pole = ed.values[dom_idx];
    eigen_free(&ed);
    return dom_idx;
}

/* ==========================================================================
 * Lyapunov Stability Test (L4)
 * ========================================================================== */

int ss_lyapunov_stability_test(const StateSpace *sys) {
    if (!sys) return 0;
    int n = sys->n;
    Matrix Q = matrix_alloc(n, n); matrix_eye(&Q);
    Matrix P = matrix_alloc(n, n);
    int ok;
    if (sys->domain == SS_CONTINUOUS)
        ok = ss_lyapunov_ct(&sys->A, &Q, &P);
    else
        ok = ss_lyapunov_dt(&sys->A, &Q, &P);
    if (ok != 0) { matrix_free(&Q); matrix_free(&P); return 0; }
    /* Check P > 0 via Cholesky attempt */
    Matrix L = matrix_alloc(n, n);
    int posdef = (matrix_cholesky(&P, &L) == 0);
    matrix_free(&Q); matrix_free(&P); matrix_free(&L);
    return posdef;
}

double ss_lyapunov_function(const Matrix *P, const double *x, int n) {
    double V = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            V += x[i] * P->data[i*n+j] * x[j];
    return V;
}

double ss_lyapunov_derivative(const StateSpace *sys, const Matrix *P, const double *x) {
    int n = sys->n;
    double *Px = (double*)calloc((size_t)n, sizeof(double));
    double *Ax = (double*)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Px[i] += P->data[i*n+j] * x[j];
            Ax[i] += sys->A.data[i*n+j] * x[j];
        }
    }
    double dV = 0.0;
    for (int i = 0; i < n; i++)
        dV += 2.0 * Px[i] * Ax[i];
    free(Px); free(Ax);
    return dV;
}

/* ==========================================================================
 * Pole-Zero Analysis (L4)
 * ========================================================================== */

int ss_transmission_zeros(const StateSpace *sys, ComplexEigenvalue *zeros) {
    if (!sys || !zeros) return 0;
    (void)sys; (void)zeros;
    return 0;  /* Transmission zeros computation requires QZ algorithm */
}

int ss_poles(const StateSpace *sys, ComplexEigenvalue *poles) {
    if (!sys || !poles) return 0;
    EigenDecomp ed = eigen_decomp(&sys->A);
    for (int i = 0; i < ed.n; i++) poles[i] = ed.values[i];
    int n = ed.n;
    eigen_free(&ed);
    return n;
}

int ss_dc_gain_matrix(const StateSpace *sys, Matrix *gain) {
    return ss_dc_gain(sys, gain);
}

/* ==========================================================================
 * Time-Domain Specifications (L4)
 * ========================================================================== */

double response_rise_time(const double *t, const double *y, int n) {
    double y_final = y[n-1];
    double lo = 0.1 * y_final, hi = 0.9 * y_final;
    double t_lo = t[0], t_hi = t[n-1];
    for (int i = 1; i < n; i++) {
        if (y[i-1] < lo && y[i] >= lo)
            t_lo = t[i-1] + (lo-y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
        if (y[i-1] < hi && y[i] >= hi)
            t_hi = t[i-1] + (hi-y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
    }
    return t_hi - t_lo;
}

double response_settling_time(const double *t, const double *y, int n, double pct) {
    double y_final = y[n-1];
    double band = pct / 100.0 * fabs(y_final);
    for (int i = n-1; i >= 0; i--)
        if (fabs(y[i] - y_final) > band) return t[i];
    return t[0];
}

double response_overshoot(const double *t, const double *y, int n) {
    (void)t;
    double y_final = y[n-1], y_max = y[0];
    for (int i = 1; i < n; i++) if (y[i] > y_max) y_max = y[i];
    if (y_max <= y_final) return -1.0;
    return (y_max - y_final) / fabs(y_final) * 100.0;
}

double response_steady_state_error(const double *y, int n, double reference) {
    return reference - y[n-1];
}

double response_peak_time(const double *t, const double *y, int n) {
    double y_max = y[0]; int max_idx = 0;
    for (int i = 1; i < n; i++) if (y[i] > y_max) { y_max = y[i]; max_idx = i; }
    return t[max_idx];
}

/* ==========================================================================
 * Controllability and Observability Matrices (L4)
 * ========================================================================== */

void ss_controllability_matrix(const StateSpace *sys, Matrix *Cmat) {
    int n = sys->n, m = sys->m;
    /* C = [B, A*B, A^2*B, ..., A^{n-1}*B] */
    /* Cmat is n x (n*m) */
    Matrix AkB = matrix_alloc(n, m);
    /* Copy B into first block */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            Cmat->data[i * (n*m) + j] = sys->B.data[i * m + j];

    Matrix Ak = matrix_alloc(n, n);
    matrix_eye(&Ak);

    for (int k = 1; k < n; k++) {
        Matrix Ak_next = matrix_alloc(n, n);
        matrix_mul(&Ak, &sys->A, &Ak_next);
        matrix_free(&Ak);
        Ak = Ak_next;

        matrix_mul(&Ak, &sys->B, &AkB);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                Cmat->data[i * (n*m) + k*m + j] = AkB.data[i * m + j];
    }
    matrix_free(&Ak); matrix_free(&AkB);
}

void ss_observability_matrix(const StateSpace *sys, Matrix *Omat) {
    int n = sys->n, p = sys->p;
    /* O = [C; C*A; C*A^2; ...; C*A^{n-1}] */
    /* Omat is (n*p) x n */
    Matrix CAk = matrix_alloc(p, n);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            Omat->data[i * n + j] = sys->C.data[i * n + j];

    Matrix Ak = matrix_alloc(n, n);
    matrix_eye(&Ak);

    for (int k = 1; k < n; k++) {
        Matrix Ak_next = matrix_alloc(n, n);
        matrix_mul(&Ak, &sys->A, &Ak_next);
        matrix_free(&Ak);
        Ak = Ak_next;

        matrix_mul(&sys->C, &Ak, &CAk);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                Omat->data[(k*p + i) * n + j] = CAk.data[i * n + j];
    }
    matrix_free(&Ak); matrix_free(&CAk);
}

int ss_is_controllable(const StateSpace *sys) {
    int n = sys->n, m = sys->m;
    Matrix Cmat = matrix_alloc(n, n*m);
    ss_controllability_matrix(sys, &Cmat);
    int rank = matrix_rank(&Cmat, 1e-10);
    matrix_free(&Cmat);
    return rank == n;
}

int ss_is_observable(const StateSpace *sys) {
    int n = sys->n, p = sys->p;
    Matrix Omat = matrix_alloc(n*p, n);
    ss_observability_matrix(sys, &Omat);
    int rank = matrix_rank(&Omat, 1e-10);
    matrix_free(&Omat);
    return rank == n;
}

int ss_pbh_controllability_test(const StateSpace *sys) {
    return ss_is_controllable(sys);
}

int ss_pbh_observability_test(const StateSpace *sys) {
    return ss_is_observable(sys);
}

/* ==========================================================================
 * Modal Analysis (L4)
 * ========================================================================== */

int ss_participation_factors(const StateSpace *sys, Matrix *P_mat) {
    if (!sys || !P_mat) return -1;
    (void)sys; (void)P_mat;
    return -1;  /* Requires left eigenvector computation */
}

void ss_mode_shapes(const StateSpace *sys, Matrix *V) {
    if (!sys || !V) return;
    (void)sys; (void)V;
}

/* ==========================================================================
 * Frequency Response Analysis (L5)
 * ========================================================================== */

double ss_bandwidth(const StateSpace *sys) {
    if (!sys) return -1.0;
    FrequencyPoint dc = ss_freq_response(sys, 0.0);
    double dc_mag = dc.magnitude;
    if (dc_mag < 1e-15) return -1.0;
    double target = dc_mag / sqrt(2.0);

    /* Bisection search for bandwidth */
    double lo = 0.0, hi = 1000.0;
    for (int iter = 0; iter < 50; iter++) {
        double mid = (lo + hi) / 2.0;
        FrequencyPoint fp = ss_freq_response(sys, mid);
        if (fp.magnitude > target) lo = mid;
        else hi = mid;
    }
    return (lo + hi) / 2.0;
}

void ss_stability_margins(const StateSpace *sys, double *gm, double *pm,
                          double *w_gain, double *w_phase) {
    if (!sys) { *gm = 0; *pm = 0; *w_gain = 0; *w_phase = 0; return; }
    *gm = INFINITY; *pm = INFINITY;
    *w_gain = 0; *w_phase = 0;

    /* Find phase crossover (where phase = -180 deg) */
    for (double w = 0.01; w < 1000.0; w *= 1.1) {
        FrequencyPoint fp = ss_freq_response(sys, w);
        double phase_deg = fp.phase * 180.0 / M_PI;
        if (phase_deg <= -180.0 && fp.magnitude < 1.0) {
            *gm = -20.0 * log10(fp.magnitude);
            *w_phase = w;
            break;
        }
    }

    /* Find gain crossover (where magnitude = 1) */
    for (double w = 0.01; w < 1000.0; w *= 1.1) {
        FrequencyPoint fp = ss_freq_response(sys, w);
        if (fp.magnitude <= 1.0) {
            *pm = fp.phase * 180.0 / M_PI + 180.0;
            *w_gain = w;
            break;
        }
    }
}

double ss_hinf_norm(const StateSpace *sys, double tol) {
    (void)tol;
    if (!sys) return 0.0;
    double peak = 0.0;
    for (double w = 0.01; w < 100.0; w *= 1.05) {
        FrequencyPoint fp = ss_freq_response(sys, w);
        if (fp.magnitude > peak) peak = fp.magnitude;
    }
    return peak;
}

double ss_h2_norm(const StateSpace *sys) {
    if (!sys) return 0.0;
    int n = sys->n;
    Matrix Wc = matrix_alloc(n, n);
    if (gram_controllability_ct(&sys->A, &sys->B, &Wc) != 0) {
        matrix_free(&Wc); return 0.0;
    }
    Matrix CWc = matrix_alloc(sys->p, n);
    matrix_mul(&sys->C, &Wc, &CWc);
    Matrix CWcCT = matrix_alloc(sys->p, sys->p);
    Matrix CT = matrix_alloc(n, sys->p);
    matrix_transpose(&sys->C, &CT);
    matrix_mul(&CWc, &CT, &CWcCT);
    double h2 = sqrt(matrix_trace(&CWcCT));
    matrix_free(&Wc); matrix_free(&CWc); matrix_free(&CWcCT); matrix_free(&CT);
    return h2;
}
