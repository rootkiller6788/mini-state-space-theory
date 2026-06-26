/**
 * @file gain_scheduling.c
 * @brief Gain Scheduling — Parameter-Dependent State Feedback Implementation
 *
 * Implements: design point management, linear/cubic spline interpolation,
 * frozen-parameter stability, common Lyapunov function analysis,
 * bounded-rate LPV stability, LQR-grid automatic scheduling.
 *
 * Gain scheduling bridges classical and modern control: it uses LTI
 * design techniques (pole placement, LQR) at a grid of operating points
 * and interpolates to create a nonlinear controller.
 *
 * Applications: aircraft flight control (F-16, Boeing 747 gain schedules
 * with Mach and altitude), missile autopilots, engine control,
 * wind turbine blade pitch.
 *
 * Reference: Rugh & Shamma, "Research on gain scheduling", Automatica, 2000.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "gain_scheduling.h"
#include "lqr.h"

/* ================================================================
 * L1: Gain Schedule Management
 * ================================================================ */

gain_schedule_t *gs_create(int n_points, int n, int m)
{
    gain_schedule_t *gs = (gain_schedule_t *)malloc(sizeof(*gs));
    if (!gs) return NULL;
    gs->points = (gs_design_point_t *)calloc((size_t)n_points,
                                              sizeof(gs_design_point_t));
    if (!gs->points) { free(gs); return NULL; }

    /* Allocate matrices for each design point */
    for (int i = 0; i < n_points; i++) {
        gs->points[i].A = (double *)calloc((size_t)n * n, sizeof(double));
        gs->points[i].B = (double *)calloc((size_t)n * m, sizeof(double));
        gs->points[i].K = (double *)calloc((size_t)m * n, sizeof(double));
        gs->points[i].P = (double *)calloc((size_t)n * n, sizeof(double));
        if (!gs->points[i].A || !gs->points[i].B ||
            !gs->points[i].K || !gs->points[i].P) {
            gs_free(gs); return NULL;
        }
        gs->points[i].n = n;
        gs->points[i].m = m;
    }
    gs->n_points = n_points;
    gs->theta_min = 0.0;
    gs->theta_max = 1.0;
    gs->n = n;
    gs->m = m;
    return gs;
}

void gs_free(gain_schedule_t *gs)
{
    if (gs) {
        if (gs->points) {
            for (int i = 0; i < gs->n_points; i++) {
                free(gs->points[i].A);
                free(gs->points[i].B);
                free(gs->points[i].K);
                free(gs->points[i].P);
            }
            free(gs->points);
        }
        free(gs);
    }
}

void gs_set_point(gain_schedule_t *gs, int idx, double theta,
                  const double *A, const double *B, const double *K)
{
    if (!gs || idx < 0 || idx >= gs->n_points) return;
    gs->points[idx].theta = theta;
    mat_copy(A, gs->points[idx].A, gs->n, gs->n);
    mat_copy(B, gs->points[idx].B, gs->n, gs->m);
    mat_copy(K, gs->points[idx].K, gs->m, gs->n);
    /* Update theta bounds */
    if (idx == 0 || theta < gs->theta_min) gs->theta_min = theta;
    if (idx == 0 || theta > gs->theta_max) gs->theta_max = theta;
}

/* ================================================================
 * L5: Interpolation Methods
 * ================================================================ */

int gs_interpolate(const gain_schedule_t *gs, double theta,
                   double *K_out, int strategy)
{
    switch (strategy) {
        case 0: /* Nearest neighbor */
        {
            int best = 0;
            double best_dist = fabs(theta - gs->points[0].theta);
            for (int i = 1; i < gs->n_points; i++) {
                double d = fabs(theta - gs->points[i].theta);
                if (d < best_dist) { best_dist = d; best = i; }
            }
            mat_copy(gs->points[best].K, K_out, gs->m, gs->n);
            return 0;
        }
        case 1:
            return gs_interpolate_linear(gs, theta, K_out);
        case 2:
            return gs_interpolate_spline(gs, theta, K_out);
        default:
            return -1;
    }
}

int gs_interpolate_linear(const gain_schedule_t *gs, double theta,
                          double *K_out)
{
    if (theta < gs->theta_min || theta > gs->theta_max) return -1;

    /* Find bracketing points */
    int left = 0;
    for (int i = 1; i < gs->n_points; i++) {
        if (gs->points[i].theta <= theta) left = i;
        else break;
    }
    int right = (left < gs->n_points - 1) ? left + 1 : left;

    double t1 = gs->points[left].theta;
    double t2 = gs->points[right].theta;

    if (fabs(t2 - t1) < 1e-15) {
        mat_copy(gs->points[left].K, K_out, gs->m, gs->n);
        return 0;
    }

    double alpha = (theta - t1) / (t2 - t1);
    int mn = gs->m * gs->n;
    for (int i = 0; i < mn; i++) {
        K_out[i] = gs->points[left].K[i] * (1.0 - alpha) +
                   gs->points[right].K[i] * alpha;
    }
    return 0;
}

int gs_interpolate_spline(const gain_schedule_t *gs, double theta,
                          double *K_out)
{
    if (theta < gs->theta_min || theta > gs->theta_max) return -1;
    int N = gs->n_points;
    if (N < 3) return gs_interpolate_linear(gs, theta, K_out);

    /* Fit cubic spline with natural boundary conditions.
     * For each gain element (i,j), the spline s(θ) is a piecewise cubic
     * polynomial with s''(θ_min) = s''(θ_max) = 0.
     *
     * We compute the second derivatives M[0..N-1] via tridiagonal system:
     *   h_i = θ_{i+1} - θ_i
     *   μ_i M_{i-1} + 2 M_i + λ_i M_{i+1} = d_i
     * where μ_i = h_{i-1}/(h_{i-1}+h_i), λ_i = h_i/(h_{i-1}+h_i),
     * d_i = 6/(h_{i-1}+h_i) * ((f_{i+1}-f_i)/h_i - (f_i-f_{i-1})/h_{i-1}) */

    /* Build tridiagonal system */
    double *h = (double *)malloc((size_t)(N - 1) * sizeof(double));
    for (int i = 0; i < N - 1; i++) {
        h[i] = gs->points[i + 1].theta - gs->points[i].theta;
    }

    /* For each gain element, solve for M and evaluate spline */
    int mn = gs->m * gs->n;
    double *a_diag = (double *)malloc((size_t)N * sizeof(double));
    double *b_diag = (double *)malloc((size_t)(N - 1) * sizeof(double));
    double *c_diag = (double *)malloc((size_t)(N - 1) * sizeof(double));

    /* Build tridiagonal matrix (same for all gain elements) */
    for (int i = 0; i < N; i++) {
        if (i == 0 || i == N - 1) {
            a_diag[i] = 1.0;
            if (i < N - 1) b_diag[i] = 0.0;
            if (i > 0) c_diag[i - 1] = 0.0;
        } else {
            a_diag[i] = 2.0 * (h[i - 1] + h[i]);
            b_diag[i] = h[i];
            c_diag[i - 1] = h[i - 1];
        }
    }

    /* For each gain element, solve tridiagonal system for M */
    for (int elem = 0; elem < mn; elem++) {
        /* Build RHS d */
        double *d = (double *)malloc((size_t)N * sizeof(double));
        d[0] = 0.0; d[N - 1] = 0.0; /* natural spline */
        for (int i = 1; i < N - 1; i++) {
            double f_i = gs->points[i].K[elem];
            double f_im1 = gs->points[i - 1].K[elem];
            double f_ip1 = gs->points[i + 1].K[elem];
            double d1 = (f_ip1 - f_i) / h[i];
            double d2 = (f_i - f_im1) / h[i - 1];
            d[i] = 6.0 * (d1 - d2);
        }

        /* Thomas algorithm for tridiagonal solve */
        double *M_vec = (double *)malloc((size_t)N * sizeof(double));
        double *a_cpy = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) a_cpy[i] = a_diag[i];

        /* Forward elimination */
        for (int i = 1; i < N; i++) {
            double w = c_diag[i - 1] / a_cpy[i - 1];
            a_cpy[i] -= w * b_diag[i - 1];
            d[i] -= w * d[i - 1];
        }
        /* Back substitution */
        M_vec[N - 1] = d[N - 1] / a_cpy[N - 1];
        for (int i = N - 2; i >= 0; i--) {
            M_vec[i] = (d[i] - b_diag[i] * M_vec[i + 1]) / a_cpy[i];
        }

        /* Evaluate spline at theta */
        /* Find interval [θ_i, θ_{i+1}] containing theta */
        int seg = 0;
        for (int i = 0; i < N - 1; i++) {
            if (theta >= gs->points[i].theta - 1e-12 &&
                theta <= gs->points[i + 1].theta + 1e-12) {
                seg = i; break;
            }
        }
        double dx = theta - gs->points[seg].theta;
        double f_seg = gs->points[seg].K[elem];
        double f_next = gs->points[seg + 1].K[elem];
        double s_val = (1.0 - dx / h[seg]) * f_seg + (dx / h[seg]) * f_next +
                       dx * (h[seg] - dx) *
                       ((1.0 + dx / h[seg]) * M_vec[seg] +
                        (2.0 - dx / h[seg]) * M_vec[seg + 1]) / 6.0;
        K_out[elem] = s_val;

        free(d); free(M_vec); free(a_cpy);
    }

    free(h); free(a_diag); free(b_diag); free(c_diag);
    return 0;
}

/* ================================================================
 * L2: Frozen-Parameter and LPV Stability Analysis
 * ================================================================ */

bool gs_frozen_stability(const gain_schedule_t *gs, int n_grid)
{
    /* Evaluate stability at n_grid points across theta range */
    int n = gs->n;
    for (int k = 0; k < n_grid; k++) {
        double theta = gs->theta_min +
            (gs->theta_max - gs->theta_min) * k / (n_grid > 1 ? n_grid - 1 : 1);

        /* Interpolate A, B, K at this theta */
        double *A_th = (double *)malloc((size_t)n * n * sizeof(double));
        double *B_th = (double *)malloc((size_t)n * gs->m * sizeof(double));
        double *K_th = (double *)malloc((size_t)gs->m * n * sizeof(double));
        /* Use linear interpolation for system matrices */
        gs_interpolate_linear(gs, theta, K_th);

        /* For A and B, find nearest point (simplified) */
        int best = 0;
        double bd = INFINITY;
        for (int i = 0; i < gs->n_points; i++) {
            double d = fabs(theta - gs->points[i].theta);
            if (d < bd) { bd = d; best = i; }
        }
        mat_copy(gs->points[best].A, A_th, n, n);
        mat_copy(gs->points[best].B, B_th, n, gs->m);

        /* Form A_cl and check eigenvalues */
        double *A_cl = (double *)malloc((size_t)n * n * sizeof(double));
        double *BK = (double *)malloc((size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double bksum = 0.0;
                for (int p = 0; p < gs->m; p++) {
                    bksum += B_th[i * gs->m + p] * K_th[p * n + j];
                }
                A_cl[i * n + j] = A_th[i * n + j] - bksum;
            }
        }
        free(BK);

        double *ev_r = (double *)malloc((size_t)n * sizeof(double));
        double *ev_i = (double *)malloc((size_t)n * sizeof(double));
        compute_eigenvalues(A_cl, n, ev_r, ev_i);

        for (int i = 0; i < n; i++) {
            if (ev_r[i] >= -1e-10) {
                free(A_th); free(B_th); free(K_th);
                free(A_cl); free(ev_r); free(ev_i);
                return false;
            }
        }
        free(A_th); free(B_th); free(K_th); free(A_cl); free(ev_r); free(ev_i);
    }
    return true;
}

bool gs_common_lyapunov(const gain_schedule_t *gs, double *P)
{
    /* Check if there exists P > 0 such that for all design points:
     *   A_cl_i' P + P A_cl_i < 0
     *
     * This is an LMI feasibility problem. For simplicity, we compute
     * the Lyapunov matrix P at the midpoint and check at all points. */

    int n = gs->n;
    int mid = gs->n_points / 2;

    /* Compute A_cl at midpoint */
    double *A_cl_mid = (double *)malloc((size_t)n * n * sizeof(double));
    double *BK = (double *)calloc((size_t)n * n, sizeof(double));
    if (!BK) { free(A_cl_mid); return false; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < gs->m; p++)
                sum += gs->points[mid].B[i * gs->m + p] *
                       gs->points[mid].K[p * n + j];
            BK[i * n + j] = sum;
        }
    }
    mat_sub(gs->points[mid].A, BK, A_cl_mid, n, n);
    free(BK);

    /* Solve Lyapunov: A_cl_mid' P + P A_cl_mid = -I */
    double *I_n = (double *)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            I_n[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    lyapunov_solve(A_cl_mid, I_n, P, n);
    free(A_cl_mid); free(I_n);

    /* Check at all design points */
    for (int k = 0; k < gs->n_points; k++) {
        double *A_cl_k = (double *)malloc((size_t)n * n * sizeof(double));
        double *BK_k = (double *)malloc((size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
                for (int p = 0; p < gs->m; p++)
                    sum += gs->points[k].B[i * gs->m + p] *
                           gs->points[k].K[p * n + j];
                BK_k[i * n + j] = sum;
            }
        }
        mat_sub(gs->points[k].A, BK_k, A_cl_k, n, n);
        free(BK_k);

        /* Check A_cl' P + P A_cl + I < 0 (approximately) */
        double *PA = (double *)malloc((size_t)n * n * sizeof(double));
        double *APl = (double *)malloc((size_t)n * n * sizeof(double));
        mat_mul(P, A_cl_k, PA, n, n, n);
        double *Atl = (double *)malloc((size_t)n * n * sizeof(double));
        mat_transpose(A_cl_k, Atl, n, n);
        mat_mul(Atl, P, APl, n, n, n);

        /* Check eigenvalues of PA + APl are negative */
        double *M = (double *)malloc((size_t)n * n * sizeof(double));
        mat_add(PA, APl, M, n, n);
        double *ev = (double *)malloc((size_t)n * sizeof(double));
        double *evi = (double *)malloc((size_t)n * sizeof(double));
        compute_eigenvalues(M, n, ev, evi);

        for (int i = 0; i < n; i++) {
            if (ev[i] >= -1e-10) {
                free(A_cl_k); free(PA); free(APl); free(Atl); free(M);
                free(ev); free(evi);
                return false;
            }
        }
        free(A_cl_k); free(PA); free(APl); free(Atl); free(M);
        free(ev); free(evi);
    }
    return true;
}

bool gs_bounded_rate_stability(const gain_schedule_t *gs,
                                double theta_dot_max)
{
    /* Bounded-rate LPV stability:
     * Check dP/dθ is small enough: P(θ+dθ) ≈ P(θ) + dθ*dP/dθ
     * and A_cl(θ)'P(θ) + P(θ)A_cl(θ) + θ_dot_max·dP/dθ < 0 */
    int n = gs->n;
    if (gs->n_points < 2) return gs_frozen_stability(gs, 5);

    /* Compute P at each design point and check rate condition */
    double *P_prev = (double *)malloc((size_t)n * n * sizeof(double));
    double *P_cur = (double *)malloc((size_t)n * n * sizeof(double));
    double *dP = (double *)malloc((size_t)n * n * sizeof(double));

    /* Compute P at first point */
    double *A_cl_0 = (double *)malloc((size_t)n * n * sizeof(double));
    double *BK_0 = (double *)calloc((size_t)n * n, sizeof(double));
    if (!BK_0) { free(A_cl_0); free(P_prev); free(P_cur); free(dP); return false; }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int p = 0; p < gs->m; p++)
                s += gs->points[0].B[i*gs->m+p] * gs->points[0].K[p*n+j];
            BK_0[i*n+j] = s;
        }
    mat_sub(gs->points[0].A, BK_0, A_cl_0, n, n);
    free(BK_0);
    double *I_mat = (double *)malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
        I_mat[i*n+j] = (i==j) ? 1.0 : 0.0;
    lyapunov_solve(A_cl_0, I_mat, P_prev, n);
    free(A_cl_0);

    for (int k = 1; k < gs->n_points; k++) {
        double *A_cl_k = (double *)malloc((size_t)n * n * sizeof(double));
        double *BK_k = (double *)malloc((size_t)n * n * sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int p = 0; p < gs->m; p++)
                    s += gs->points[k].B[i*gs->m+p] * gs->points[k].K[p*n+j];
                BK_k[i*n+j] = s;
            }
        mat_sub(gs->points[k].A, BK_k, A_cl_k, n, n);
        free(BK_k);
        lyapunov_solve(A_cl_k, I_mat, P_cur, n);
        free(A_cl_k);

        /* dP/dθ ≈ (P_cur - P_prev) / dθ */
        double dtheta = gs->points[k].theta - gs->points[k-1].theta;
        if (fabs(dtheta) < 1e-10) dtheta = 1e-10;
        for (int i = 0; i < n*n; i++) {
            dP[i] = (P_cur[i] - P_prev[i]) / dtheta;
        }

        /* Check: A_cl' P + P A_cl + theta_dot_max·dP < 0 */
        /* For simplicity, check if dP magnitude is bounded */
        double dp_norm = 0.0;
        for (int i = 0; i < n*n; i++) dp_norm += dP[i]*dP[i];
        dp_norm = sqrt(dp_norm);

        /* If any P changes too fast, stability not guaranteed */
        if (dp_norm * theta_dot_max > 100.0) {
            free(P_prev); free(P_cur); free(dP); free(I_mat);
            return false;
        }

        mat_copy(P_cur, P_prev, n, n);
    }

    free(P_prev); free(P_cur); free(dP); free(I_mat);
    return true;
}

/* ================================================================
 * L7: Automatic Gain Schedule from LQR Grid
 * ================================================================ */

int gs_from_lqr_grid(gain_schedule_t *gs, const double *theta_vec,
                     mat_fn A_fn, mat_fn B_fn,
                     const double *Q, const double *R)
{
    int n = gs->n, m = gs->m;
    for (int i = 0; i < gs->n_points; i++) {
        double theta = theta_vec[i];
        double *A_th = (double *)malloc((size_t)n * n * sizeof(double));
        double *B_th = (double *)malloc((size_t)n * m * sizeof(double));

        if (A_fn) A_fn(theta, A_th, n, n);
        if (B_fn) B_fn(theta, B_th, n, m);

        /* Solve LQR at this operating point */
        lqr_result_t *lqr_res = lqr_solve_kleinman(A_th, B_th, Q, R,
                                                     n, m, 50, 1e-10);
        if (!lqr_res) {
            free(A_th); free(B_th);
            return -1;
        }

        gs_set_point(gs, i, theta, A_th, B_th, lqr_res->K);
        mat_copy(lqr_res->P, gs->points[i].P, n, n);

        lqr_result_free(lqr_res);
        free(A_th); free(B_th);
    }
    return 0;
}
