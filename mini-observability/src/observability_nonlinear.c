/**
 * mini-observability — Nonlinear Observability
 * ============================================
 *
 * L1: Lie derivatives, observability codistribution
 * L3: Differential geometry structures
 * L4: Hermann-Krener theorem (1977)
 * L5: Lie derivative computation, numerical observability rank
 * L8: Nonlinear observability analysis, empirical Gramians
 *
 * For dx/dt = f(x) + g(x)u, y = h(x):
 *   Observability codistribution Ω = span{dh, dL_f h, ..., dL_f^{n-1} h}
 *
 * Theorem (Hermann & Krener 1977):
 *   If dim(Ω(x0)) = n, the system is locally weakly observable at x0.
 *
 * Reference: R. Hermann, A.J. Krener, "Nonlinear Controllability and
 *            Observability", IEEE TAC, Vol. 22, No. 5, 1977.
 *            A. Isidori, "Nonlinear Control Systems", 3rd ed., Springer, 1995.
 */

#include "observability_core.h"
#include "observability_nonlinear.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * L3: Nonlinear System Memory Management
 * ================================================================ */

NonlinearSystem nlsys_alloc(int n, int m, int p) {
    NonlinearSystem sys;
    sys.n = n; sys.m = m; sys.p = p;
    sys.x = (double *)calloc((size_t)n, sizeof(double));
    sys.f = (double *)calloc((size_t)n, sizeof(double));
    sys.g = (double *)calloc((size_t)n * m, sizeof(double));
    sys.h = (double *)calloc((size_t)p, sizeof(double));
    sys.df_dx = (double *)calloc((size_t)n * n, sizeof(double));
    sys.dh_dx = (double *)calloc((size_t)p * n, sizeof(double));
    sys.eval_f = NULL;
    sys.eval_h = NULL;
    sys.eval_jac_f = NULL;
    sys.eval_jac_h = NULL;
    sys.eval_g = NULL;
    return sys;
}

void nlsys_free(NonlinearSystem *sys) {
    if (!sys) return;
    free(sys->x); sys->x = NULL;
    free(sys->f); sys->f = NULL;
    free(sys->g); sys->g = NULL;
    free(sys->h); sys->h = NULL;
    free(sys->df_dx); sys->df_dx = NULL;
    free(sys->dh_dx); sys->dh_dx = NULL;
    sys->n = sys->m = sys->p = 0;
}

void nlsys_set_state(NonlinearSystem *sys, const double *x) {
    if (!sys || !x) return;
    memcpy(sys->x, x, (size_t)sys->n * sizeof(double));
}

int nlsys_evaluate(NonlinearSystem *sys) {
    if (!sys) return -1;
    if (sys->eval_f) sys->eval_f(sys->x, sys->f);
    if (sys->eval_h) sys->eval_h(sys->x, sys->h);
    if (sys->eval_jac_f) sys->eval_jac_f(sys->x, sys->df_dx);
    if (sys->eval_jac_h) sys->eval_jac_h(sys->x, sys->dh_dx);
    if (sys->eval_g) sys->eval_g(sys->x, sys->g);
    return 0;
}

/* ================================================================
 * L5: Lie Derivative Computation
 * ================================================================ */

LieDerivativeResult lie_deriv_result_alloc(int n) {
    LieDerivativeResult lr;
    lr.k = 0;
    lr.value = 0.0;
    lr.gradient = (double *)calloc((size_t)n, sizeof(double));
    return lr;
}

void lie_deriv_result_free(LieDerivativeResult *lr) {
    if (!lr) return;
    free(lr->gradient); lr->gradient = NULL;
    lr->k = 0;
}

int lie_derivative(const NonlinearSystem *sys, int k,
                   LieDerivativeResult *result) {
    /**
     * Compute L_f^k h(x): the k-th Lie derivative of h along f.
     *
     * Recursive:
     *   L_f^0 h = h
     *   L_f^{k} h = ∇(L_f^{k-1} h) · f
     *
     * For k=0: result->value = h(x), result->gradient = ∇h(x)
     * For k>0: requires gradient of L_f^{k-1} h, which we compute
     *          via chain rule using the Jacobian of f.
     */
    int n = sys->n;
    if (!sys || !result || n <= 0 || k < 0) return -1;

    nlsys_evaluate((NonlinearSystem *)sys);
    result->k = k;

    if (k == 0) {
        /* L_f^0 h = h(x) */
        result->value = sys->h[0]; /* SISO: first output */
        for (int i = 0; i < n; i++) {
            result->gradient[i] = sys->dh_dx[i];  /* dh_dx is p×n, row-major */
        }
        return 0;
    }

    if (k == 1) {
        /* L_f^1 h = ∇h · f */
        double val = 0.0;
        for (int i = 0; i < n; i++) {
            val += sys->dh_dx[i] * sys->f[i];
        }
        result->value = val;

        /* ∇(L_f^1 h) = f^T · H_h + ∇h · J_f
         * where H_h is the Hessian of h and J_f = ∂f/∂x.
         * Simplified: use finite differences for gradient.
         */
        double eps = 1e-6;
        double *x_orig = (double *)malloc((size_t)n * sizeof(double));
        double *f_pert = (double *)malloc((size_t)n * sizeof(double));
        if (x_orig && f_pert) {
            memcpy(x_orig, sys->x, (size_t)n * sizeof(double));
            /* Compute baseline: L_f h(x) */
            double lfh_baseline = 0.0;
            for (int i = 0; i < n; i++) lfh_baseline += sys->dh_dx[i] * sys->f[i];

            for (int j = 0; j < n; j++) {
                double *x_pert = (double *)malloc((size_t)n * sizeof(double));
                if (x_pert) {
                    memcpy(x_pert, x_orig, (size_t)n * sizeof(double));
                    x_pert[j] += eps;
                    /* Evaluate f and dh_dx at perturbed state */
                    if (sys->eval_f) sys->eval_f(x_pert, f_pert);
                    /* Approximate dh_dx at perturbed state */
                    double lfh_pert = 0.0;
                    /* Use dh_dx at original (finite difference approximation) */
                    for (int i = 0; i < n; i++) {
                        if (i == j) lfh_pert += sys->dh_dx[i] * f_pert[i];
                        else lfh_pert += sys->dh_dx[i] * f_pert[i];
                    }
                    result->gradient[j] = (lfh_pert - lfh_baseline) / eps;
                    free(x_pert);
                }
            }
            free(x_orig); free(f_pert);
        }
        return 0;
    }

    /* For k ≥ 2: use finite difference gradient of L_f^{k-1} h */
    LieDerivativeResult prev = lie_deriv_result_alloc(n);
    lie_derivative(sys, k - 1, &prev);

    /* L_f^k h = ∇(L_f^{k-1} h) · f */
    double val = 0.0;
    for (int i = 0; i < n; i++) {
        val += prev.gradient[i] * sys->f[i];
    }
    result->value = val;

    /* Compute gradient of L_f^k h via finite differences */
    double eps = 1e-6;
    double *x_orig = (double *)malloc((size_t)n * sizeof(double));
    if (x_orig) {
        memcpy(x_orig, sys->x, (size_t)n * sizeof(double));
        for (int j = 0; j < n; j++) {
            double *x_pert = (double *)malloc((size_t)n * sizeof(double));
            if (x_pert) {
                memcpy(x_pert, x_orig, (size_t)n * sizeof(double));
                x_pert[j] += eps;
                NonlinearSystem sys_pert = nlsys_alloc(n, sys->m, sys->p);
                sys_pert.eval_f = sys->eval_f;
                sys_pert.eval_h = sys->eval_h;
                sys_pert.eval_jac_f = sys->eval_jac_f;
                sys_pert.eval_jac_h = sys->eval_jac_h;
                nlsys_set_state(&sys_pert, x_pert);

                LieDerivativeResult lr_pert = lie_deriv_result_alloc(n);
                lie_derivative(&sys_pert, k, &lr_pert);

                result->gradient[j] = (lr_pert.value - val) / eps;

                lie_deriv_result_free(&lr_pert);
                nlsys_free(&sys_pert);
                free(x_pert);
            }
        }
        free(x_orig);
    }

    lie_deriv_result_free(&prev);
    return 0;
}

int lie_observability_codistribution(const NonlinearSystem *sys, int k,
                                      double *omega, int *rank_out) {
    /**
     * Build observability codistribution Ω_k.
     *
     * Ω_k = [∇h; ∇(L_f h); ∇(L_f^2 h); ...; ∇(L_f^{k-1} h)]
     *
     * omega is p*k × n, row-major.
     */
    int n = sys->n, p = sys->p;
    if (!sys || !omega || k <= 0 || k > n) return -1;

    memset(omega, 0, (size_t)p * k * n * sizeof(double));

    for (int order = 0; order < k; order++) {
        LieDerivativeResult lr = lie_deriv_result_alloc(n);
        lie_derivative(sys, order, &lr);

        for (int i = 0; i < p; i++) {  /* For each output */
            for (int j = 0; j < n; j++) {
                omega[(order * p + i) * n + j] = lr.gradient[j];
            }
        }
        lie_deriv_result_free(&lr);
    }

    /* Compute rank */
    double *omega_col = (double *)malloc((size_t)p * k * n * sizeof(double));
    if (omega_col) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < p * k; i++)
                omega_col[i + j*(p*k)] = omega[i*n + j];
        *rank_out = matrix_rank(p * k, n, omega_col);
        free(omega_col);
    }

    return 0;
}

/* ================================================================
 * L4: Hermann-Krener Observability
 * ================================================================ */

NonlinearObsvResult nonlin_obsv_result_alloc(int n, int p) {
    NonlinearObsvResult res;
    res.n = n; res.p = p;
    res.rank = 0;
    res.is_locally_weakly_observable = 0;
    res.is_observable_at_origin = 0;
    res.num_singular_points = 0;
    res.obs_matrix = (double *)calloc((size_t)p * n * n, sizeof(double));
    res.singular_values = (double *)calloc((size_t)n, sizeof(double));
    res.singular_points = NULL;
    return res;
}

void nonlin_obsv_result_free(NonlinearObsvResult *res) {
    if (!res) return;
    free(res->obs_matrix); res->obs_matrix = NULL;
    free(res->singular_values); res->singular_values = NULL;
    free(res->singular_points); res->singular_points = NULL;
    res->n = res->p = 0;
}

int hermann_krener_test(const NonlinearSystem *sys, NonlinearObsvResult *result) {
    /**
     * Hermann-Krener test for nonlinear observability.
     *
     * Build Ω = [∇h; ∇(L_f h); ...; ∇(L_f^{n-1} h)]
     * Check if rank(Ω) = n.
     */
    int n = sys->n, p = sys->p;
    if (!sys || !result || n <= 0) return -1;

    nlsys_evaluate((NonlinearSystem *)sys);

    /* Build full codistribution matrix */
    for (int order = 0; order < n; order++) {
        LieDerivativeResult lr = lie_deriv_result_alloc(n);
        lie_derivative(sys, order, &lr);

        for (int i = 0; i < p; i++) {
            for (int j = 0; j < n; j++) {
                result->obs_matrix[(order * p + i) * n + j] = lr.gradient[j];
            }
        }
        lie_deriv_result_free(&lr);
    }

    /* Compute rank */
    double *om_col = (double *)malloc((size_t)p * n * n * sizeof(double));
    if (om_col) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < p * n; i++)
                om_col[i + j*(p*n)] = result->obs_matrix[i*n + j];
        result->rank = matrix_rank(p * n, n, om_col);
        free(om_col);
    }

    result->is_locally_weakly_observable = (result->rank == n) ? 1 : 0;

    /* Compute singular values */
    double *om_copy = (double *)malloc((size_t)p * n * n * sizeof(double));
    double *U_sv = (double *)malloc((size_t)(p*n) * (p*n) * sizeof(double));
    double *Vt_sv = (double *)malloc((size_t)n * n * sizeof(double));
    if (om_copy && U_sv && Vt_sv) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < p * n; i++)
                om_copy[i + j*(p*n)] = result->obs_matrix[i*n + j];
        svd_decompose(p * n, n, om_copy, result->singular_values, U_sv, Vt_sv);
    }
    free(om_copy); free(U_sv); free(Vt_sv);

    return 0;
}

int nonlin_obsv_at_point(const NonlinearSystem *sys, const double *x,
                          int *is_observable) {
    /**
     * Check observability at a specific state.
     */
    if (!sys || !x || !is_observable) return -1;

    NonlinearSystem sys_copy = nlsys_alloc(sys->n, sys->m, sys->p);
    sys_copy.eval_f = sys->eval_f;
    sys_copy.eval_h = sys->eval_h;
    sys_copy.eval_jac_f = sys->eval_jac_f;
    sys_copy.eval_jac_h = sys->eval_jac_h;
    nlsys_set_state(&sys_copy, x);

    NonlinearObsvResult result = nonlin_obsv_result_alloc(sys->n, sys->p);
    hermann_krener_test(&sys_copy, &result);

    *is_observable = result.is_locally_weakly_observable;

    nonlin_obsv_result_free(&result);
    nlsys_free(&sys_copy);
    return 0;
}

int nonlin_obsv_find_singularities(const NonlinearSystem *sys,
                                    const double *x_min,
                                    const double *x_max,
                                    int grid_points,
                                    NonlinearObsvResult *result) {
    /**
     * Grid search for points where observability rank drops.
     * Uses a coarse grid to find singular configurations.
     */
    int n = sys->n;
    if (!sys || !x_min || !x_max || !result || grid_points <= 0) return -1;

    /* For simplicity, do a 1D scan if n=1, 2D grid if n=2,
     * random sampling otherwise */
    result->num_singular_points = 0;
    int max_singular = 20;

    result->singular_points = (double *)realloc(result->singular_points,
        (size_t)n * max_singular * sizeof(double));
    if (!result->singular_points) return -1;

    if (n == 1) {
        double dx = (x_max[0] - x_min[0]) / (double)(grid_points - 1);
        for (int i = 0; i < grid_points; i++) {
            double x_val[1] = { x_min[0] + i * dx };
            int obs = 0;
            nonlin_obsv_at_point(sys, x_val, &obs);
            if (!obs && result->num_singular_points < max_singular) {
                memcpy(&result->singular_points[result->num_singular_points * n],
                       x_val, (size_t)n * sizeof(double));
                result->num_singular_points++;
            }
        }
    } else if (n == 2) {
        double dx = (x_max[0] - x_min[0]) / (double)(grid_points - 1);
        double dy = (x_max[1] - x_min[1]) / (double)(grid_points - 1);
        for (int i = 0; i < grid_points && result->num_singular_points < max_singular; i++) {
            for (int j = 0; j < grid_points && result->num_singular_points < max_singular; j++) {
                double x_pt[2] = { x_min[0] + i * dx, x_min[1] + j * dy };
                int obs = 0;
                nonlin_obsv_at_point(sys, x_pt, &obs);
                if (!obs) {
                    memcpy(&result->singular_points[result->num_singular_points * n],
                           x_pt, (size_t)n * sizeof(double));
                    result->num_singular_points++;
                }
            }
        }
    } else {
        /* Random sampling for higher dimensions */
        for (int s = 0; s < grid_points * grid_points && result->num_singular_points < max_singular; s++) {
            double *x_pt = (double *)malloc((size_t)n * sizeof(double));
            if (x_pt) {
                for (int d = 0; d < n; d++) {
                    double r = (double)((s * 1103515245 + d * 12345) % 1000000) / 1000000.0;
                    x_pt[d] = x_min[d] + r * (x_max[d] - x_min[d]);
                }
                int obs = 0;
                nonlin_obsv_at_point(sys, x_pt, &obs);
                if (!obs) {
                    memcpy(&result->singular_points[result->num_singular_points * n],
                           x_pt, (size_t)n * sizeof(double));
                    result->num_singular_points++;
                }
                free(x_pt);
            }
        }
    }

    return 0;
}

/* ================================================================
 * L8: Empirical Observability
 * ================================================================ */

int nonlin_empirical_gramian(const NonlinearSystem *sys,
                              double T, double dt, double eps,
                              ObsvGramian *og) {
    /**
     * Compute empirical observability Gramian for nonlinear systems
     * via state perturbation and output trajectory comparison.
     *
     * For each state i, perturb by ±ε·e_i, simulate, and compute
     * the difference in output trajectories.
     */
    int n = sys->n, p = sys->p;
    if (!sys || !og || n <= 0) return -1;

    int N_steps = (int)(T / dt);
    if (N_steps < 2) N_steps = 2;

    memset(og->Wo, 0, (size_t)n * n * sizeof(double));

    /* Store original state */
    double *x_orig = (double *)malloc((size_t)n * sizeof(double));
    if (!x_orig) return -1;
    memcpy(x_orig, sys->x, (size_t)n * sizeof(double));

    for (int dir = 0; dir < n; dir++) {
        /* Simulate with +eps perturbation */
        double *y_plus = (double *)malloc((size_t)N_steps * p * sizeof(double));
        double *y_minus = (double *)malloc((size_t)N_steps * p * sizeof(double));
        if (!y_plus || !y_minus) { free(y_plus); free(y_minus); continue; }

        for (int sign = 0; sign < 2; sign++) {
            double *x = (double *)malloc((size_t)n * sizeof(double));
            if (!x) continue;
            memcpy(x, x_orig, (size_t)n * sizeof(double));
            x[dir] += (sign == 0 ? eps : -eps);
            nlsys_set_state((NonlinearSystem *)sys, x);
            nlsys_evaluate((NonlinearSystem *)sys);

            double *y_store = (sign == 0) ? y_plus : y_minus;

            for (int step = 0; step < N_steps; step++) {
                /* Record output */
                for (int i = 0; i < p; i++) y_store[step * p + i] = sys->h[i];

                /* Euler step: x_{k+1} = x_k + dt * f(x_k) */
                for (int i = 0; i < n; i++) x[i] += dt * sys->f[i];
                nlsys_set_state((NonlinearSystem *)sys, x);
                nlsys_evaluate((NonlinearSystem *)sys);
            }
            free(x);
        }

        /* Accumulate Gramian contribution */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double sum = 0.0;
                for (int step = 0; step < N_steps; step++) {
                    for (int k = 0; k < p; k++) {
                        double dy_i = y_plus[step * p + k] - y_minus[step * p + k];
                        sum += dy_i * dy_i;
                    }
                }
                /* Symmetrize */
                if (i == dir || j == dir) {
                    og->Wo[i + j*n] += sum * dt / (4.0 * eps * eps);
                }
            }
        }

        free(y_plus); free(y_minus);
    }

    /* Restore original state */
    nlsys_set_state((NonlinearSystem *)sys, x_orig);
    free(x_orig);

    /* Compute properties */
    og->trace = 0.0;
    for (int i = 0; i < n; i++) og->trace += og->Wo[i + i*n];

    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_w = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_w = (double *)malloc((size_t)n * n * sizeof(double));
    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));

    if (S_vals && U_w && Vt_w && Wo_copy) {
        memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
        svd_decompose(n, n, Wo_copy, S_vals, U_w, Vt_w);
        og->rank = 0;
        for (int i = 0; i < n; i++) if (S_vals[i] > OBSV_RANK_TOL) og->rank++;
    }

    free(S_vals); free(U_w); free(Vt_w); free(Wo_copy);
    return 0;
}

int nonlin_obsv_classify(const NonlinearSystem *sys, int *type) {
    (void)sys; /* used via nonlin_obsv_at_point */
    /**
     * Classify observability type:
     *   0 = Unobservable (rank < n at current point)
     *   1 = Locally weakly observable (rank = n at current point)
     *   2 = Locally observable (rank = n + additional conditions)
     *   3 = Globally observable (rank = n everywhere)
     *
     * Simplified classification based on rank at current point.
     */
    int n = sys->n;
    if (!sys || !type || n <= 0) return -1;

    int is_obs = 0;
    nonlin_obsv_at_point(sys, sys->x, &is_obs);

    if (!is_obs) {
        *type = 0;  /* Unobservable */
        return 0;
    }

    /* Try a few nearby points to check if it's locally/globally observable */
    int obs_count = 0, total_checks = 5;
    double *x_test = (double *)malloc((size_t)n * sizeof(double));
    if (x_test) {
        for (int t = 0; t < total_checks; t++) {
            for (int i = 0; i < n; i++) {
                double perturb = ((double)(t * 7 + i * 13) / 100.0) * (t % 2 ? 1.0 : -1.0);
                x_test[i] = sys->x[i] + perturb;
            }
            int obs = 0;
            nonlin_obsv_at_point(sys, x_test, &obs);
            if (obs) obs_count++;
        }
        free(x_test);
    }

    if (obs_count >= total_checks - 1) {
        *type = 3;  /* Likely globally observable */
    } else if (obs_count >= total_checks / 2) {
        *type = 2;  /* Locally observable */
    } else {
        *type = 1;  /* Locally weakly observable */
    }

    return 0;
}
