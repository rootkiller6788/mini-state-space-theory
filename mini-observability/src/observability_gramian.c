/**
 * mini-observability — Observability Gramian
 * ===========================================
 *
 * L4: Gramian rank equivalence theorem
 * L5: Lyapunov-based computation, Cholesky factorization,
 *     empirical Gramian, degree of observability
 *
 * Observability Gramian: W_o = ∫_0^∞ e^{A^T t} C^T C e^{A t} dt
 *
 * Lyapunov equation: A^T W_o + W_o A = -C^T C
 *
 * Theorem (Moore 1981): rank(W_o) = rank(O) for stable A.
 *
 * Reference: B.C. Moore, "Principal Component Analysis in Linear
 *            Systems", IEEE TAC, 1981.
 *            A.C. Antoulas, "Approximation of Large-Scale Dynamical
 *            Systems", SIAM, 2005.
 */

#include "observability_core.h"
#include "observability_gramian.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

/* ================================================================
 * L5: Gramian Computation via Lyapunov Equation
 * ================================================================ */

int obsv_gramian_compute(const StateSpace *ss, ObsvGramian *og) {
    /**
     * Compute W_o by solving A^T W_o + W_o A = -C^T C.
     *
     * First compute Q = C^T C (n×n, column-major).
     * Then solve the Lyapunov equation.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !og || n <= 0) return -1;

    /* Q = C^T C: C is p×n col-major, C^T is n×p */
    double *Q = (double *)calloc((size_t)n * n, sizeof(double));
    if (!Q) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < p; k++) {
                sum += ss->C[k + i*p] * ss->C[k + j*p];
            }
            Q[i + j*n] = sum;
        }
    }

    /* Solve: A^T Wo + Wo A + Q = 0 */
    int ret = lyapunov_solve(n, ss->A, Q, og->Wo);

    free(Q);

    if (ret != 1) {
        /* Lyapunov solver failed, fill with zeros */
        memset(og->Wo, 0, (size_t)n * n * sizeof(double));
        og->rank = 0;
        og->is_nonsingular = 0;
        og->cond_num = INFINITY;
        og->trace = 0.0;
        og->smallest_sv = 0.0;
        return -1;
    }

    /* Compute Gramian properties */
    /* Trace */
    og->trace = 0.0;
    for (int i = 0; i < n; i++) og->trace += og->Wo[i + i*n];

    /* Condition number via SVD */
    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));

    if (Wo_copy && S_vals && U_work && Vt_work) {
        memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
        svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);
        og->smallest_sv = S_vals[n-1];
        if (S_vals[n-1] > OBSV_EPS) {
            og->cond_num = S_vals[0] / S_vals[n-1];
            og->is_nonsingular = 1;
        } else {
            og->cond_num = INFINITY;
            og->is_nonsingular = 0;
        }
        /* Count rank */
        og->rank = 0;
        for (int i = 0; i < n; i++) {
            if (S_vals[i] > OBSV_RANK_TOL) og->rank++;
        }
    }

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    return 0;
}

int obsv_gramian_finite(const StateSpace *ss, double T, ObsvGramian *og) {
    /**
     * Compute finite-horizon Gramian via numerical integration.
     *
     * W_o(0,T) = ∫_0^T e^{A^T t} C^T C e^{A t} dt
     *
     * Uses composite Simpson's rule with N=200 steps.
     * This works even when A is unstable.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !og || n <= 0 || T <= 0) return -1;

    int N = 200;
    double dt = T / (double)N;

    /* Initialize Wo = 0 */
    memset(og->Wo, 0, (size_t)n * n * sizeof(double));

    /* Compute e^{A dt} and e^{A^T dt} for efficiency */
    /* For simplicity, use explicit integration.
     * e^{A t} ≈ I + A t + A^2 t^2/2! + ... (truncated series)
     */

    /* Simpson integration: sum over all points */
    for (int step = 0; step <= N; step++) {
        double t = step * dt;
        double weight;
        if (step == 0 || step == N) weight = 1.0;
        else if (step % 2 == 1) weight = 4.0;
        else weight = 2.0;

        /* Compute e^{A t}, store in expAt */
        double *expAt = (double *)calloc((size_t)n * n, sizeof(double));
        double *expATt = (double *)calloc((size_t)n * n, sizeof(double));
        double *term = (double *)calloc((size_t)n * n, sizeof(double));
        double *temp = (double *)calloc((size_t)n * n, sizeof(double));

        if (!expAt || !expATt || !term || !temp) {
            free(expAt); free(expATt); free(term); free(temp);
            continue;
        }

        /* Matrix exponential via truncated Taylor series (order 15) */
        /* expAt = I */
        for (int i = 0; i < n; i++) expAt[i + i*n] = 1.0;
        /* term = A*t / 1! */
        for (int i = 0; i < n*n; i++) term[i] = ss->A[i] * t;
        for (int i = 0; i < n*n; i++) expAt[i] += term[i];

        double factorial = 1.0;
        for (int order = 2; order <= 15; order++) {
            factorial *= (double)order;
            /* term = term * A * t / order */
            mat_mul(n, n, n, term, ss->A, temp);
            for (int i = 0; i < n*n; i++) term[i] = temp[i] * t / (double)order;
            for (int i = 0; i < n*n; i++) expAt[i] += term[i];
        }

        /* expATt = e^{A^T t} = (e^{A t})^T */
        mat_transpose(n, n, expAt, expATt);

        /* CexpAt = C * expAt (p×n) */
        double *CexpAt = (double *)calloc((size_t)p * n, sizeof(double));
        double *CT_CexpAt = (double *)calloc((size_t)n * n, sizeof(double));
        double *integrand = (double *)calloc((size_t)n * n, sizeof(double));

        if (CexpAt && CT_CexpAt && integrand) {
            mat_mul(p, n, n, ss->C, expAt, CexpAt);
            /* expATt * C^T * CexpAt = expATt * (C^T * CexpAt) */
            /* First: CT_CexpAt = C^T * CexpAt (n×n) */
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    double sum = 0.0;
                    for (int k = 0; k < p; k++) {
                        sum += ss->C[k + i*p] * CexpAt[k + j*p];
                    }
                    CT_CexpAt[i + j*n] = sum;
                }
            }
            /* integrand = expATt * CT_CexpAt */
            mat_mul(n, n, n, expATt, CT_CexpAt, integrand);
            /* Accumulate */
            for (int i = 0; i < n*n; i++) og->Wo[i] += weight * integrand[i];
        }

        free(CexpAt); free(CT_CexpAt); free(integrand);
        free(expAt); free(expATt); free(term); free(temp);
    }

    /* Scale by dt/3 */
    double scale = dt / 3.0;
    for (int i = 0; i < n*n; i++) og->Wo[i] *= scale;

    /* Compute properties */
    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));

    if (Wo_copy && S_vals && U_work && Vt_work) {
        memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
        svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);
        og->trace = 0.0;
        for (int i = 0; i < n; i++) og->trace += og->Wo[i + i*n];
        if (fabs(S_vals[n-1]) > OBSV_EPS) {
            og->cond_num = S_vals[0] / S_vals[n-1];
            og->is_nonsingular = 1;
        }
        og->smallest_sv = S_vals[n-1];
        og->rank = 0;
        for (int i = 0; i < n; i++) if (S_vals[i] > OBSV_RANK_TOL) og->rank++;
    }

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    return 0;
}

int obsv_gramian_cond(const ObsvGramian *og, double *cond_out) {
    if (!og || !cond_out || og->n <= 0) return -1;
    *cond_out = og->cond_num;
    return 0;
}

int obsv_degree(const ObsvGramian *og, double *degree) {
    /**
     * Compute degree of observability per state direction.
     * degree[i] = sqrt(singular value i of Wo)
     *
     * Larger degree = more observable state direction.
     */
    int n = og->n;
    if (!og || !degree || n <= 0) return -1;

    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));

    if (!Wo_copy || !S_vals || !U_work || !Vt_work) {
        free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
        return -1;
    }

    memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
    svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);

    for (int i = 0; i < n; i++) degree[i] = (S_vals[i] > 0) ? sqrt(S_vals[i]) : 0.0;

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    return 0;
}

int obsv_gramian_empirical(const StateSpace *ss,
                           double T, double dt, double epsilon,
                           ObsvGramian *og) {
    /**
     * Compute empirical observability Gramian via state perturbation.
     *
     * Algorithm:
     *   For each state direction i:
     *     1. Simulate with x0 = +ε·e_i, record y^+(t)
     *     2. Simulate with x0 = -ε·e_i, record y^-(t)
     *     3. Δy_i(t) = y^+(t) - y^-(t)
     *     4. Wo[i, j] = 1/(4ε²) ∫ Δy_i^T Δy_j dt
     *
     * This works for nonlinear and unstable systems.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !og || n <= 0) return -1;

    int N = (int)(T / dt);
    if (N < 2) N = 2;

    memset(og->Wo, 0, (size_t)n * n * sizeof(double));

    /* Allocate workspace for simulation */
    double *x = (double *)malloc((size_t)n * sizeof(double));
    double *y = (double *)malloc((size_t)p * sizeof(double));

    if (!x || !y) { free(x); free(y); return -1; }

    /* For each state direction */
    for (int dir = 0; dir < n; dir++) {
        /* Positive perturbation */
        memset(x, 0, (size_t)n * sizeof(double));
        x[dir] = epsilon;

        /* Euler integration */
        double *y_plus = (double *)malloc((size_t)N * p * sizeof(double));
        if (!y_plus) continue;

        for (int step = 0; step < N; step++) {
            /* y = C * x */
            for (int i = 0; i < p; i++) {
                double sum = ss->D[i]; /* assuming zero input */
                for (int j = 0; j < n; j++) sum += ss->C[i + j*p] * x[j];
                y[i] = sum;
            }
            for (int i = 0; i < p; i++) y_plus[step * p + i] = y[i];

            /* x = x + dt * A * x */
            double *dx = (double *)calloc((size_t)n, sizeof(double));
            if (dx) {
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < n; j++) dx[i] += ss->A[i + j*n] * x[j];
                }
                for (int i = 0; i < n; i++) x[i] += dt * dx[i];
                free(dx);
            }
        }

        /* Negative perturbation */
        memset(x, 0, (size_t)n * sizeof(double));
        x[dir] = -epsilon;

        double *y_minus = (double *)malloc((size_t)N * p * sizeof(double));
        if (!y_minus) { free(y_plus); continue; }

        for (int step = 0; step < N; step++) {
            for (int i = 0; i < p; i++) {
                double sum = ss->D[i];
                for (int j = 0; j < n; j++) sum += ss->C[i + j*p] * x[j];
                y[i] = sum;
            }
            for (int i = 0; i < p; i++) y_minus[step * p + i] = y[i];

            double *dx = (double *)calloc((size_t)n, sizeof(double));
            if (dx) {
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++) dx[i] += ss->A[i + j*n] * x[j];
                for (int i = 0; i < n; i++) x[i] += dt * dx[i];
                free(dx);
            }
        }

        /* Compute Gramian entry for this direction */
        for (int j = 0; j < n; j++) {
            double sum_y = 0.0;
            for (int step = 0; step < N; step++) {
                for (int k = 0; k < p; k++) {
                    double dy_i = y_plus[step * p + k] - y_minus[step * p + k];
                    sum_y += dy_i * dy_i;
                }
            }
            og->Wo[dir + j*n] += sum_y * dt / (4.0 * epsilon * epsilon);
        }

        free(y_plus); free(y_minus);
    }

    /* Make symmetric */
    for (int i = 0; i < n; i++)
        for (int j = i+1; j < n; j++)
            og->Wo[i + j*n] = og->Wo[j + i*n] =
                0.5 * (og->Wo[i + j*n] + og->Wo[j + i*n]);

    /* Properties */
    og->trace = 0.0;
    for (int i = 0; i < n; i++) og->trace += og->Wo[i + i*n];

    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));

    if (S_vals && U_work && Vt_work && Wo_copy) {
        memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
        svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);
        og->smallest_sv = S_vals[n-1];
        og->cond_num = (fabs(S_vals[n-1]) > OBSV_EPS) ? S_vals[0] / S_vals[n-1] : INFINITY;
        og->is_nonsingular = (fabs(S_vals[n-1]) > OBSV_EPS) ? 1 : 0;
        og->rank = 0;
        for (int i = 0; i < n; i++) if (S_vals[i] > OBSV_RANK_TOL) og->rank++;
    }

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    free(x); free(y);
    return 0;
}

int obsv_energy_per_state(const ObsvGramian *og, double *energy) {
    if (!og || !energy || og->n <= 0) return -1;
    for (int i = 0; i < og->n; i++) energy[i] = og->Wo[i + i*og->n];
    return 0;
}

int obsv_gramian_cholesky(const ObsvGramian *og, double *L) {
    /**
     * Cholesky factorization: Wo = L L^T.
     * L is lower triangular, n×n column-major.
     *
     * Algorithm: L[i,j] = (Wo[i,j] - sum_{k<j} L[i,k] L[j,k]) / L[j,j] for i>j
     *            L[j,j] = sqrt(Wo[j,j] - sum_{k<j} L[j,k]^2)
     */
    int n = og->n;
    if (!og || !L || n <= 0) return -1;

    memset(L, 0, (size_t)n * n * sizeof(double));

    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++) {
            double Ljk = L[j + k*n];
            sum += Ljk * Ljk;
        }
        double diag = og->Wo[j + j*n] - sum;
        if (diag <= OBSV_EPS) return -1; /* Not positive definite */
        L[j + j*n] = sqrt(diag);

        for (int i = j+1; i < n; i++) {
            double s = 0.0;
            for (int k = 0; k < j; k++) {
                s += L[i + k*n] * L[j + k*n];
            }
            L[i + j*n] = (og->Wo[i + j*n] - s) / L[j + j*n];
        }
    }
    return 0;
}

int obsv_gramian_is_observable(const ObsvGramian *og) {
    if (!og || og->n <= 0) return 0;
    return og->is_nonsingular;
}

/* ================================================================
 * L4: Gramian Properties and Theorems
 * ================================================================ */

double obsv_output_energy(const ObsvGramian *og, const double *x0) {
    /**
     * ||y||_{L2}^2 = x0^T Wo x0
     *
     * Physical interpretation: the L2 norm squared of the output signal
     * when the system starts from x0 with zero input.
     */
    if (!og || !x0 || og->n <= 0) return -1.0;

    double energy = 0.0;
    for (int i = 0; i < og->n; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < og->n; j++) {
            row_sum += og->Wo[i + j*og->n] * x0[j];
        }
        energy += x0[i] * row_sum;
    }
    return energy;
}

double obsv_most_observable_direction(const ObsvGramian *og, double *v_max) {
    /**
     * Find the eigenvector of Wo corresponding to the maximum eigenvalue.
     * This is the "most observable" direction — the initial state that
     * produces the maximum output energy per unit initial state norm.
     */
    int n = og->n;
    if (!og || !v_max || n <= 0) return -1.0;

    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));

    if (!Wo_copy || !S_vals || !U_work || !Vt_work) {
        free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
        return -1.0;
    }

    memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
    svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);

    /* Most observable direction = first column of U (or first row of Vt) */
    for (int i = 0; i < n; i++) v_max[i] = Vt_work[0 + i*n];  /* row of Vt = column of V */

    double result = sqrt(S_vals[0]);

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    return result;
}

double obsv_least_observable_direction(const ObsvGramian *og, double *v_min) {
    /**
     * Find the eigenvector of Wo corresponding to the minimum eigenvalue.
     * This is the "least observable" direction.
     */
    int n = og->n;
    if (!og || !v_min || n <= 0) return -1.0;

    double *Wo_copy = (double *)malloc((size_t)n * n * sizeof(double));
    double *S_vals = (double *)malloc((size_t)n * sizeof(double));
    double *U_work = (double *)malloc((size_t)n * n * sizeof(double));
    double *Vt_work = (double *)malloc((size_t)n * n * sizeof(double));

    if (!Wo_copy || !S_vals || !U_work || !Vt_work) {
        free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
        return -1.0;
    }

    memcpy(Wo_copy, og->Wo, (size_t)n * n * sizeof(double));
    svd_decompose(n, n, Wo_copy, S_vals, U_work, Vt_work);

    /* Least observable direction = last column of U */
    for (int i = 0; i < n; i++) v_min[i] = Vt_work[n-1 + i*n];

    double result = sqrt(S_vals[n-1]);

    free(Wo_copy); free(S_vals); free(U_work); free(Vt_work);
    return result;
}
