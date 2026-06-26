/**
 * mini-observability — Observability Matrix Computation
 * =====================================================
 *
 * L4: Kalman observability rank condition (Kalman, 1960)
 * L5: Numerical construction and rank computation
 *
 * O = [C; CA; CA^2; ...; CA^{n-1}] ∈ R^{p·n × n}
 *
 * Theorem (Kalman): (A,C) is observable iff rank(O) = n.
 *
 * Reference: R.E. Kalman, "On the General Theory of Control Systems",
 *            Proc. 1st IFAC Congress, Moscow, 1960.
 */

#include "observability_core.h"
#include "observability_matrix.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * L5: Observability Matrix Construction
 * ================================================================ */

int obsv_matrix_build(const StateSpace *ss, ObsvMatrix *om) {
    /**
     * Build the observability matrix O.
     *
     * O = [C; C*A; C*A^2; ...; C*A^{n-1}]
     *
     * O is (p*n) × n, stored row-major in om->data.
     * Row-major: O[i*cols + j] = element at row i, column j.
     *
     * Algorithm:
     *   CApow = C
     *   for k = 0 .. n-1:
     *     copy CApow into block rows k*p .. (k+1)*p-1 of O
     *     if k < n-1: CApow = CApow * A
     */
    int n = ss->n, p = ss->p;
    if (!ss || !om || n <= 0 || p <= 0) return -1;

    memset(om->data, 0, (size_t)p * n * n * sizeof(double));

    /* Work matrix for C * A^k */
    double *CApow = (double *)calloc((size_t)p * n, sizeof(double));
    double *CAnew = (double *)calloc((size_t)p * n, sizeof(double));
    if (!CApow || !CAnew) { free(CApow); free(CAnew); return -1; }

    /* CApow starts as C (p×n, row-major) */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            CApow[i*n + j] = ss->C[i + j*p];  /* C: col-major → row-major */

    for (int k = 0; k < n; k++) {
        /* Copy CApow into block row k of O */
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                om->data[(k*p + i)*n + j] = CApow[i*n + j];

        if (k < n - 1) {
            /* CAnew = CApow * A  (p×n) * (n×n) = p×n */
            /* CApow is row-major: CApow[i, j], A is col-major: A[j, l] */
            memset(CAnew, 0, (size_t)p * n * sizeof(double));
            for (int i = 0; i < p; i++) {
                for (int l = 0; l < n; l++) {
                    double sum = 0.0;
                    for (int j = 0; j < n; j++) {
                        sum += CApow[i*n + j] * ss->A[j + l*n];
                    }
                    CAnew[i*n + l] = sum;
                }
            }
            /* Swap */
            double *tmp = CApow; CApow = CAnew; CAnew = tmp;
        }
    }

    /* Compute rank of O */
    /* Convert row-major O data to column-major for QR */
    double *O_col = (double *)malloc((size_t)p * n * n * sizeof(double));
    if (O_col) {
        for (int j = 0; j < n; j++)
            for (int i = 0; i < p * n; i++)
                O_col[i + j*(p*n)] = om->data[i*n + j];

        om->rank_obs = matrix_rank(p * n, n, O_col);
        free(O_col);
    }

    om->is_observable = (om->rank_obs == n) ? 1 : 0;
    om->unobs_dim = n - om->rank_obs;

    /* Compute unobservable subspace (nullspace of O) */
    if (om->unobs_dim > 0) {
        double *O_copy = (double *)malloc((size_t)p * n * n * sizeof(double));
        if (O_copy) {
            for (int j = 0; j < n; j++)
                for (int i = 0; i < p * n; i++)
                    O_copy[i + j*(p*n)] = om->data[i*n + j];

            /* O_copy is (p*n) × n column-major */
            nullspace_basis(p * n, n, O_copy, om->nullspace);
            free(O_copy);
        }
    }

    free(CApow); free(CAnew);
    return 0;
}

int obsv_check_kalman_rank(const StateSpace *ss) {
    if (!ss || ss->n <= 0) return 0;

    ObsvMatrix om = obsv_matrix_alloc(ss->n, ss->p);
    int ret = obsv_matrix_build(ss, &om);
    int result = (ret == 0) ? om.is_observable : 0;
    obsv_matrix_free(&om);
    return result;
}

int obsv_matrix_rank(const StateSpace *ss, int *rank_out) {
    if (!ss || !rank_out) return -1;

    ObsvMatrix om = obsv_matrix_alloc(ss->n, ss->p);
    int ret = obsv_matrix_build(ss, &om);
    *rank_out = om.rank_obs;
    obsv_matrix_free(&om);
    return (ret == 0) ? 0 : -1;
}

int obsv_unobservable_subspace(const StateSpace *ss, ObsvMatrix *om) {
    if (!ss || !om) return -1;

    int ret = obsv_matrix_build(ss, om);
    if (ret != 0) return -1;

    return om->unobs_dim;
}

int obsv_matrix_partial(const StateSpace *ss, int k, double *O_k) {
    /**
     * Build partial observability matrix O_k = [C; CA; ...; CA^{k-1}].
     * O_k is p*k × n, row-major.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !O_k || k < 1 || k > n) return -1;

    memset(O_k, 0, (size_t)p * k * n * sizeof(double));

    double *CApow = (double *)calloc((size_t)p * n, sizeof(double));
    double *CAnew = (double *)calloc((size_t)p * n, sizeof(double));
    if (!CApow || !CAnew) { free(CApow); free(CAnew); return -1; }

    /* CApow = C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            CApow[i*n + j] = ss->C[i + j*p];

    for (int idx = 0; idx < k; idx++) {
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O_k[(idx*p + i)*n + j] = CApow[i*n + j];

        if (idx < k - 1) {
            memset(CAnew, 0, (size_t)p * n * sizeof(double));
            for (int i = 0; i < p; i++)
                for (int l = 0; l < n; l++)
                    for (int j = 0; j < n; j++)
                        CAnew[i*n + l] += CApow[i*n + j] * ss->A[j + l*n];
            double *tmp = CApow; CApow = CAnew; CAnew = tmp;
        }
    }

    free(CApow); free(CAnew);
    return 0;
}

int obsv_index(const StateSpace *ss, int *index_out) {
    /**
     * Compute observability index ν = min{k : rank(O_k) = n}.
     *
     * For observable systems, ν ≤ n. For SISO systems, typically ν ≤ n.
     * For unobservable systems, returns -1.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !index_out) return -1;
    if (!obsv_check_kalman_rank(ss)) return -1;

    for (int k = 1; k <= n; k++) {
        double *O_k = (double *)malloc((size_t)p * k * n * sizeof(double));
        if (!O_k) continue;
        obsv_matrix_partial(ss, k, O_k);

        /* Convert to column-major for rank */
        double *O_col = (double *)malloc((size_t)p * k * n * sizeof(double));
        if (O_col) {
            for (int j = 0; j < n; j++)
                for (int i = 0; i < p * k; i++)
                    O_col[i + j*(p*k)] = O_k[i*n + j];
            int r = matrix_rank(p * k, n, O_col);
            free(O_col);
            free(O_k);
            if (r == n) { *index_out = k; return 0; }
        } else {
            free(O_k);
        }
    }

    return -1; /* Should not reach here for observable systems */
}

/* ================================================================
 * L4: Duality with Controllability
 * ================================================================ */

int obsv_duality_verify(const StateSpace *ss,
                        int *obs_rank_out, int *ctr_rank_out,
                        int *ranks_match) {
    /**
     * Observability-Controllability Duality:
     *   (A, C) observable ⇔ (A^T, C^T) controllable
     *
     * Build the dual system: A_dual = A^T, B_dual = C^T.
     * Compute controllability rank of dual and compare with
     * observability rank of original.
     */
    if (!ss || !obs_rank_out || !ctr_rank_out || !ranks_match) return -1;

    int n = ss->n, p = ss->p;

    /* Observability rank */
    *obs_rank_out = -1;
    obsv_matrix_rank(ss, obs_rank_out);

    /* Build dual system */
    StateSpace dual = ss_alloc(n, p, 1);
    /* A_dual = A^T */
    mat_transpose(n, n, ss->A, dual.A);
    /* B_dual = C^T */
    mat_transpose(p, n, ss->C, dual.B);
    /* C_dual = [1 0 ... 0] (not needed for controllability rank) */
    dual.C[0] = 1.0;

    /* Controllability rank of dual */
    *ctr_rank_out = controllability_rank(&dual);

    /* Ranks should match by duality */
    *ranks_match = (*obs_rank_out == *ctr_rank_out) ? 1 : 0;

    ss_free(&dual);
    return 0;
}

int obsv_staircase(const StateSpace *ss, ObsvMatrix *om, int *stair) {
    /**
     * Staircase algorithm for observability (Van Dooren, 1981).
     *
     * This computes the observability indices via orthogonal transformations.
     * The staircase form reveals the Kronecker structure of the system pencil.
     *
     * For SISO systems, the observability index is simply n.
     * For MIMO, the staircase shows the block structure.
     *
     * Here we implement the "staircase" as a sequence of rank checks:
     *   r_k = rank([C; CA; ...; CA^{k-1}])
     *   stair[k] = r_k
     */
    int n = ss->n, p = ss->p;
    if (!ss || !om || !stair) return -1;

    stair[0] = 0;
    for (int k = 1; k <= n; k++) {
        double *O_k = (double *)malloc((size_t)p * k * n * sizeof(double));
        if (!O_k) return -1;
        obsv_matrix_partial(ss, k, O_k);

        double *O_col = (double *)malloc((size_t)p * k * n * sizeof(double));
        if (!O_col) { free(O_k); return -1; }
        for (int j = 0; j < n; j++)
            for (int i = 0; i < p * k; i++)
                O_col[i + j*(p*k)] = O_k[i*n + j];

        stair[k] = matrix_rank(p * k, n, O_col);
        free(O_col); free(O_k);
    }

    /* Also build the full observability matrix */
    obsv_matrix_build(ss, om);

    return 0;
}

int obsv_extract_observable_subspace(const StateSpace *ss, KalmanDecomp *kd) {
    /**
     * Extract the observable subspace from the observability matrix.
     *
     * Uses QR decomposition of O^T (n × pn) to find the observable subspace.
     * The first r columns of Q span the row space of O (observable subspace).
     */
    int n = ss->n, p = ss->p, m = ss->m;
    if (!ss || !kd) return -1;

    /* Build O */
    ObsvMatrix om = obsv_matrix_alloc(n, p);
    obsv_matrix_build(ss, &om);

    /* O^T: n × (p*n), column-major: O_T[j + i*n] = O[i*n + j] */
    double *O_T = (double *)malloc((size_t)n * p * n * sizeof(double));
    if (!O_T) { obsv_matrix_free(&om); return -1; }

    for (int j = 0; j < n; j++)
        for (int i = 0; i < p * n; i++)
            O_T[j + i*n] = om.data[i*n + j];

    /* QR of O_T */
    double *Q_OT = (double *)malloc((size_t)n * n * sizeof(double));
    double *R_OT = (double *)malloc((size_t)(p*n) * (p*n) * sizeof(double));
    int *perm_OT = (int *)malloc((size_t)(p*n) * sizeof(int));
    double *O_T_copy = (double *)malloc((size_t)n * p * n * sizeof(double));

    if (!Q_OT || !R_OT || !perm_OT || !O_T_copy) {
        free(O_T); free(Q_OT); free(R_OT); free(perm_OT); free(O_T_copy);
        obsv_matrix_free(&om); return -1;
    }

    memcpy(O_T_copy, O_T, (size_t)n * p * n * sizeof(double));
    int rank_ot = qr_decomp_pivot(n, p * n, O_T_copy, Q_OT, R_OT, perm_OT);

    kd->n = n;
    kd->n_obs = rank_ot;
    kd->n_unobs = n - rank_ot;

    /* T = Q_OT (first rank_ot cols span observable subspace) */
    for (int i = 0; i < n * n; i++) kd->T[i] = 0.0;
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            kd->T[i + j*n] = Q_OT[i + j*n];

    /* Complete T with nullspace basis if needed */
    if (kd->n_unobs > 0) {
        /* The nullspace of O is the unobservable subspace.
         * Use the computed nullspace from obsv_matrix. */
        int null_dim = om.unobs_dim;
        if (null_dim > 0) {
            for (int j = 0; j < null_dim; j++)
                for (int i = 0; i < n; i++)
                    kd->T[i + (rank_ot + j)*n] = om.nullspace[i + j*n];

            /* Orthonormalize the complete T */
            gram_schmidt(n, n, kd->T);
        }
    }

    /* Tinv = T^{-1} */
    mat_inverse(n, kd->T, kd->Tinv);

    /* Transform system: A_trans = T^{-1} A T */
    double *AT = (double *)malloc((size_t)n * n * sizeof(double));
    if (AT) {
        mat_mul(n, n, n, ss->A, kd->T, AT);
        double *A_trans = (double *)calloc((size_t)n * n, sizeof(double));
        if (A_trans) {
            mat_mul(n, n, n, kd->Tinv, AT, A_trans);

            /* Extract blocks */
            if (kd->n_obs > 0 && kd->n_unobs > 0) {
                /* A_obs: n_obs × n_obs top-left */
                for (int j = 0; j < kd->n_obs; j++)
                    for (int i = 0; i < kd->n_obs; i++)
                        kd->A_obs[i + j*kd->n_obs] = A_trans[i + j*n];

                /* A_unobs: n_unobs × n_unobs bottom-right */
                for (int j = 0; j < kd->n_unobs; j++)
                    for (int i = 0; i < kd->n_unobs; i++)
                        kd->A_unobs[i + j*kd->n_unobs] =
                            A_trans[(kd->n_obs + i) + (kd->n_obs + j)*n];

                /* A_21: n_unobs × n_obs bottom-left */
                for (int j = 0; j < kd->n_obs; j++)
                    for (int i = 0; i < kd->n_unobs; i++)
                        kd->A_21[i + j*kd->n_unobs] =
                            A_trans[(kd->n_obs + i) + j*n];
            }

            free(A_trans);
        }
        free(AT);
    }

    /* C_trans = C * T */
    double *C_trans = (double *)calloc((size_t)p * n, sizeof(double));
    if (C_trans) {
        /* C (p×n col-major) * T (n×n col-major) */
        mat_mul(p, n, n, ss->C, kd->T, C_trans);
        /* C_obs = first n_obs columns of C_trans */
        for (int j = 0; j < kd->n_obs; j++)
            for (int i = 0; i < p; i++)
                kd->C_obs[i + j*p] = C_trans[i + j*p];
        free(C_trans);
    }

    /* B_trans = T^{-1} * B */
    double *B_trans = (double *)calloc((size_t)n * m, sizeof(double));
    if (B_trans) {
        mat_mul(n, n, m, kd->Tinv, ss->B, B_trans);
        for (int j = 0; j < m; j++)
            for (int i = 0; i < kd->n_obs; i++)
                kd->B_obs[i + j*kd->n_obs] = B_trans[i + j*n];
        for (int j = 0; j < m; j++)
            for (int i = 0; i < kd->n_unobs; i++)
                kd->B_unobs[i + j*kd->n_unobs] = B_trans[(kd->n_obs + i) + j*n];
        free(B_trans);
    }

    /* Build observable_ss */
    if (kd->n_obs > 0) {
        kd->observable_ss = ss_alloc(kd->n_obs, m, p);
        for (int j = 0; j < kd->n_obs; j++)
            for (int i = 0; i < kd->n_obs; i++)
                kd->observable_ss.A[i + j*kd->n_obs] = kd->A_obs[i + j*kd->n_obs];

        for (int j = 0; j < m; j++)
            for (int i = 0; i < kd->n_obs; i++)
                kd->observable_ss.B[i + j*kd->n_obs] = kd->B_obs[i + j*kd->n_obs];

        for (int j = 0; j < kd->n_obs; j++)
            for (int i = 0; i < p; i++)
                kd->observable_ss.C[i + j*p] = kd->C_obs[i + j*p];
    }

    free(O_T); free(O_T_copy); free(Q_OT); free(R_OT); free(perm_OT);
    obsv_matrix_free(&om);
    return 0;
}
