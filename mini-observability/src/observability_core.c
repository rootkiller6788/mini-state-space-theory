/**
 * mini-observability — Core Implementations
 * =========================================
 *
 * L1-L5: Memory management, linear algebra utilities,
 *        state-space utilities, basic observability tools.
 *
 * Reference: Kalman (1960), Chen (1999), Golub & Van Loan (2013)
 */

#include "observability_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ================================================================
 * L2: Memory Management
 * ================================================================ */

StateSpace ss_alloc(int n, int m, int p) {
    StateSpace ss;
    ss.n = n; ss.m = m; ss.p = p;
    ss.A = (double *)calloc((size_t)n * n, sizeof(double));
    ss.B = (double *)calloc((size_t)n * m, sizeof(double));
    ss.C = (double *)calloc((size_t)p * n, sizeof(double));
    ss.D = (double *)calloc((size_t)p * m, sizeof(double));
    return ss;
}

void ss_free(StateSpace *ss) {
    if (!ss) return;
    free(ss->A); ss->A = NULL;
    free(ss->B); ss->B = NULL;
    free(ss->C); ss->C = NULL;
    free(ss->D); ss->D = NULL;
    ss->n = ss->m = ss->p = 0;
}

ObsvMatrix obsv_matrix_alloc(int n, int p) {
    ObsvMatrix om;
    om.rows = p * n;
    om.cols = n;
    om.rank_obs = 0;
    om.is_observable = 0;
    om.unobs_dim = 0;
    om.data = (double *)calloc((size_t)p * n * n, sizeof(double));
    om.nullspace = (double *)calloc((size_t)n * n, sizeof(double));
    return om;
}

void obsv_matrix_free(ObsvMatrix *om) {
    if (!om) return;
    free(om->data); om->data = NULL;
    free(om->nullspace); om->nullspace = NULL;
    om->rows = om->cols = om->rank_obs = om->unobs_dim = 0;
}

ObsvGramian obsv_gram_alloc(int n) {
    ObsvGramian og;
    og.n = n;
    og.rank = 0;
    og.cond_num = 0.0;
    og.trace = 0.0;
    og.smallest_sv = 0.0;
    og.is_nonsingular = 0;
    og.Wo = (double *)calloc((size_t)n * n, sizeof(double));
    return og;
}

void obsv_gram_free(ObsvGramian *og) {
    if (!og) return;
    free(og->Wo); og->Wo = NULL;
    og->n = 0; og->rank = 0;
}

KalmanDecomp kalmandecomp_alloc(int n, int m, int p) {
    KalmanDecomp kd;
    kd.n = n; kd.n_obs = 0; kd.n_unobs = 0;
    kd.T = (double *)calloc((size_t)n * n, sizeof(double));
    kd.Tinv = (double *)calloc((size_t)n * n, sizeof(double));
    kd.A_obs = NULL; kd.A_21 = NULL; kd.A_unobs = NULL;
    kd.B_obs = NULL; kd.B_unobs = NULL; kd.C_obs = NULL;
    kd.observable_ss.n = kd.observable_ss.m = kd.observable_ss.p = 0;
    kd.observable_ss.A = kd.observable_ss.B = NULL;
    kd.observable_ss.C = kd.observable_ss.D = NULL;
    if (n > 0) {
        kd.A_obs   = (double *)calloc((size_t)n * n, sizeof(double));
        kd.A_21    = (double *)calloc((size_t)n * n, sizeof(double));
        kd.A_unobs = (double *)calloc((size_t)n * n, sizeof(double));
        kd.B_obs   = (double *)calloc((size_t)n * m, sizeof(double));
        kd.B_unobs = (double *)calloc((size_t)n * m, sizeof(double));
        kd.C_obs   = (double *)calloc((size_t)p * n, sizeof(double));
    }
    return kd;
}

void kalmandecomp_free(KalmanDecomp *kd) {
    if (!kd) return;
    free(kd->T); kd->T = NULL;
    free(kd->Tinv); kd->Tinv = NULL;
    free(kd->A_obs); kd->A_obs = NULL;
    free(kd->A_21); kd->A_21 = NULL;
    free(kd->A_unobs); kd->A_unobs = NULL;
    free(kd->B_obs); kd->B_obs = NULL;
    free(kd->B_unobs); kd->B_unobs = NULL;
    free(kd->C_obs); kd->C_obs = NULL;
    if (kd->observable_ss.A) { free(kd->observable_ss.A); kd->observable_ss.A = NULL; }
    if (kd->observable_ss.B) { free(kd->observable_ss.B); kd->observable_ss.B = NULL; }
    if (kd->observable_ss.C) { free(kd->observable_ss.C); kd->observable_ss.C = NULL; }
    if (kd->observable_ss.D) { free(kd->observable_ss.D); kd->observable_ss.D = NULL; }
    kd->n = kd->n_obs = kd->n_unobs = 0;
}

PBHResult pbh_result_alloc(int n) {
    PBHResult pbh;
    pbh.n = n; pbh.num_failing = 0; pbh.is_observable = 0;
    pbh.eigenvalues_real = (double *)calloc((size_t)n, sizeof(double));
    pbh.eigenvalues_imag = (double *)calloc((size_t)n, sizeof(double));
    pbh.ranks = (int *)calloc((size_t)n, sizeof(int));
    pbh.failing_modes = (int *)calloc((size_t)n, sizeof(int));
    return pbh;
}

void pbh_result_free(PBHResult *pbh) {
    if (!pbh) return;
    free(pbh->eigenvalues_real); pbh->eigenvalues_real = NULL;
    free(pbh->eigenvalues_imag); pbh->eigenvalues_imag = NULL;
    free(pbh->ranks); pbh->ranks = NULL;
    free(pbh->failing_modes); pbh->failing_modes = NULL;
    pbh->n = 0;
}

ObserverGain observer_gain_alloc(int n, int p) {
    ObserverGain og;
    og.n = n; og.p = p;
    og.L = (double *)calloc((size_t)n * p, sizeof(double));
    og.A_obs = (double *)calloc((size_t)n * n, sizeof(double));
    og.eigs_obs = (double *)calloc((size_t)n * 2, sizeof(double));
    og.is_stable = 0;
    og.is_detectable = 0;
    return og;
}

void observer_gain_free(ObserverGain *og) {
    if (!og) return;
    free(og->L); og->L = NULL;
    free(og->A_obs); og->A_obs = NULL;
    free(og->eigs_obs); og->eigs_obs = NULL;
    og->n = og->p = 0;
}

DetectabilityResult detectability_alloc(int n) {
    DetectabilityResult dr;
    dr.n = n;
    dr.is_detectable = 0;
    dr.is_observable = 0;
    dr.num_unobs_modes = 0;
    dr.num_unstable_unobs = 0;
    dr.unobs_eigs_real = (double *)calloc((size_t)n, sizeof(double));
    dr.unobs_eigs_imag = (double *)calloc((size_t)n, sizeof(double));
    return dr;
}

void detectability_free(DetectabilityResult *dr) {
    if (!dr) return;
    free(dr->unobs_eigs_real); dr->unobs_eigs_real = NULL;
    free(dr->unobs_eigs_imag); dr->unobs_eigs_imag = NULL;
    dr->n = 0;
}

FunctionalObserver func_obs_alloc(int n, int p, int m, int q) {
    FunctionalObserver fo;
    fo.n = n; fo.p = p; fo.m = m; fo.q = q;
    fo.F = (double *)calloc((size_t)q * q, sizeof(double));
    fo.G = (double *)calloc((size_t)q * p, sizeof(double));
    fo.H = (double *)calloc((size_t)q * m, sizeof(double));
    fo.K = (double *)calloc((size_t)q * n, sizeof(double));
    fo.T_obs = (double *)calloc((size_t)q * n, sizeof(double));
    fo.is_valid = 0;
    return fo;
}

void func_obs_free(FunctionalObserver *fo) {
    if (!fo) return;
    free(fo->F); fo->F = NULL;
    free(fo->G); fo->G = NULL;
    free(fo->H); fo->H = NULL;
    free(fo->K); fo->K = NULL;
    free(fo->T_obs); fo->T_obs = NULL;
    fo->n = fo->p = fo->m = fo->q = 0;
}

/* ================================================================
 * L3: Linear Algebra Utilities
 * ================================================================ */

int mat_mul(int m, int n, int k, const double *A, const double *B, double *C) {
    /* C = A * B, where A is m×n, B is n×k, C is m×k
     * All matrices stored column-major:
     *   A[i + j*m] = element at row i, col j
     *   B[i + j*n] = element at row i, col j
     *   C[i + j*m] = element at row i, col j
     */
    if (!A || !B || !C) return -1;
    for (int j = 0; j < k; j++) {
        for (int i = 0; i < m; i++) {
            double sum = 0.0;
            for (int l = 0; l < n; l++) {
                sum += A[i + l*m] * B[l + j*n];
            }
            C[i + j*m] = sum;
        }
    }
    return 0;
}

void mat_transpose(int m, int n, const double *A, double *B) {
    /* B = A^T, A is m×n column-major, B is n×m column-major */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++) {
            B[i + j*n] = A[j + i*m];
        }
    }
}

int qr_decomp_pivot(int m, int n, double *A, double *Q, double *R, int *perm) {
    /* QR decomposition with column pivoting.
     * A is m×n (column-major), decomposed as A[:, perm] = Q * R
     * Returns numerical rank.
     *
     * Algorithm: Modified Gram-Schmidt with column pivoting.
     * Reference: Golub & Van Loan (2013), Algorithm 5.4.1
     */
    int i, j, k;
    double *col_norms = (double *)malloc((size_t)n * sizeof(double));
    double *v = (double *)malloc((size_t)m * sizeof(double));

    if (!col_norms || !v) { free(col_norms); free(v); return 0; }

    /* Initialize permutation and column norms */
    for (j = 0; j < n; j++) {
        perm[j] = j;
        double nrm = 0.0;
        for (i = 0; i < m; i++) {
            double aij = A[i + j*m];
            nrm += aij * aij;
        }
        col_norms[j] = nrm;
    }

    /* Initialize Q as identity */
    for (j = 0; j < m; j++) {
        for (i = 0; i < m; i++) {
            Q[i + j*m] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* Initialize R as zero */
    for (j = 0; j < n; j++)
        for (i = 0; i < n; i++)
            R[i + j*n] = 0.0;

    int rank = 0;
    for (k = 0; k < n && k < m; k++) {
        /* Pivot: find column with largest norm */
        int pivot = k;
        double max_norm = col_norms[k];
        for (j = k+1; j < n; j++) {
            if (col_norms[j] > max_norm) {
                max_norm = col_norms[j];
                pivot = j;
            }
        }

        if (max_norm < 1e-15) break;

        /* Swap */
        if (pivot != k) {
            int tmp_i = perm[k]; perm[k] = perm[pivot]; perm[pivot] = tmp_i;
            double tmp_d = col_norms[k]; col_norms[k] = col_norms[pivot]; col_norms[pivot] = tmp_d;
            for (i = 0; i < m; i++) {
                double tmp = A[i + k*m]; A[i + k*m] = A[i + pivot*m]; A[i + pivot*m] = tmp;
            }
        }

        /* Extract column and compute its norm */
        for (i = 0; i < m; i++) v[i] = A[i + k*m];
        double nrm = sqrt(col_norms[k]);
        if (nrm < OBSV_RANK_TOL) break;
        for (i = 0; i < m; i++) v[i] /= nrm;
        R[k + k*n] = nrm;

        /* Store Q column (thin Q: use first n columns) */
        for (i = 0; i < m; i++) Q[i + k*m] = v[i];

        /* Orthogonalize remaining columns */
        for (j = k+1; j < n; j++) {
            double dot = 0.0;
            for (i = 0; i < m; i++) dot += v[i] * A[i + j*m];
            R[k + j*n] = dot;
            for (i = 0; i < m; i++) A[i + j*m] -= dot * v[i];
            col_norms[j] -= dot * dot;
            if (col_norms[j] < 0.0) col_norms[j] = 0.0;
        }
        rank++;
    }

    free(col_norms);
    free(v);
    return rank;
}

int matrix_rank(int m, int n, const double *A) {
    /* Compute rank via QR with pivoting */
    double *Acopy = (double *)malloc((size_t)m * n * sizeof(double));
    double *Q = (double *)malloc((size_t)m * m * sizeof(double));
    double *R = (double *)malloc((size_t)n * n * sizeof(double));
    int *perm = (int *)malloc((size_t)n * sizeof(int));

    if (!Acopy || !Q || !R || !perm) {
        free(Acopy); free(Q); free(R); free(perm);
        return -1;
    }
    memcpy(Acopy, A, (size_t)m * n * sizeof(double));
    int r = qr_decomp_pivot(m, n, Acopy, Q, R, perm);

    free(Acopy); free(Q); free(R); free(perm);
    return r;
}

int lyapunov_solve(int n, const double *A, const double *Q, double *X) {
    /**
     * Solve A^T X + X A + Q = 0 (continuous Lyapunov equation).
     *
     * Simplified Bartels-Stewart algorithm:
     * 1. Reduce A to real Schur form (upper quasi-triangular)
     *    We use a simple iterative method for small systems.
     * 2. Solve the transformed equation via back-substitution.
     *
     * For small n, we use the Kronecker product method:
     *   (I ⊗ A^T + A^T ⊗ I) vec(X) = -vec(Q)
     * This is O(n^6) but robust for n ≤ 20.
     *
     * Reference: Bartels & Stewart (1972), ACM Trans. Math. Soft.
     */
    int n2 = n * n;
    double *K = (double *)calloc((size_t)n2 * n2, sizeof(double));
    double *b = (double *)calloc((size_t)n2, sizeof(double));

    if (!K || !b) { free(K); free(b); return -1; }

    /* Build Kronecker sum: K = I ⊗ A^T + A^T ⊗ I
     * K[(i*n + p) + (j*n + q) * n2] = δ_{ij}·A[q,p] + δ_{pq}·A[j,i] */
    for (int i = 0; i < n; i++) {
        for (int p = 0; p < n; p++) {
            for (int q = 0; q < n; q++) {
                /* I ⊗ A^T: row = i*n+p, col = i*n+q */
                int row = i*n + p;
                int col = i*n + q;
                K[row + col * n2] += A[q + p*n];
            }
        }
    }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            for (int p = 0; p < n; p++) {
                /* A^T ⊗ I: row = i*n+p, col = j*n+p */
                int row = i*n + p;
                int col = j*n + p;
                K[row + col * n2] += A[j + i*n];
            }
        }
    }

    /* Build RHS: -vec(Q), Q stored column-major */
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            b[i + j*n] = -Q[i + j*n];
        }
    }

    /* Solve via Gaussian elimination */
    int success = linear_solve(n2, K, b, X);

    free(K); free(b);
    return success;
}

int linear_solve(int n, const double *A, const double *b, double *x) {
    /**
     * Solve A x = b via Gaussian elimination with partial pivoting.
     * A is n×n column-major, b is n×1, x is n×1 (output).
     */
    int i, j, k;
    double *Aug = (double *)malloc((size_t)n * (n + 1) * sizeof(double));
    if (!Aug) return -1;

    /* Build augmented matrix */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            Aug[i + j*n] = A[i + j*n];
        }
        Aug[i + n*n] = b[i];
    }

    /* Forward elimination with partial pivoting */
    for (k = 0; k < n; k++) {
        /* Find pivot */
        int pivot = k;
        double max_val = fabs(Aug[k + k*n]);
        for (i = k+1; i < n; i++) {
            double val = fabs(Aug[i + k*n]);
            if (val > max_val) { max_val = val; pivot = i; }
        }
        if (max_val < OBSV_EPS) { free(Aug); return -1; }

        /* Swap rows */
        if (pivot != k) {
            for (j = k; j <= n; j++) {
                double tmp = Aug[k + j*n];
                Aug[k + j*n] = Aug[pivot + j*n];
                Aug[pivot + j*n] = tmp;
            }
        }

        /* Eliminate */
        for (i = k+1; i < n; i++) {
            double factor = Aug[i + k*n] / Aug[k + k*n];
            Aug[i + k*n] = 0.0;
            for (j = k+1; j <= n; j++) {
                Aug[i + j*n] -= factor * Aug[k + j*n];
            }
        }
    }

    /* Back substitution */
    for (i = n-1; i >= 0; i--) {
        double sum = Aug[i + n*n];
        for (j = i+1; j < n; j++) sum -= Aug[i + j*n] * x[j];
        if (fabs(Aug[i + i*n]) < OBSV_EPS) { free(Aug); return -1; }
        x[i] = sum / Aug[i + i*n];
    }

    free(Aug);
    return 1;
}

int mat_inverse(int n, const double *A, double *Ainv) {
    /**
     * Compute A^{-1} by solving A * Ainv = I via Gaussian elimination.
     * Multiple RHS: identity matrix.
     */
    double *aug = (double *)malloc((size_t)n * (2*n) * sizeof(double));
    if (!aug) return -1;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i + j*n] = A[i + j*n];
            aug[i + (j+n)*n] = (i == j) ? 1.0 : 0.0;
        }
    }

    /* Gauss-Jordan elimination */
    for (int k = 0; k < n; k++) {
        /* Pivot */
        int pivot = k;
        double max_val = fabs(aug[k + k*n]);
        for (int i = k+1; i < n; i++) {
            if (fabs(aug[i + k*n]) > max_val) {
                max_val = fabs(aug[i + k*n]);
                pivot = i;
            }
        }
        if (max_val < OBSV_EPS) { free(aug); return -1; }

        if (pivot != k) {
            for (int j = 0; j < 2*n; j++) {
                double tmp = aug[k + j*n];
                aug[k + j*n] = aug[pivot + j*n];
                aug[pivot + j*n] = tmp;
            }
        }

        /* Normalize pivot row */
        double piv_val = aug[k + k*n];
        for (int j = 0; j < 2*n; j++) aug[k + j*n] /= piv_val;

        /* Eliminate other rows */
        for (int i = 0; i < n; i++) {
            if (i == k) continue;
            double factor = aug[i + k*n];
            for (int j = 0; j < 2*n; j++) {
                aug[i + j*n] -= factor * aug[k + j*n];
            }
        }
    }

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Ainv[i + j*n] = aug[i + (j+n)*n];

    free(aug);
    return 1;
}

int eigen_decompose(int n, const double *A, double *eig_real, double *eig_imag) {
    /**
     * Compute eigenvalues via simplified QR algorithm.
     *
     * Uses the basic QR iteration without shifts:
     *   A_0 = A
     *   for k = 0,1,...: A_k = Q_k R_k, A_{k+1} = R_k Q_k
     *
     * Convergence is slow but reliable for small n.
     * For production use, implement Francis double-shift QR.
     */
    int i, j, k;
    double *H = (double *)malloc((size_t)n * n * sizeof(double));
    double *Q = (double *)malloc((size_t)n * n * sizeof(double));
    double *R = (double *)malloc((size_t)n * n * sizeof(double));
    int *perm = (int *)malloc((size_t)n * sizeof(int));

    if (!H || !Q || !R || !perm) {
        free(H); free(Q); free(R); free(perm);
        return -1;
    }

    memcpy(H, A, (size_t)n * n * sizeof(double));

    int max_iter = 200;
    for (int iter = 0; iter < max_iter; iter++) {
        /* QR decomposition of H */
        double *Hcopy = (double *)malloc((size_t)n * n * sizeof(double));
        double *Qfull = (double *)malloc((size_t)n * n * sizeof(double));
        double *Rfull = (double *)malloc((size_t)n * n * sizeof(double));
        if (!Hcopy || !Qfull || !Rfull) {
            free(Hcopy); free(Qfull); free(Rfull);
            break;
        }
        memcpy(Hcopy, H, (size_t)n * n * sizeof(double));
        (void)qr_decomp_pivot(n, n, Hcopy, Qfull, Rfull, perm);

        /* Compute R*Q */
        memset(H, 0, (size_t)n * n * sizeof(double));
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                for (k = 0; k < n; k++) {
                    H[i + j*n] += Rfull[i + k*n] * Qfull[k + j*n];
                }
            }
        }

        /* Check convergence: sub-diagonal elements → 0 */
        double off_diag = 0.0;
        for (i = 1; i < n; i++) {
            double elem = H[i + (i-1)*n];
            off_diag += elem * elem;
        }
        if (sqrt(off_diag) < OBSV_EPS) iter = max_iter; /* converged */

        free(Hcopy); free(Qfull); free(Rfull);
    }

    /* Extract eigenvalues from the quasi-triangular H */
    i = 0;
    while (i < n) {
        if (i < n-1) {
            double sub = H[i+1 + i*n];
            if (fabs(sub) > OBSV_EPS) {
                /* 2×2 block → complex conjugate pair */
                double a = H[i + i*n];
                double b = H[i + (i+1)*n];
                double c = H[i+1 + i*n];
                double d_ii = H[i+1 + (i+1)*n];
                double trace = a + d_ii;
                double det = a * d_ii - b * c;
                double disc = trace * trace - 4.0 * det;
                eig_real[i] = eig_real[i+1] = trace / 2.0;
                if (disc < 0) {
                    eig_imag[i] = sqrt(-disc) / 2.0;
                    eig_imag[i+1] = -eig_imag[i];
                } else {
                    eig_real[i] = (trace + sqrt(disc)) / 2.0;
                    eig_real[i+1] = (trace - sqrt(disc)) / 2.0;
                    eig_imag[i] = eig_imag[i+1] = 0.0;
                }
                i += 2;
                continue;
            }
        }
        /* 1×1 block → real eigenvalue */
        eig_real[i] = H[i + i*n];
        eig_imag[i] = 0.0;
        i++;
    }

    free(H); free(Q); free(R); free(perm);
    return max_iter;
}

int svd_decompose(int m, int n, const double *A, double *S,
                  double *U, double *Vt) {
    /**
     * Simplified SVD via the power method on A^T A (for small systems).
     *
     * Computes S = singular values, U = left singular vectors,
     * Vt = right singular vectors transposed.
     *
     * For each singular value, uses power iteration to find the
     * eigenvector of A^T A, then deflates.
     */
    int min_dim = (m < n) ? m : n;
    double *ATA = (double *)calloc((size_t)n * n, sizeof(double));
    double *work = (double *)malloc((size_t)n * sizeof(double));
    if (!ATA || !work) { free(ATA); free(work); return -1; }

    /* ATA = A^T * A, n×n */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < m; k++) {
                sum += A[k + i*m] * A[k + j*m];
            }
            ATA[i + j*n] = sum;
        }
    }

    /* Power iteration for each singular vector */
    for (int sv = 0; sv < min_dim && sv < n; sv++) {
        /* Initialize random-ish nonzero vector */
        for (int i = 0; i < n; i++) work[i] = (double)((i * 1234567 + sv * 78901 + 1) % 9973 + 1) / 9974.0;

        /* Power iteration: v_{k+1} = ATA * v_k / ||ATA * v_k|| */
        for (int iter = 0; iter < 50; iter++) {
            double *v_new = (double *)calloc((size_t)n, sizeof(double));
            if (!v_new) break;
            for (int i = 0; i < n; i++) {
                double sum = 0.0;
                for (int j = 0; j < n; j++) sum += ATA[i + j*n] * work[j];
                v_new[i] = sum;
            }
            /* Deflate: subtract projection onto previous V columns */
            for (int p = 0; p < sv; p++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++) dot += v_new[i] * Vt[p + i*n];
                for (int i = 0; i < n; i++) v_new[i] -= dot * Vt[p + i*n];
            }
            double nrm = 0.0;
            for (int i = 0; i < n; i++) nrm += v_new[i] * v_new[i];
            if (nrm < OBSV_EPS * OBSV_EPS) { free(v_new); break; }
            nrm = sqrt(nrm);
            for (int i = 0; i < n; i++) work[i] = v_new[i] / nrm;
            free(v_new);
        }

        /* Normalize and store in Vt */
        double nrm = 0.0;
        for (int i = 0; i < n; i++) nrm += work[i] * work[i];
        if (nrm < OBSV_EPS) {
            S[sv] = 0.0;
            for (int i = 0; i < n; i++) Vt[sv + i*n] = 0.0;
            for (int i = 0; i < m; i++) U[i + sv*m] = 0.0;
            continue;
        }
        nrm = sqrt(nrm);
        for (int i = 0; i < n; i++) Vt[sv + i*n] = work[i] / nrm;

        /* Compute singular value: σ = ||A v|| */
        double *Av = (double *)calloc((size_t)m, sizeof(double));
        if (Av) {
            for (int i = 0; i < m; i++) {
                double sum = 0.0;
                for (int j = 0; j < n; j++) sum += A[i + j*m] * Vt[sv + j*n];
                Av[i] = sum;
            }
            double sigma = 0.0;
            for (int i = 0; i < m; i++) sigma += Av[i] * Av[i];
            sigma = sqrt(sigma);
            S[sv] = sigma;

            /* U column = A v / σ */
            if (sigma > OBSV_EPS) {
                for (int i = 0; i < m; i++) U[i + sv*m] = Av[i] / sigma;
            }
            free(Av);
        }
    }

    free(ATA); free(work);
    return min_dim;
}

double frobenius_norm(int m, int n, const double *A) {
    double sum = 0.0;
    for (int i = 0; i < m * n; i++) sum += A[i] * A[i];
    return sqrt(sum);
}

int gram_schmidt(int m, int n, double *A) {
    /**
     * Modified Gram-Schmidt orthonormalization.
     * A is m×n column-major, modified in-place.
     * Returns rank (number of linearly independent columns).
     */
    int rank = 0;
    double *v = (double *)malloc((size_t)m * sizeof(double));
    if (!v) return 0;

    for (int k = 0; k < n && k < m; k++) {
        /* Copy column */
        for (int i = 0; i < m; i++) v[i] = A[i + k*m];

        /* Subtract projection onto previous vectors */
        for (int j = 0; j < k; j++) {
            double dot = 0.0;
            for (int i = 0; i < m; i++) dot += A[i + j*m] * v[i];
            for (int i = 0; i < m; i++) v[i] -= dot * A[i + j*m];
        }

        /* Normalize */
        double nrm = 0.0;
        for (int i = 0; i < m; i++) nrm += v[i] * v[i];
        nrm = sqrt(nrm);

        if (nrm > OBSV_RANK_TOL) {
            for (int i = 0; i < m; i++) A[i + k*m] = v[i] / nrm;
            rank++;
        } else {
            for (int i = 0; i < m; i++) A[i + k*m] = 0.0;
        }
    }

    free(v);
    return rank;
}

int nullspace_basis(int m, int n, const double *A, double *nullspace) {
    /**
     * Compute nullspace basis via SVD.
     * nullspace: n × (n-rank), column-major, columns are basis vectors.
     */
    int min_dim = (m < n) ? m : n;
    double *Acopy = (double *)malloc((size_t)m * n * sizeof(double));
    double *S = (double *)malloc((size_t)min_dim * sizeof(double));
    double *U = (double *)malloc((size_t)m * m * sizeof(double));
    double *Vt = (double *)malloc((size_t)n * n * sizeof(double));

    if (!Acopy || !S || !U || !Vt) {
        free(Acopy); free(S); free(U); free(Vt);
        return -1;
    }

    memcpy(Acopy, A, (size_t)m * n * sizeof(double));
    svd_decompose(m, n, Acopy, S, U, Vt);

    /* Determine rank */
    int rank = 0;
    for (int i = 0; i < min_dim; i++) {
        if (S[i] > OBSV_RANK_TOL) rank++;
    }

    /* Nullspace = last n-rank columns of V (Vt rows are V columns) */
    int null_dim = n - rank;
    if (null_dim > 0 && nullspace) {
        for (int j = 0; j < null_dim; j++) {
            for (int i = 0; i < n; i++) {
                /* V[:, rank+j] = Vt[rank+j, :]^T */
                nullspace[i + j*n] = Vt[rank + j + i*n];
            }
        }
    }

    free(Acopy); free(S); free(U); free(Vt);
    return null_dim;
}

/* ================================================================
 * L2: Basic State-Space Utilities
 * ================================================================ */

void ss_print(const StateSpace *ss) {
    if (!ss) { printf("NULL StateSpace\n"); return; }
    printf("StateSpace: n=%d, m=%d, p=%d\n", ss->n, ss->m, ss->p);

    printf("A (%dx%d):\n", ss->n, ss->n);
    for (int i = 0; i < ss->n; i++) {
        printf("  ");
        for (int j = 0; j < ss->n; j++)
            printf("%8.4f ", ss->A[i + j*ss->n]);
        printf("\n");
    }

    printf("B (%dx%d):\n", ss->n, ss->m);
    for (int i = 0; i < ss->n; i++) {
        printf("  ");
        for (int j = 0; j < ss->m; j++)
            printf("%8.4f ", ss->B[i + j*ss->m]);
        printf("\n");
    }

    printf("C (%dx%d):\n", ss->p, ss->n);
    for (int i = 0; i < ss->p; i++) {
        printf("  ");
        for (int j = 0; j < ss->n; j++)
            printf("%8.4f ", ss->C[i + j*ss->p]);
        printf("\n");
    }
}

StateSpace ss_copy(const StateSpace *ss) {
    StateSpace cp = ss_alloc(ss->n, ss->m, ss->p);
    memcpy(cp.A, ss->A, (size_t)ss->n * ss->n * sizeof(double));
    memcpy(cp.B, ss->B, (size_t)ss->n * ss->m * sizeof(double));
    memcpy(cp.C, ss->C, (size_t)ss->p * ss->n * sizeof(double));
    memcpy(cp.D, ss->D, (size_t)ss->p * ss->m * sizeof(double));
    return cp;
}

void ss_set_identity(StateSpace *ss) {
    for (int i = 0; i < ss->n * ss->n; i++) ss->A[i] = 0.0;
    for (int i = 0; i < ss->n; i++) ss->A[i + i*ss->n] = 1.0;
}

StateSpace tf_to_ss_companion(int n, const double *num, const double *den) {
    /**
     * Build observable canonical form (companion form).
     *
     * For G(s) = (b_0 s^{n-1} + ... + b_{n-1}) / (s^n + a_1 s^{n-1} + ... + a_n):
     *
     * A = [-a_1  1  0  ...  0 ]
     *     [-a_2  0  1  ...  0 ]
     *     [...           ...  ]
     *     [-a_n  0  0  ...  0 ]
     *
     * B = [b_0; b_1; ...; b_{n-1}]
     * C = [1 0 ... 0]
     */
    StateSpace ss = ss_alloc(n, 1, 1);

    /* Build A in observable canonical form */
    for (int i = 0; i < n; i++) {
        ss.A[i + 0*ss.n] = -den[i+1]; /* first column = -a_i */
        if (i < n-1) ss.A[i + (i+1)*ss.n] = 1.0; /* super-diagonal */
    }

    /* B */
    for (int i = 0; i < n; i++) ss.B[i] = num[i];

    /* C = [1 0 ... 0] */
    ss.C[0] = 1.0;

    return ss;
}

StateSpace ss_diag(int n, const double *poles) {
    /**
     * Build diagonal state-space with specified poles.
     * A = diag(poles[0], ..., poles[n-1])
     * B = [1; 1; ...; 1]
     * C = [1 1 ... 1]
     */
    StateSpace ss = ss_alloc(n, 1, 1);
    for (int i = 0; i < n; i++) ss.A[i + i*ss.n] = poles[i];
    for (int i = 0; i < n; i++) ss.B[i] = 1.0;
    for (int i = 0; i < n; i++) ss.C[i] = 1.0;
    return ss;
}

int controllability_rank(const StateSpace *ss) {
    /**
     * Compute the rank of the controllability matrix Ctr = [B AB ... A^{n-1}B].
     * Used for duality verification.
     *
     * Ctr ∈ R^{n × n*m}, stored column-major.
     */
    int n = ss->n, m = ss->m;
    double *Ctr = (double *)calloc((size_t)n * n * m, sizeof(double));
    double *Apow = (double *)malloc((size_t)n * n * sizeof(double));

    if (!Ctr || !Apow) { free(Ctr); free(Apow); return -1; }

    /* First block: B */
    for (int j = 0; j < m; j++)
        for (int i = 0; i < n; i++)
            Ctr[i + j*n] = ss->B[i + j*n];

    /* Identity */
    for (int i = 0; i < n*n; i++) Apow[i] = (i % (n+1) == 0) ? 1.0 : 0.0;

    /* A^k * B blocks */
    for (int k = 1; k < n; k++) {
        /* Apow = A^k */
        double *Atemp = (double *)calloc((size_t)n * n, sizeof(double));
        if (!Atemp) break;
        mat_mul(n, n, n, ss->A, Apow, Atemp);
        memcpy(Apow, Atemp, (size_t)n * n * sizeof(double));
        free(Atemp);

        for (int j = 0; j < m; j++) {
            for (int i = 0; i < n; i++) {
                double sum = 0.0;
                for (int l = 0; l < n; l++) sum += Apow[i + l*n] * ss->B[l + j*n];
                Ctr[i + (k*m + j)*n] = sum;
            }
        }
    }

    int rank = matrix_rank(n, n * m, Ctr);
    free(Ctr); free(Apow);
    return rank;
}
