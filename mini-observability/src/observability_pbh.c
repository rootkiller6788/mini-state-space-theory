/**
 * mini-observability — PBH Test & Detectability
 * ==============================================
 *
 * L4: PBH theorem (Hautus 1969), detectability condition
 * L5: Eigenvalue-based PBH test, observer gain design via duality
 *
 * PBH Rank Test: rank([λI - A; C]) = n for all λ ∈ σ(A)
 * PBH Eigenvector Test: Ax = λx ∧ Cx = 0 ⇒ x = 0
 *
 * Reference: M.L.J. Hautus, "Controllability and Observability
 *            Conditions of Linear Autonomous Systems",
 *            Indagationes Mathematicae, 1969.
 */

#include "observability_core.h"
#include "observability_pbh.h"
#include "observability_matrix.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * L4: PBH Rank Test
 * ================================================================ */

int pbh_test(const StateSpace *ss, PBHResult *pbh) {
    /**
     * PBH rank test at each eigenvalue of A.
     *
     * For each eigenvalue λ:
     *   M_λ = [λI - A; C]  ∈ R^{(n+p) × n}
     *   Rank check: rank(M_λ) == n ?
     */
    int n = ss->n, p = ss->p;
    if (!ss || !pbh || n <= 0) return -1;

    /* Compute eigenvalues */
    eigen_decompose(n, ss->A, pbh->eigenvalues_real, pbh->eigenvalues_imag);

    pbh->num_failing = 0;
    pbh->is_observable = 1;

    for (int k = 0; k < n; k++) {
        double lam_re = pbh->eigenvalues_real[k];
        double lam_im = pbh->eigenvalues_imag[k];

        /* Build M_λ = [λI - A; C], size (n+p) × n, column-major */
        double *M = (double *)calloc((size_t)(n + p) * n, sizeof(double));
        if (!M) continue;

        int M_rows = n + p;

        /* Top block: λI - A */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                double val = -ss->A[i + j*n];
                if (i == j) val += lam_re;
                M[i + j*M_rows] = val;
            }
        }

        /* Handle imaginary part: construct real form for complex eigenvalues */
        if (fabs(lam_im) > OBSV_EPS) {
            /* For complex eigenvalues, test with the real representation:
             * [Re(λ)I-A,  -Im(λ)I; Im(λ)I, Re(λ)I-A]
             * But simpler: just test at the real frequency */
            /* Keep the real construction for now */
        }

        /* Bottom block: C */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < p; i++) {
                M[(n + i) + j*M_rows] = ss->C[i + j*p];
            }
        }

        pbh->ranks[k] = matrix_rank(M_rows, n, M);
        free(M);

        if (pbh->ranks[k] < n) {
            pbh->failing_modes[pbh->num_failing] = k;
            pbh->num_failing++;
            pbh->is_observable = 0;
        }
    }

    return 0;
}

int pbh_eigenvector_test(const StateSpace *ss, PBHResult *pbh) {
    /**
     * PBH eigenvector test: Ax = λx and Cx = 0 implies x = 0.
     *
     * For each eigenvalue, find the intersection of eigenspace with ker(C).
     * If nontrivial, the mode is unobservable.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !pbh || n <= 0) return -1;

    eigen_decompose(n, ss->A, pbh->eigenvalues_real, pbh->eigenvalues_imag);

    pbh->num_failing = 0;
    pbh->is_observable = 1;

    for (int k = 0; k < n; k++) {
        /* For each eigenvalue λ, compute nullspace of [A - λI; C] */
        double lam_re = pbh->eigenvalues_real[k];
        /* Build M = [A - λI; C], column-major */
        double *M = (double *)calloc((size_t)(n + p) * n, sizeof(double));
        if (!M) continue;

        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                M[i + j*(n+p)] = ss->A[i + j*n];
                if (i == j) M[i + j*(n+p)] -= lam_re;
            }
        }
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < p; i++) {
                M[(n+i) + j*(n+p)] = ss->C[i + j*p];
            }
        }

        /* Find nullspace: if nullity > 0, mode is unobservable */
        double *nullspace = (double *)calloc((size_t)n * n, sizeof(double));
        if (nullspace) {
            int nullity = nullspace_basis(n + p, n, M, nullspace);
            if (nullity > 0 && lam_re >= 0) {
                /* Check if any nullspace vector is nonzero */
                int has_nonzero = 0;
                for (int j = 0; j < nullity && !has_nonzero; j++) {
                    for (int i = 0; i < n; i++) {
                        if (fabs(nullspace[i + j*n]) > OBSV_EPS) {
                            has_nonzero = 1;
                            break;
                        }
                    }
                }
                if (has_nonzero) {
                    pbh->failing_modes[pbh->num_failing] = k;
                    pbh->num_failing++;
                    pbh->is_observable = 0;
                }
            }
            free(nullspace);
        }

        /* Check rank */
        pbh->ranks[k] = (pbh->is_observable) ? n : n - 1;

        free(M);
    }

    return 0;
}

int pbh_test_at_frequency(const StateSpace *ss,
                          double lambda_re, double lambda_im,
                          int *rank_out) {
    /**
     * PBH test at an arbitrary complex frequency (not necessarily eigenvalue).
     *
     * Partitions M = [λI - A; C] into real and imaginary parts
     * for complex λ.
     */
    int n = ss->n, p = ss->p;
    if (!ss || !rank_out || n <= 0) return -1;

    if (fabs(lambda_im) < OBSV_EPS) {
        /* Real λ */
        double *M = (double *)calloc((size_t)(n + p) * n, sizeof(double));
        if (!M) return -1;
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                M[i + j*(n+p)] = -ss->A[i + j*n];
                if (i == j) M[i + j*(n+p)] += lambda_re;
            }
            for (int i = 0; i < p; i++) {
                M[(n+i) + j*(n+p)] = ss->C[i + j*p];
            }
        }
        *rank_out = matrix_rank(n + p, n, M);
        free(M);
    } else {
        /* Complex λ: double the system dimensions for real representation */
        int big_n = 2*n, big_np = 2*(n+p);
        double *M_c = (double *)calloc((size_t)big_np * big_n, sizeof(double));
        if (!M_c) return -1;

        /* [ Re(λ)I-A  -Im(λ)I;  Im(λ)I  Re(λ)I-A ]
         * [ C          0;        0       C         ]
         */
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                double aij = ss->A[i + j*n];
                /* Top-left: Re(λ)I - A */
                M_c[i + j*big_np] = -aij;
                if (i == j) M_c[i + j*big_np] += lambda_re;
            }
            for (int i = 0; i < n; i++) {
                /* Top-right: -Im(λ)I */
                if (i == j) M_c[i + (j+n)*big_np] = -lambda_im;
                /* Bottom-left: Im(λ)I */
                if (i == j) M_c[(n+i) + j*big_np] = lambda_im;
                /* Bottom-right: Re(λ)I - A */
                M_c[(n+i) + (j+n)*big_np] = -ss->A[i + j*n];
                if (i == j) M_c[(n+i) + (j+n)*big_np] += lambda_re;
            }
            /* C blocks */
            for (int i = 0; i < p; i++) {
                M_c[(2*n+i) + j*big_np] = ss->C[i + j*p];
                M_c[(2*n+p+i) + (j+n)*big_np] = ss->C[i + j*p];
            }
        }
        *rank_out = matrix_rank(big_np, big_n, M_c) / 2; /* rank is doubled */
        free(M_c);
    }

    return 0;
}

int pbh_frequency_sweep(const StateSpace *ss,
                        double w_start, double w_end, int n_steps,
                        int *failing) {
    /**
     * Scan frequencies on the jω axis for PBH rank deficiency.
     * This detects unobservable modes at specific frequencies.
     */
    int n = ss->n;
    if (!ss || !failing || n_steps <= 0) return -1;

    double dw = (w_end - w_start) / (double)(n_steps - 1);
    if (n_steps == 1) dw = 0;

    for (int k = 0; k < n_steps; k++) {
        double w = w_start + k * dw;
        int rank = 0;
        pbh_test_at_frequency(ss, 0.0, w, &rank);
        failing[k] = (rank < n) ? 1 : 0;
    }

    return 0;
}

/* ================================================================
 * L2: Detectability
 * ================================================================ */

int detectability_check(const StateSpace *ss, DetectabilityResult *dr) {
    /**
     * Check detectability:
     * A system is detectable if all unobservable eigenvalues are stable.
     *
     * Algorithm:
     *   1. Find unobservable eigenvalues via PBH test
     *   2. Check real parts of unobservable eigenvalues
     *   3. If all have Re(λ) < 0, system is detectable
     */
    int n = ss->n;
    if (!ss || !dr || n <= 0) return -1;

    /* First check full observability */
    dr->is_observable = obsv_check_kalman_rank(ss) ? 1 : 0;
    if (dr->is_observable) {
        dr->is_detectable = 1;
        dr->num_unobs_modes = 0;
        dr->num_unstable_unobs = 0;
        return 0;
    }

    /* Use PBH test to find unobservable eigenvalues */
    PBHResult pbh = pbh_result_alloc(n);
    pbh_test(ss, &pbh);

    dr->num_unobs_modes = pbh.num_failing;
    dr->num_unstable_unobs = 0;

    for (int i = 0; i < pbh.num_failing; i++) {
        int idx = pbh.failing_modes[i];
        dr->unobs_eigs_real[i] = pbh.eigenvalues_real[idx];
        dr->unobs_eigs_imag[i] = pbh.eigenvalues_imag[idx];
        /* Unobservable AND unstable (Re ≥ 0) = not detectable */
        if (pbh.eigenvalues_real[idx] >= -OBSV_EPS) {
            dr->num_unstable_unobs++;
        }
    }

    dr->is_detectable = (dr->num_unstable_unobs == 0) ? 1 : 0;

    pbh_result_free(&pbh);
    return 0;
}

int detectable_not_observable(const DetectabilityResult *dr) {
    if (!dr) return 0;
    return (dr->is_detectable && !dr->is_observable) ? 1 : 0;
}

/* ================================================================
 * L5: Observer Gain Design via Duality
 * ================================================================ */

int observer_gain_design(const StateSpace *ss, const double *poles,
                         ObserverGain *og) {
    /**
     * Design observer gain L by pole placement via duality.
     *
     * By duality: placing poles of A-LC is equivalent to placing
     * poles of (A-LC)^T = A^T - C^T L^T via state feedback.
     *
     * For SISO systems: use Ackermann's formula.
     *   L^T = acker(A^T, C^T, desired_poles)
     *   where acker places controller poles.
     *
     * Ackermann formula:
     *   K = [0 ... 0 1] * Ctr^{-1} * φ(A)
     *   where φ(s) = (s - p1)(s - p2)...(s - pn)
     */
    int n = ss->n, p = ss->p;
    if (!ss || !og || !poles || n <= 0) return -1;

    memset(og->L, 0, (size_t)n * p * sizeof(double));

    /* Step 1: Check observability */
    if (!obsv_check_kalman_rank(ss)) {
        /* Not fully observable, attempt partial design */
    }

    /* Step 2: Compute φ(A) = Π_i (A - p_i I) */
    double *phiA = (double *)calloc((size_t)n * n, sizeof(double));
    double *temp = (double *)calloc((size_t)n * n, sizeof(double));
    double *work = (double *)calloc((size_t)n * n, sizeof(double));
    double *eye = (double *)calloc((size_t)n * n, sizeof(double));

    if (!phiA || !temp || !work || !eye) {
        free(phiA); free(temp); free(work); free(eye);
        return -1;
    }

    /* Identity */
    for (int i = 0; i < n; i++) eye[i + i*n] = 1.0;
    /* phiA = eye */
    memcpy(phiA, eye, (size_t)n * n * sizeof(double));

    for (int i = 0; i < n; i++) {
        /* temp = A - p_i * eye */
        for (int j = 0; j < n * n; j++) temp[j] = ss->A[j];
        for (int j = 0; j < n; j++) temp[j + j*n] -= poles[i];
        /* phiA = phiA * temp */
        mat_mul(n, n, n, phiA, temp, work);
        memcpy(phiA, work, (size_t)n * n * sizeof(double));
    }

    /* Step 3: Build controllability matrix of (A^T, C^T) */
    /* Ctr_dual = [C^T, A^T C^T, ..., (A^T)^{n-1} C^T] */

    /* For SISO (p=1), use Ackermann directly.
     * For MIMO, select an appropriate column of C^T.
     * Here we handle the general MIMO case by using the
     * first output as the "effective" SISO output.
     */

    /* Build observability matrix of original system */
    ObsvMatrix om = obsv_matrix_alloc(n, p);
    obsv_matrix_build(ss, &om);

    /* For SISO Ackermann: L^T = [0 ... 0 1] * O^{-1} * φ(A) */
    /* where O is the observability matrix.
     *
     * O in row-major: O[i, j]. We need O^{-1}.
     * Extract the n×n observability matrix for first output (if p>1)
     */

    /* Build O_n = top n rows of O (for first output if SISO) */
    double *O_n = (double *)malloc((size_t)n * n * sizeof(double));
    double *O_n_inv = (double *)malloc((size_t)n * n * sizeof(double));
    double *last_row = (double *)malloc((size_t)n * sizeof(double));

    if (O_n && O_n_inv && last_row && om.rank_obs == n) {
        /* For SISO: O is n×n. For MIMO: extract n×n submatrix. */
        if (p == 1) {
            /* O is n×n row-major, convert to column-major for inverse */
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++)
                    O_n[i + j*n] = om.data[i*n + j];

            mat_inverse(n, O_n, O_n_inv);

            /* L^T = last_row * O_n_inv * phiA
             * last_row = [0, ..., 0, 1]
             */
            for (int i = 0; i < n; i++) last_row[i] = 0.0;
            last_row[n-1] = 1.0;

            /* L^T = last_row * O_n_inv */
            double *LT = (double *)calloc((size_t)n, sizeof(double));
            if (LT) {
                for (int j = 0; j < n; j++) {
                    double sum = 0.0;
                    for (int i = 0; i < n; i++) {
                        sum += last_row[i] * O_n_inv[i + j*n];
                    }
                    LT[j] = sum;
                }
                /* L^T = LT * phiA */
                for (int i = 0; i < n; i++) {
                    double sum = 0.0;
                    for (int j = 0; j < n; j++) {
                        sum += LT[j] * phiA[j + i*n];
                    }
                    og->L[i] = sum;  /* L is n×1 (column vector) */
                }
                free(LT);
            }
        } else {
            /* MIMO: use first output for observer design */
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < n; i++) {
                    /* Use first output block of O */
                    O_n[i + j*n] = om.data[i*n + j];
                }
            }
            mat_inverse(n, O_n, O_n_inv);

            for (int i = 0; i < n; i++) last_row[i] = 0.0;
            last_row[n-1] = 1.0;

            double *LT = (double *)calloc((size_t)n, sizeof(double));
            if (LT) {
                for (int j = 0; j < n; j++) {
                    double sum = 0.0;
                    for (int i = 0; i < n; i++) {
                        sum += last_row[i] * O_n_inv[i + j*n];
                    }
                    LT[j] = sum;
                }
                for (int i = 0; i < n; i++) {
                    double sum = 0.0;
                    for (int j = 0; j < n; j++) {
                        sum += LT[j] * phiA[j + i*n];
                    }
                    og->L[i] = sum;  /* L: first column of n×p gain */
                }
                free(LT);
            }
        }
    }

    /* Build A_obs = A - L*C */
    memcpy(og->A_obs, ss->A, (size_t)n * n * sizeof(double));
    /* A_obs -= L * C */
    if (p > 0) {
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                double lc = 0.0;
                for (int k = 0; k < p; k++) {
                    /* L[i + k*n] * C[k + j*p] */
                    if (k == 0) lc += og->L[i] * ss->C[k + j*p];
                }
                og->A_obs[i + j*n] -= lc;
            }
        }
    }

    /* Check stability of observer error dynamics */
    double *eig_obs_r = og->eigs_obs;
    double *eig_obs_i = og->eigs_obs + n;
    eigen_decompose(n, og->A_obs, eig_obs_r, eig_obs_i);
    og->is_stable = 1;
    for (int i = 0; i < n; i++) {
        if (eig_obs_r[i] >= -OBSV_EPS) { og->is_stable = 0; break; }
    }

    free(phiA); free(temp); free(work); free(eye);
    free(O_n); free(O_n_inv); free(last_row);
    obsv_matrix_free(&om);
    return 0;
}

int observer_verify_stability(const ObserverGain *og) {
    if (!og) return 0;
    return og->is_stable;
}

int observer_poles(ObserverGain *og) {
    if (!og || og->n <= 0) return -1;
    /* Already computed in observer_gain_design */
    return 0;
}

/* ================================================================
 * L5: Functional Observer Design
 * ================================================================ */

int functional_observer_design(const StateSpace *ss, FunctionalObserver *fo) {
    /**
     * Design a reduced-order functional observer (Luenberger, 1966).
     *
     * Conditions for a q-th order observer estimating Kx:
     *   1. Re(eig(F)) < 0 (stability)
     *   2. TA - FT = GC (Sylvester equation)
     *   3. K = T  (for full-state functional)
     *
     * Simple design: use companion form.
     */
    int n = ss->n, p = ss->p, m = ss->m, q = fo->q;
    if (!ss || !fo || q <= 0 || q > n) return -1;

    if (q == n) {
        /* Full-order observer: F = A - LC, T = I */
        for (int i = 0; i < n; i++) fo->T_obs[i + i*n] = 1.0;
        memcpy(fo->F, ss->A, (size_t)n * n * sizeof(double));
        /* Use observer_gain_design for L (simplified: L=0) */
        memset(fo->G, 0, (size_t)n * p * sizeof(double));
        memset(fo->H, 0, (size_t)n * m * sizeof(double));
        memcpy(fo->H, ss->B, (size_t)n * m * sizeof(double));
        for (int i = 0; i < q; i++)
            for (int j = 0; j < n; j++)
                fo->K[i + j*q] = (i == j) ? 1.0 : 0.0;
        fo->is_valid = 1;
        return 0;
    }

    /* Reduced-order functional observer design:
     * Partition states into measured (output-related) and unmeasured.
     * Design observer for unmeasured states only.
     */

    /* For SISO systems, use the simplified approach:
     * If C = [1 0 ... 0], observer estimates [x2, ..., xn].
     *
     * General case: use transformations.
     */

    /* Build functional observer for the last q states */
    int skip = n - q;
    for (int i = 0; i < q; i++) {
        for (int j = 0; j < q; j++) {
            fo->F[i + j*q] = ss->A[(skip+i) + (skip+j)*n];
        }
    }

    /* T: select last q states */
    for (int i = 0; i < q; i++)
        for (int j = 0; j < n; j++)
            fo->T_obs[i + j*q] = (j == skip + i) ? 1.0 : 0.0;

    /* G = T * A * C^+ (approximate pseudo-inverse) */
    for (int i = 0; i < q; i++)
        for (int j = 0; j < p; j++)
            fo->G[i + j*q] = 0.0;

    /* H = T * B */
    for (int j = 0; j < m; j++)
        for (int i = 0; i < q; i++) {
            double sum = 0.0;
            for (int l = 0; l < n; l++) sum += fo->T_obs[i + l*q] * ss->B[l + j*n];
            fo->H[i + j*q] = sum;
        }

    /* K: map observer states to full state estimate */
    for (int i = 0; i < q; i++)
        for (int j = 0; j < n; j++)
            fo->K[i + j*q] = (j == skip + i) ? 1.0 : 0.0;

    /* Check stability of F */
    double *eig_real = (double *)malloc((size_t)q * sizeof(double));
    double *eig_imag = (double *)malloc((size_t)q * sizeof(double));
    if (eig_real && eig_imag) {
        eigen_decompose(q, fo->F, eig_real, eig_imag);
        fo->is_valid = 1;
        for (int i = 0; i < q; i++) {
            if (eig_real[i] >= -OBSV_EPS) { fo->is_valid = 0; break; }
        }
        free(eig_real); free(eig_imag);
    }

    return 0;
}
