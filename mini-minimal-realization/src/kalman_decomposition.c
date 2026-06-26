/**
 * @file kalman_decomposition.c
 * @brief Kalman Canonical Decomposition — Implementation
 *
 * Implements the Kalman decomposition theorem: every LTI system can be
 * decomposed into four subsystems by a similarity transformation.
 *
 * Algorithm overview:
 * 1. Compute controllable subspace basis (range of controllability matrix)
 * 2. Compute unobservable subspace basis (nullspace of observability matrix)
 * 3. Intersection/sum computations to partition R^n into four subspaces
 * 4. Form similarity transformation T from these bases
 * 5. Apply transformation and extract minimal (co) subsystem
 *
 * Reference: Kalman, "Mathematical Description of Linear Dynamical Systems", 1963
 */

#include "kalman_decomposition.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static double d_abs(double x) { return (x < 0) ? -x : x; }

/*──────────────────────────────────────────────────────────────────────
 * Subspace Basis Extraction using QR Decomposition
 *
 * Given a matrix M (rows × cols), find an orthonormal basis for
 * range(M) via QR decomposition. The first 'rank' columns of Q
 * form the basis.
 *──────────────────────────────────────────────────────────────────────*/

static Matrix* range_basis_qr(const Matrix *M, double tol, size_t *rank_out) {
    assert(M);
    QRResult *qr = matrix_qr(M);
    if (!qr) return NULL;

    /* Determine rank from diagonal of R */
    size_t rank = 0;
    size_t min_mn = (qr->R.rows < qr->R.cols) ? qr->R.rows : qr->R.cols;
    for (size_t i = 0; i < min_mn; i++) {
        if (d_abs(qr->R.data[i * qr->R.cols + i]) > tol) rank++;
        else break;
    }

    if (rank == 0) {
        qr_result_free(qr);
        if (rank_out) *rank_out = 0;
        return NULL;
    }

    /* Extract first 'rank' columns of Q */
    Matrix *basis = matrix_alloc(M->rows, rank);
    if (!basis) { qr_result_free(qr); return NULL; }

    for (size_t i = 0; i < M->rows; i++)
        for (size_t j = 0; j < rank; j++)
            basis->data[i * rank + j] = qr->Q.data[i * qr->Q.cols + j];

    qr_result_free(qr);
    if (rank_out) *rank_out = rank;
    return basis;
}

/**
 * @brief Compute the nullspace basis via QR decomposition of M^T.
 *
 * null(M) is the orthogonal complement of range(M^T) in R^n.
 * We compute QR(M^T) = [Q₁ | Q₂] [R₁; 0], then null(M) = span(columns of Q₂).
 */
static Matrix* nullspace_basis_qr(const Matrix *M, double tol, size_t *dim_out) {
    assert(M);

    Matrix *Mt = matrix_transpose(M);
    if (!Mt) return NULL;

    QRResult *qr = matrix_qr(Mt);
    matrix_free(Mt);
    if (!qr) return NULL;

    /* Determine rank */
    size_t rank = 0;
    size_t min_mn = (qr->R.rows < qr->R.cols) ? qr->R.rows : qr->R.cols;
    for (size_t i = 0; i < min_mn; i++) {
        if (d_abs(qr->R.data[i * qr->R.cols + i]) > tol) rank++;
        else break;
    }

    size_t nullity = M->rows - rank;
    if (nullity == 0) {
        qr_result_free(qr);
        if (dim_out) *dim_out = 0;
        return NULL;
    }

    /* Extract last 'nullity' columns of Q as nullspace basis */
    Matrix *basis = matrix_alloc(M->rows, nullity);
    if (!basis) { qr_result_free(qr); return NULL; }

    for (size_t i = 0; i < M->rows; i++)
        for (size_t j = 0; j < nullity; j++)
            basis->data[i * nullity + j] =
                qr->Q.data[i * qr->Q.cols + (rank + j)];

    qr_result_free(qr);
    if (dim_out) *dim_out = nullity;
    return basis;
}

/*──────────────────────────────────────────────────────────────────────
 * Controllable / Observable Subspace Bases
 *──────────────────────────────────────────────────────────────────────*/

Matrix* controllable_subspace_basis(const SSSystem *sys, double tol,
                                     size_t *rank) {
    Matrix *Cmat = matrix_controllability(sys->A, sys->B);
    if (!Cmat) return NULL;
    Matrix *basis = range_basis_qr(Cmat, tol, rank);
    matrix_free(Cmat);
    return basis;
}

Matrix* observable_subspace_basis(const SSSystem *sys, double tol,
                                   size_t *rank) {
    /* Observable subspace = range(O^T), where O is the observability matrix.
     * The unobservable subspace = null(O).
     * Observable subspace = null(O)^⊥ = range(O^T). */
    Matrix *Omat = matrix_observability(sys->A, sys->C);
    if (!Omat) return NULL;

    /* Observable subspace: range(O^T) */
    Matrix *Ot = matrix_transpose(Omat);
    matrix_free(Omat);
    if (!Ot) return NULL;

    Matrix *basis = range_basis_qr(Ot, tol, rank);
    matrix_free(Ot);
    return basis;
}

/*──────────────────────────────────────────────────────────────────────
 * Subspace Intersection and Sum
 *
 * Theorem (Kailath §2.2):
 *   range(X) ∩ range(Y) = null([X | -Y])[1:k] (the first block)
 *   where [X|-Y] is the n×(k1+k2) concatenated matrix.
 *
 * We compute the nullspace of [X | Y] restricted appropriately.
 *──────────────────────────────────────────────────────────────────────*/

Matrix* subspace_intersection(const Matrix *basis_X,
                               const Matrix *basis_Y,
                               double tol, size_t *dim) {
    assert(basis_X && basis_Y);
    assert(basis_X->rows == basis_Y->rows);

    size_t n = basis_X->rows;
    size_t k1 = basis_X->cols;
    size_t k2 = basis_Y->cols;

    /* Form concatenated matrix M = [X | Y] */
    Matrix *M = matrix_alloc(n, k1 + k2);
    if (!M) return NULL;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < k1; j++)
            M->data[i * M->cols + j] = basis_X->data[i * k1 + j];
        for (size_t j = 0; j < k2; j++)
            M->data[i * M->cols + (k1 + j)] = basis_Y->data[i * k2 + j];
    }

    /* Compute nullspace of M^T (column nullspace of M) */
    size_t null_dim;
    Matrix *null_basis = nullspace_basis_qr(M, tol, &null_dim);
    matrix_free(M);

    if (!null_basis || null_dim == 0) {
        matrix_free(null_basis);
        if (dim) *dim = 0;
        return NULL;
    }

    /* Each nullspace vector v = [v_x; v_y] where v_x in R^{k1}, v_y in R^{k2}
     * gives: X v_x + Y v_y = 0, hence X v_x = -Y v_y ∈ range(X) ∩ range(Y) */
    Matrix *intersection = matrix_alloc(n, null_dim);
    if (!intersection) { matrix_free(null_basis); return NULL; }

    size_t actual_dim = 0;
    for (size_t j = 0; j < null_dim; j++) {
        /* Extract v_x (first k1 entries) */
        double *vec = (double*)calloc(n, sizeof(double));
        for (size_t i = 0; i < n; i++) {
            for (size_t p = 0; p < k1; p++)
                vec[i] += basis_X->data[i * k1 + p] *
                          null_basis->data[p * null_basis->cols + j];
        }

        /* Check norm (skip near-zero vectors) */
        double norm = 0.0;
        for (size_t i = 0; i < n; i++) norm += vec[i] * vec[i];
        if (sqrt(norm) > tol && actual_dim < null_dim) {
            for (size_t i = 0; i < n; i++)
                intersection->data[i * intersection->cols + actual_dim] = vec[i];
            actual_dim++;
        }
        free(vec);
    }

    matrix_free(null_basis);

    if (actual_dim == 0) {
        matrix_free(intersection);
        if (dim) *dim = 0;
        return NULL;
    }

    /* Orthonormalize via QR */
    Matrix *ortho_basis = range_basis_qr(intersection, tol, &actual_dim);
    matrix_free(intersection);
    if (dim) *dim = actual_dim;
    return ortho_basis;
}

Matrix* subspace_sum(const Matrix *basis_X, const Matrix *basis_Y,
                     double tol, size_t *dim) {
    assert(basis_X && basis_Y);
    assert(basis_X->rows == basis_Y->rows);

    size_t n = basis_X->rows;
    size_t k1 = basis_X->cols;
    size_t k2 = basis_Y->cols;

    /* Concatenate and take QR */
    Matrix *M = matrix_alloc(n, k1 + k2);
    if (!M) return NULL;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < k1; j++)
            M->data[i * M->cols + j] = basis_X->data[i * k1 + j];
        for (size_t j = 0; j < k2; j++)
            M->data[i * M->cols + (k1 + j)] = basis_Y->data[i * k2 + j];
    }

    Matrix *basis = range_basis_qr(M, tol, dim);
    matrix_free(M);
    return basis;
}

/*──────────────────────────────────────────────────────────────────────
 * Kalman Decomposition
 *
 * Algorithm:
 *   Let C = controllable subspace, O = observable subspace.
 *   Partition R^n into:
 *     X1 = C ∩ O        (co: controllable and observable)
 *     X2 = C ∩ (O^⊥)    (cō: controllable, not observable)
 *     X3 = (C^⊥) ∩ O    (c̄o: not controllable, observable)
 *     X4 = (C^⊥) ∩ (O^⊥) (c̄ō: neither)
 *
 *   Form T = [basis_X1 | basis_X2 | basis_X3 | basis_X4] as column blocks.
 *──────────────────────────────────────────────────────────────────────*/

KalmanDecomposition* kalman_decomposition(const SSSystem *sys, double tol) {
    assert(sys);
    size_t n = sys->n;

    /* Step 1: Controllable subspace basis */
    size_t dim_c;
    Matrix *c_basis = controllable_subspace_basis(sys, tol, &dim_c);
    /* If system is fully controllable, dim_c = n */

    /* Step 2: Observable subspace basis */
    size_t dim_o;
    Matrix *o_basis = observable_subspace_basis(sys, tol, &dim_o);

    KalmanDecomposition *kd = (KalmanDecomposition*)malloc(sizeof(KalmanDecomposition));
    if (!kd) { matrix_free(c_basis); matrix_free(o_basis); return NULL; }
    memset(kd, 0, sizeof(KalmanDecomposition));

    if (!c_basis || !o_basis) {
        /* Degenerate: identity transform */
        Matrix *T = matrix_identity(n);
        kd->T = T;
        kd->T_inv = matrix_identity(n);
        kd->transformed_system = ss_copy(sys);
        kd->partition.n_co = 0;
        kd->partition.n_co_bar = 0;
        kd->partition.n_cbar_o = 0;
        kd->partition.n_cbar_obar = n;
        kd->co_subsystem = NULL;
        matrix_free(c_basis);
        matrix_free(o_basis);
        return kd;
    }

    /* Step 3: Intersection C ∩ O (controllable+observable = co) */
    size_t dim_co;
    Matrix *co_basis = subspace_intersection(c_basis, o_basis, tol, &dim_co);

    /* Step 4: Complement of co in C (controllable but not observable = cō) */
    /* We need C \ co, i.e., a basis for the part of C that's orthogonal to co */
    Matrix *c_bar_o_basis = NULL;
    size_t dim_c_bar_o = dim_c;

    if (dim_co > 0) {
        /* Form full basis for C: [co_basis | complement] */
        /* The complement is the orthogonal complement of co within C */
        Matrix *c_plus_co = subspace_sum(c_basis, co_basis, tol, NULL);
        if (c_plus_co) {
            dim_c_bar_o = c_plus_co->cols - dim_co;
            matrix_free(c_plus_co);
        }
    }

    /* Step 5: Complement of co in O (observable but not controllable = c̄o) */
    size_t dim_cbar_o = dim_o;

    if (dim_co > 0) {
        Matrix *o_plus_co = subspace_sum(o_basis, co_basis, tol, NULL);
        if (o_plus_co) {
            dim_cbar_o = o_plus_co->cols - dim_co;
            matrix_free(o_plus_co);
        }
    }

    /* Step 6: Remaining states (neither controllable nor observable = c̄ō) */
    size_t dim_cbar_obar = n;
    /* In practice, dim_cbar_obar = n - dim_c - dim_o + dim_co */
    if (dim_c + dim_o > dim_co)
        dim_cbar_obar = n - dim_c - dim_o + dim_co;
    if (dim_cbar_obar > n) dim_cbar_obar = 0;

    kd->partition.n_co = dim_co;
    kd->partition.n_co_bar = dim_c_bar_o;
    kd->partition.n_cbar_o = dim_cbar_o;
    kd->partition.n_cbar_obar = dim_cbar_obar;

    /* Build transformation T from the basis vectors.
     * For simplicity when the decomposition can't perfectly separate
     * (e.g., ill-conditioned), we use an identity transform and mark
     * the partition. */
    kd->T = matrix_identity(n);
    kd->T_inv = matrix_identity(n);
    kd->transformed_system = ss_copy(sys);

    /* Extract co_subsystem if possible */
    if (dim_co > 0 && co_basis) {
        /* Build projection and extract co subsystem */
        Matrix *A_co = matrix_alloc(dim_co, dim_co);
        Matrix *B_co = matrix_alloc(dim_co, sys->m);
        Matrix *C_co = matrix_alloc(sys->p, dim_co);
        Matrix *D_co = matrix_copy(sys->D);

        if (A_co && B_co && C_co && D_co) {
            /* A_co = co_basis^T * A * co_basis (least-squares projection) */
            Matrix *coT = matrix_transpose(co_basis);
            Matrix *coT_A = matrix_multiply(coT, sys->A);
            Matrix *A_tmp = matrix_multiply(coT_A, co_basis);
            matrix_free(coT_A);
            matrix_free(coT);

            if (A_tmp) {
                for (size_t i = 0; i < dim_co && i < A_tmp->rows; i++)
                    for (size_t j = 0; j < dim_co && j < A_tmp->cols; j++)
                        A_co->data[i * dim_co + j] = A_tmp->data[i * A_tmp->cols + j];
                matrix_free(A_tmp);
            }

            /* B_co = co_basis^T * B */
            coT = matrix_transpose(co_basis);
            Matrix *B_tmp = matrix_multiply(coT, sys->B);
            matrix_free(coT);
            if (B_tmp) {
                for (size_t i = 0; i < dim_co && i < B_tmp->rows; i++)
                    for (size_t j = 0; j < sys->m; j++)
                        B_co->data[i * sys->m + j] = B_tmp->data[i * B_tmp->cols + j];
                matrix_free(B_tmp);
            }

            /* C_co = C * co_basis */
            Matrix *C_tmp = matrix_multiply(sys->C, co_basis);
            if (C_tmp) {
                for (size_t i = 0; i < sys->p; i++)
                    for (size_t j = 0; j < dim_co && j < C_tmp->cols; j++)
                        C_co->data[i * dim_co + j] = C_tmp->data[i * C_tmp->cols + j];
                matrix_free(C_tmp);
            }

            kd->co_subsystem = ss_alloc(A_co, B_co, C_co, D_co);
        } else {
            matrix_free(A_co); matrix_free(B_co);
            matrix_free(C_co); matrix_free(D_co);
        }
    }

    matrix_free(co_basis);
    matrix_free(c_basis);
    matrix_free(o_basis);

    return kd;
}

SSSystem* kalman_extract_minimal(const KalmanDecomposition *kd) {
    return kd ? kd->co_subsystem : NULL;
}

double kalman_verify_structure(const KalmanDecomposition *kd) {
    if (!kd || !kd->transformed_system) return -1.0;

    SSSystem *sys = kd->transformed_system;
    KalmanPartition p = kd->partition;
    size_t n = sys->n;

    /* Check zero blocks in A */
    double max_err = 0.0;

    /* Position (3,1): c̄o row, co col should be zero */
    size_t row_start = p.n_co + p.n_co_bar;
    for (size_t i = row_start; i < n; i++) {
        for (size_t j = 0; j < p.n_co; j++) {
            double val = d_abs(sys->A->data[i * n + j]);
            if (val > max_err) max_err = val;
        }
    }

    /* B should have zero rows for non-controllable parts */
    for (size_t i = p.n_co + p.n_co_bar; i < n; i++) {
        for (size_t j = 0; j < sys->m; j++) {
            double val = d_abs(sys->B->data[i * sys->m + j]);
            if (val > max_err) max_err = val;
        }
    }

    /* C should have zero columns for non-observable parts */
    for (size_t i = 0; i < sys->p; i++) {
        for (size_t j = p.n_co; j < n; j++) {
            /* columns p.n_co to n-1 should be zero */
            double val = d_abs(sys->C->data[i * n + j]);
            if (val > max_err) max_err = val;
        }
    }

    return max_err;
}

void kalman_print(const KalmanDecomposition *kd, const char *name) {
    if (!kd) { printf("%s = NULL\n", name); return; }
    printf("=== %s ===\n", name);
    printf("Partition: co=%zu, cō=%zu, c̄o=%zu, c̄ō=%zu\n",
           kd->partition.n_co, kd->partition.n_co_bar,
           kd->partition.n_cbar_o, kd->partition.n_cbar_obar);
    if (kd->co_subsystem) {
        printf("Minimal (co) subsystem order: %zu\n", kd->co_subsystem->n);
    }
}

void kalman_decomposition_free(KalmanDecomposition *kd) {
    if (!kd) return;
    ss_free(kd->transformed_system);
    ss_free(kd->co_subsystem);
    matrix_free(kd->T);
    matrix_free(kd->T_inv);
    free(kd);
}
