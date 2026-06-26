/**
 * @file canonical_types.h
 * @brief Extended type definitions for canonical forms library
 *
 * Additional mathematical types used in advanced canonical form
 * computations: polynomial matrices, rational functions, system
 * descriptors, and generalized state-space forms.
 *
 * These types extend the core definitions in canonical_forms.h
 * for descriptor systems, polynomial matrix descriptions, and
 * structured uncertainty modeling.
 */
#ifndef CANONICAL_TYPES_H
#define CANONICAL_TYPES_H

#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Forward declarations */
typedef struct matrix_t matrix_t;
typedef struct state_space_t state_space_t;

/* ---- Descriptor System (Singular/Implicit) ----
 * E * dx/dt = A * x + B * u,  y = C * x + D * u
 * Used for constrained mechanical systems, circuit equations,
 * and differential-algebraic equation (DAE) models.
 * Ref: Dai, "Singular Control Systems" (1989) */
typedef struct {
    matrix_t *E;  /* n x n descriptor matrix (may be singular) */
    matrix_t *A;  /* n x n system matrix                       */
    matrix_t *B;  /* n x m input matrix                        */
    matrix_t *C;  /* p x n output matrix                       */
    matrix_t *D;  /* p x m feedthrough matrix                  */
    size_t    n;  /* state/descriptor dimension                */
    size_t    m;  /* input dimension                           */
    size_t    p;  /* output dimension                          */
} descriptor_system_t;

/* ---- Polynomial Matrix ----
 * P(s) = P_0 + P_1 s + ... + P_d s^d
 * where each P_k is a p x m real matrix.
 * Used in polynomial matrix descriptions (PMD) and
 * Rosenbrock system matrix representations.
 * Ref: Kailath Ch.6.5 */
typedef struct {
    matrix_t **coefficients; /* array of (d+1) matrices, each p x m */
    size_t     degree;       /* polynomial degree d                 */
    size_t     p;            /* output/row dimension                */
    size_t     m;            /* input/column dimension              */
} polynomial_matrix_t;

/* ---- Rational Matrix (Transfer Function Matrix) ----
 * G(s) = N(s) / d(s) where N(s) is a polynomial matrix
 * and d(s) is a scalar denominator polynomial.
 * For MIMO systems with common denominator.
 * Ref: Chen Ch.4.2 */
typedef struct {
    polynomial_matrix_t *num;       /* numerator polynomial matrix   */
    double              *den;       /* denominator coefficients      */
    size_t               den_order; /* denominator degree            */
} rational_matrix_t;

/* ---- Structured Uncertainty Description ----
 * Models parametric uncertainty in state-space matrices.
 * Delta = {diag(delta_1*I, ..., delta_s*I, Delta_1, ..., Delta_f)}
 * Ref: Zhou, Doyle, Glover Ch.9 */
typedef enum {
    UNCERTAINTY_REAL_SCALAR    = 0,
    UNCERTAINTY_COMPLEX_SCALAR = 1,
    UNCERTAINTY_FULL_BLOCK     = 2,
    UNCERTAINTY_REPEATED_SCALAR = 3
} uncertainty_block_type_t;

typedef struct {
    uncertainty_block_type_t type;
    size_t                   dimension;
    double                   bound;  /* ||Delta|| <= bound */
    double                   *nominal_value; /* for parametric uncertainty */
} uncertainty_block_t;

typedef struct {
    uncertainty_block_t *blocks;
    size_t               num_blocks;
    size_t               total_dimension;
} uncertainty_structure_t;

/* ---- Linear Fractional Transformation (LFT) ----
 * Upper LFT: F_u(M, Delta) = M22 + M21*Delta*(I-M11*Delta)^{-1}*M12
 * Lower LFT: F_l(M, Delta) = M11 + M12*Delta*(I-M22*Delta)^{-1}*M21
 * Ref: Zhou, Doyle, Glover Ch.10 */
typedef enum {
    LFT_UPPER = 0,
    LFT_LOWER = 1
} lft_type_t;

typedef struct {
    state_space_t *M;          /* generalized plant              */
    uncertainty_structure_t *Delta; /* uncertainty description   */
    lft_type_t      lft_type;  /* upper or lower LFT             */
    size_t           n_delta;  /* uncertainty input/output dim   */
} lft_system_t;

/* ---- System Norm Type ---- */
typedef enum {
    SYSTEM_NORM_H2      = 0,
    SYSTEM_NORM_HINF    = 1,
    SYSTEM_NORM_HANKEL  = 2,
    SYSTEM_NORM_L1      = 3,
    SYSTEM_NORM_LINF    = 4
} system_norm_type_t;

/* ---- Generalized Plant for H2/Hinf Synthesis ---- */
typedef struct {
    state_space_t *P;     /* generalized plant        */
    size_t         n_meas; /* number of measurements   */
    size_t         n_ctrl; /* number of control inputs */
    size_t         n_dist; /* number of disturbances   */
    size_t         n_err;  /* number of error outputs  */
} generalized_plant_t;

/* ---- Stability Margin ---- */
typedef struct {
    double gain_margin;      /* GM in dB (20*log10(gm)) */
    double phase_margin;     /* PM in degrees            */
    double delay_margin;     /* maximum time delay       */
    double modulus_margin;   /* shortest distance to -1  */
    double crossover_freq;   /* gain crossover frequency */
    double phase_cross_freq; /* phase crossover freq     */
} stability_margins_t;

/* ---- Discretization Method ---- */
typedef enum {
    DISCRETIZE_ZOH        = 0,  /* zero-order hold            */
    DISCRETIZE_TUSTIN     = 1,  /* Tustin/bilinear transform  */
    DISCRETIZE_FOH        = 2,  /* first-order hold           */
    DISCRETIZE_MATCHED    = 3,  /* matched pole-zero          */
    DISCRETIZE_IMPULSE    = 4   /* impulse invariant          */
} discretization_method_t;

/* ---- System Identification Structure ---- */
typedef struct {
    size_t  n;            /* estimated system order  */
    double *a_coeff;      /* denominator (AR part)   */
    double *b_coeff;      /* numerator (MA part)     */
    size_t  na;           /* AR order                 */
    size_t  nb;           /* MA order                 */
    double  fit;          /* goodness of fit (0-100)  */
    double  loss;         /* loss function value      */
} arx_model_t;

/* ---- Descriptor System Operations ---- */

descriptor_system_t *desc_alloc(size_t n, size_t m, size_t p);
void desc_free(descriptor_system_t *ds);
bool desc_is_regular(const descriptor_system_t *ds);
int desc_index(const descriptor_system_t *ds);
bool desc_is_impulse_free(const descriptor_system_t *ds);

/* ---- Polynomial Matrix Operations ---- */

polynomial_matrix_t *poly_mat_alloc(size_t p, size_t m, size_t degree);
void poly_mat_free(polynomial_matrix_t *pm);
void poly_mat_evaluate(const polynomial_matrix_t *pm,
                       double sigma, double omega,
                       matrix_t **real_part, matrix_t **imag_part);

/* ---- Robust Control Utilities ---- */

lft_system_t *lft_interconnect(const state_space_t *G,
                                const state_space_t *K,
                                lft_type_t type);
generalized_plant_t *gen_plant_alloc(size_t n, size_t m1, size_t m2,
                                      size_t p1, size_t p2);
void gen_plant_free(generalized_plant_t *gp);

stability_margins_t ss_stability_margins(const state_space_t *ss);
arx_model_t *arx_identify(const double *input, const double *output,
                           size_t N, size_t na, size_t nb, double Ts);
void arx_free(arx_model_t *arx);

#ifdef __cplusplus
}
#endif

#endif /* CANONICAL_TYPES_H */
