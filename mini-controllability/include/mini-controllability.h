#ifndef MINI_CONTROLLABILITY_H
#define MINI_CONTROLLABILITY_H

/**
 * mini-controllability.h - Umbrella header for controllability theory
 *
 * Covers LTI system controllability analysis: Kalman rank condition,
 * controllability Gramian, PBH eigenvalue/rank tests, Kalman decomposition,
 * minimum energy control, output controllability, structural controllability.
 *
 * Knowledge coverage:
 *   L1: Controllability definition, controllability matrix, Gramian, PBH
 *   L2: State-space duality, feedback invariance, reachability subspace
 *   L3: Linear algebra, Lyapunov equation, spectral/QR/SVD decomposition
 *   L4: Kalman rank theorem, PBH theorem, Gramian positive definiteness
 *   L5: Rank via SVD/QR, Gramian via Lyapunov, canonical forms, indices
 *   L6: Double integrator, inverted pendulum, DC motor
 *   L7: Satellite attitude, quadrotor, two-tank process
 *   L8: Time-varying Gramian, structural controllability
 *
 * Reference curricula:
 *   MIT 6.241, Stanford ENGR207B, Berkeley ME232, Caltech CDS 212,
 *   ETH 151-0555, Cambridge 3F2, Tsinghua, Georgia Tech ECE6550
 */

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core typedefs and enumerations
 * ========================================================================= */

typedef enum {
    CTRL_RESULT_CONTROLLABLE          = 0,
    CTRL_RESULT_NOT_CONTROLLABLE      = 1,
    CTRL_RESULT_DEGENERATE_INPUT      = 2,
    CTRL_RESULT_NUMERICALLY_SINGULAR  = 3,
    CTRL_RESULT_ILL_CONDITIONED       = 4,
    CTRL_RESULT_NULL_POINTER          = 5,
    CTRL_RESULT_DIMENSION_MISMATCH    = 6
} ctrl_result_t;

typedef enum {
    CTRL_PBH_EIGENVECTOR = 0,
    CTRL_PBH_RANK        = 1,
    CTRL_PBH_NUMERIC_EPS = 2
} ctrl_pbh_mode_t;

typedef enum {
    CTRL_GRAMIAN_CONTINUOUS = 0,
    CTRL_GRAMIAN_DISCRETE   = 1
} ctrl_gramian_type_t;

typedef enum {
    CTRL_BLOCK_CO   = 0,
    CTRL_BLOCK_COB  = 1,
    CTRL_BLOCK_CBO  = 2,
    CTRL_BLOCK_CBOB = 3
} ctrl_kalman_block_t;

typedef enum {
    CTRL_INDEX_MODE_KRONECKER  = 0,
    CTRL_INDEX_MODE_LUENBERGER = 1
} ctrl_index_mode_t;

typedef struct {
    double rank_tol;
    double gramian_tol;
    double pbh_tol;
    double integration_tol;
    int    max_iterations;
    bool   use_qr_rank;
    bool   use_schur_lyap;
    bool   warn_on_ill_cond;
} ctrl_config_t;

typedef struct {
    double *A;
    double *B;
    double *C;
    double *D;
    int     n;
    int     m;
    int     p;
    bool    is_discrete;
    double  dt;
} ctrl_system_t;

typedef struct {
    double *data;
    int     rows;
    int     cols;
    int     rank;
    int     nullity;
    bool    is_full_rank;
} ctrl_matrix_t;

typedef struct {
    double *Wc;
    int     n;
    double  T;
    bool    is_infinite;
    double  min_eig;
    double  max_eig;
    double  cond_number;
    bool    is_positive_definite;
} ctrl_gramian_t;

typedef struct {
    ctrl_result_t result;
    int     failing_mode;
    double  failing_value_real;
    double  failing_value_imag;
    double  min_singular_value;
    int     rank_deficiency;
} ctrl_pbh_result_t;

typedef struct {
    double *T;
    double *T_inv;
    double *A_decomp;
    double *B_decomp;
    double *C_decomp;
    int     n_co;
    int     n_cob;
    int     n_cbo;
    int     n_cbob;
    bool    is_valid;
} ctrl_decomp_t;

typedef struct {
    double *u_opt;
    double *x_traj;
    double  energy;
    double  tf;
    int     nsteps;
    bool    is_feasible;
} ctrl_min_energy_t;

typedef struct {
    double *OCM;
    int     rows;
    int     cols;
    int     rank;
    bool    is_output_controllable;
} ctrl_output_ctrl_t;

typedef struct {
    bool    is_structurally_controllable;
    int     n_unmatched;
    int     n_dilations;
    int     n_isolated;
    int    *unmatched_nodes;
    int    *dilation_sets;
} ctrl_structural_t;

typedef struct {
    double *W_tv;
    int     n;
    int     m;
    double  t0;
    double  tf;
    bool    is_controllable;
} ctrl_gramian_tv_t;

typedef struct {
    int    *indices;
    int     m;
    int     sum_indices;
    int     max_index;
    bool    is_valid;
} ctrl_indices_t;

typedef struct {
    double *Ac;
    double *Bc;
    double *T;
    bool    is_valid;
} ctrl_canonical_t;

/* Include sub-module headers (after type definitions to avoid circular deps) */
#include "ctrl_matrix.h"
#include "ctrl_gramian.h"
#include "ctrl_pbh.h"
#include "ctrl_decomposition.h"

/* =========================================================================
 * L2: Core API
 * ========================================================================= */

ctrl_result_t ctrl_matrix_build(const ctrl_system_t *sys, ctrl_matrix_t *ctrb);
ctrl_result_t ctrl_rank_test(const ctrl_system_t *sys, ctrl_matrix_t *ctrb);
void ctrl_matrix_free(ctrl_matrix_t *ctrb);
int ctrl_compute_rank(const double *M, int rows, int cols,
                       double tol, bool use_qr);

/* =========================================================================
 * L3: Gramian-based controllability
 * ========================================================================= */

ctrl_result_t ctrl_gramian_compute(const ctrl_system_t *sys,
                                    ctrl_gramian_t *gram,
                                    ctrl_gramian_type_t type, double T);
ctrl_result_t ctrl_gramian_test(const ctrl_system_t *sys, ctrl_gramian_t *gram);
int ctrl_lyapunov_solve(const double *A, int n, const double *Q, double *X);
int ctrl_dlyap_solve(const double *A, int n, const double *Q, double *X);
void ctrl_gramian_free(ctrl_gramian_t *gram);

/* =========================================================================
 * L4: PBH tests
 * ========================================================================= */

ctrl_result_t ctrl_pbh_eigenvector_test(const ctrl_system_t *sys,
                                         ctrl_pbh_result_t *result);
ctrl_result_t ctrl_pbh_rank_test(const ctrl_system_t *sys,
                                  ctrl_pbh_result_t *result);
ctrl_result_t ctrl_pbh_test_at_eigenvalue(const ctrl_system_t *sys,
                                           double lambda_real,
                                           double lambda_imag,
                                           int *rank_deficiency);
int ctrl_eigenvalues(const double *A, int n,
                     double *real_parts, double *imag_parts);

/* =========================================================================
 * L5: Kalman decomposition
 * ========================================================================= */

ctrl_result_t ctrl_kalman_decomposition(const ctrl_system_t *sys,
                                         ctrl_decomp_t *decomp);
ctrl_result_t ctrl_extract_controllable(const ctrl_decomp_t *decomp,
                                         ctrl_system_t *ctr_sys);
bool ctrl_verify_decomposition(const ctrl_system_t *sys,
                                const ctrl_decomp_t *decomp);
void ctrl_decomp_free(ctrl_decomp_t *decomp);

/* =========================================================================
 * L5: Minimum energy control
 * ========================================================================= */

ctrl_result_t ctrl_minimum_energy(const ctrl_system_t *sys,
                                   const double *x0, const double *xf,
                                   double tf, int nsteps,
                                   ctrl_min_energy_t *result);
int ctrl_reachability_ellipsoid(const ctrl_system_t *sys,
                                 const ctrl_gramian_t *gram,
                                 double E_max, double *ellipsoid_matrix);
void ctrl_min_energy_free(ctrl_min_energy_t *result);

/* =========================================================================
 * L5: Output controllability
 * ========================================================================= */

ctrl_result_t ctrl_output_controllability(const ctrl_system_t *sys,
                                           ctrl_output_ctrl_t *oc);
void ctrl_output_ctrl_free(ctrl_output_ctrl_t *oc);

/* =========================================================================
 * L5: Controllability indices & canonical forms
 * ========================================================================= */

ctrl_result_t ctrl_controllability_indices(const ctrl_system_t *sys,
                                            ctrl_indices_t *indices);
void ctrl_indices_free(ctrl_indices_t *indices);
ctrl_result_t ctrl_controller_canonical_form(const ctrl_system_t *sys,
                                              ctrl_canonical_t *canon);
ctrl_result_t ctrl_staircase_form(const ctrl_system_t *sys,
                                   ctrl_decomp_t *staircase);
void ctrl_canonical_free(ctrl_canonical_t *canon);

/* =========================================================================
 * L7: Application-specific controllability
 * ========================================================================= */

ctrl_result_t ctrl_double_integrator_check(double mass,
                                            bool *is_controllable);
ctrl_result_t ctrl_inverted_pendulum_check(double M, double m, double l,
                                            double g,
                                            bool *is_controllable);
ctrl_result_t ctrl_dc_motor_check(double R, double L, double J, double b,
                                   double Kt, double Ke,
                                   bool *is_controllable);
ctrl_result_t ctrl_satellite_attitude_check(double Jx, double Jy, double Jz,
                                             bool *is_controllable);
ctrl_result_t ctrl_quadrotor_hover_check(double m, double Ixx, double Iyy,
                                          double Izz, double l,
                                          bool *is_controllable);
ctrl_result_t ctrl_two_tank_check(double A1, double A2, double a1, double a2,
                                   double g, bool *is_controllable);

/* =========================================================================
 * L8: Advanced topics
 * ========================================================================= */

ctrl_result_t ctrl_gramian_time_varying(
    void (*A_func)(double t, double *A, int n),
    void (*B_func)(double t, double *B, int n, int m),
    void (*Phi_func)(double t, double tau, double *Phi, int n),
    int n, int m, double t0, double tf,
    ctrl_gramian_tv_t *result);
ctrl_result_t ctrl_structural_controllability(
    const char *adjacency, int n, int m,
    ctrl_structural_t *result);
void ctrl_gramian_tv_free(ctrl_gramian_tv_t *result);
void ctrl_structural_free(ctrl_structural_t *result);

/* =========================================================================
 * L5: Utility functions
 * ========================================================================= */

void ctrl_config_init(ctrl_config_t *config);
int ctrl_system_alloc(ctrl_system_t *sys, int n, int m, int p);
void ctrl_system_free(ctrl_system_t *sys);
void ctrl_system_print(const ctrl_system_t *sys);
void ctrl_result_print(ctrl_result_t result, const char *context);

/* L3: Internal matrix utilities (cross-file linkage) */
void ctrl_matvec(const double *A, int m, int n,
                 const double *x, double *y);
double ctrl_frobenius_norm(const double *M, int rows, int cols);

#ifdef __cplusplus
}
#endif

#endif /* MINI_CONTROLLABILITY_H */
