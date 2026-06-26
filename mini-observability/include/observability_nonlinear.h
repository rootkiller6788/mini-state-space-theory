#ifndef OBSERVABILITY_NONLINEAR_H
#define OBSERVABILITY_NONLINEAR_H

/**
 * mini-observability — Nonlinear Observability
 * ============================================
 *
 * L1: Lie derivative, observability codistribution, observability rank
 * L3: Differential geometry (Lie brackets, distributions, Frobenius theorem)
 * L4: Hermann-Krener observability theorem
 * L5: Lie derivative computation, observability matrix construction
 * L8: Nonlinear observability analysis
 *
 * For a nonlinear system:
 *   dx/dt = f(x) + g(x) u
 *   y     = h(x)
 *
 * The observability codistribution Ω is spanned by:
 *   dh, dL_f h, dL_f^2 h, ..., dL_f^{n-1} h
 *
 * where L_f h = (∂h/∂x) f is the Lie derivative of h along f.
 *
 * Hermann-Krener Theorem (1977): If dim(Ω) = n at x0, then the system
 * is locally weakly observable at x0.
 *
 * Reference: Hermann & Krener (1977), "Nonlinear Controllability and
 *            Observability", IEEE TAC
 *            Isidori (1995), "Nonlinear Control Systems"
 *            Nijmeijer & van der Schaft (1990), "Nonlinear Dynamical
 *            Control Systems"
 */

#include "observability_core.h"

/* ================================================================
 * L3: Lie Derivative Data Structures
 * ================================================================ */

/**
 * Nonlinear system definition: dx/dt = f(x) + g(x) u, y = h(x)
 *
 * n: state dimension, m: input dimension, p: output dimension
 * f: drift vector field f(x), size n
 * g: input matrix field g(x), size n×m (column-major)
 * h: output function h(x), size p
 * df_dx: Jacobian ∂f/∂x, size n×n
 * dg_dx: Jacobian ∂g/∂x components, size n×n×m
 * dh_dx: Jacobian ∂h/∂x, size p×n
 */
typedef struct {
    int n, m, p;
    /* These are evaluated at a specific point x */
    double *x;        /* current state, size n */
    double *f;        /* f(x), size n */
    double *g;        /* g(x), n×m column-major */
    double *h;        /* h(x), size p */
    double *df_dx;    /* ∂f/∂x, n×n column-major */
    double *dh_dx;    /* ∂h/∂x, p×n row-major */
    /* User-provided function pointers */
    void (*eval_f)(const double *x, double *f_out);
    void (*eval_h)(const double *x, double *h_out);
    void (*eval_jac_f)(const double *x, double *dfdx_out);
    void (*eval_jac_h)(const double *x, double *dhdx_out);
    void (*eval_g)(const double *x, double *g_out);
} NonlinearSystem;

/**
 * Lie derivative result: includes the derivative value and its gradient
 * L_f^k h(x) and d L_f^k h(x)
 */
typedef struct {
    int k;              /* order of Lie derivative */
    double value;       /* L_f^k h(x) for SISO, or first output */
    double *gradient;   /* d(L_f^k h)/dx, size n */
} LieDerivativeResult;

/**
 * Nonlinear observability analysis result
 */
typedef struct {
    int n, p;
    double *obs_matrix;   /* observability codistribution matrix, p*n × n */
    int rank;             /* rank of codistribution */
    int is_locally_weakly_observable;
    int is_observable_at_origin;
    double *singular_values; /* of observability matrix */
    /* Distinguished points where observability fails */
    int num_singular_points;
    double *singular_points; /* n * num_singular_points */
} NonlinearObsvResult;

/* ================================================================
 * L5: Lie Derivative Computation
 * ================================================================ */

/**
 * Allocate a NonlinearSystem structure.
 * User must set the function pointers after allocation.
 */
NonlinearSystem nlsys_alloc(int n, int m, int p);

/** Free NonlinearSystem memory */
void nlsys_free(NonlinearSystem *sys);

/** Set the current state x for evaluation */
void nlsys_set_state(NonlinearSystem *sys, const double *x);

/** Evaluate all system functions at the current state */
int nlsys_evaluate(NonlinearSystem *sys);

/**
 * Compute the k-th Lie derivative of h along f: L_f^k h(x)
 *
 * Recursive definition:
 *   L_f^0 h(x) = h(x)
 *   L_f^k h(x) = (∂/∂x)[L_f^{k-1} h(x)] · f(x)
 *
 * @param sys     Nonlinear system with state set
 * @param k       Order of Lie derivative (0 to n-1)
 * @param result  Output: Lie derivative value and gradient
 * @return        0 on success
 */
int lie_derivative(const NonlinearSystem *sys, int k,
                   LieDerivativeResult *result);

/** Allocate LieDerivativeResult */
LieDerivativeResult lie_deriv_result_alloc(int n);

/** Free LieDerivativeResult */
void lie_deriv_result_free(LieDerivativeResult *lr);

/**
 * Compute the observability codistribution Ω_k at order k.
 *
 * Ω_k = span{ dh, dL_f h, ..., dL_f^{k-1} h }
 *
 * @param sys       Nonlinear system
 * @param k         Max Lie derivative order
 * @param omega     Output: codistribution matrix, p*k × n (row-major)
 * @param rank_out  Output: rank of Ω_k
 * @return          0 on success
 */
int lie_observability_codistribution(const NonlinearSystem *sys, int k,
                                      double *omega, int *rank_out);

/* ================================================================
 * L4: Hermann-Krener Observability
 * ================================================================ */

/**
 * Hermann-Krener nonlinear observability test.
 *
 * Computes the full observability codistribution Ω_{n-1} and checks
 * if its rank equals n at the current state.
 *
 * Theorem (Hermann & Krener, 1977): If dim(Ω_{n-1}) = n in a
 * neighborhood of x0, the system is locally weakly observable at x0.
 *
 * @param sys     Nonlinear system
 * @param result  Pre-allocated NonlinearObsvResult
 * @return        0 on success
 */
int hermann_krener_test(const NonlinearSystem *sys, NonlinearObsvResult *result);

/** Allocate NonlinearObsvResult */
NonlinearObsvResult nonlin_obsv_result_alloc(int n, int p);

/** Free NonlinearObsvResult */
void nonlin_obsv_result_free(NonlinearObsvResult *res);

/**
 * Check observability at a specific point.
 */
int nonlin_obsv_at_point(const NonlinearSystem *sys, const double *x,
                          int *is_observable);

/**
 * Find points where observability rank condition fails.
 * Performs a grid search over a specified region.
 *
 * @param sys              Nonlinear system
 * @param x_min, x_max     Search bounds, size n each
 * @param grid_points      Number of grid points per dimension
 * @param result           Result containing singular points
 * @return                 0 on success
 */
int nonlin_obsv_find_singularities(const NonlinearSystem *sys,
                                    const double *x_min,
                                    const double *x_max,
                                    int grid_points,
                                    NonlinearObsvResult *result);

/* ================================================================
 * L8: Empirical Observability
 * ================================================================ */

/**
 * Compute empirical observability Gramian for nonlinear systems.
 * Perturbs each state by ±ε and computes output sensitivity.
 *
 * @param sys     Nonlinear system
 * @param T       Simulation horizon
 * @param dt      Time step
 * @param eps     Perturbation size
 * @param og      Output: empirical Gramian (treated as linear Gramian)
 * @return        0 on success
 */
int nonlin_empirical_gramian(const NonlinearSystem *sys,
                              double T, double dt, double eps,
                              ObsvGramian *og);

/**
 * Classify observability type at a point:
 *   - Globally observable
 *   - Locally weakly observable
 *   - Locally observable
 *   - Unobservable
 *
 * @param sys   Nonlinear system
 * @param type  Output: 0=unobservable, 1=locally weakly, 2=locally, 3=globally
 * @return      0 on success
 */
int nonlin_obsv_classify(const NonlinearSystem *sys, int *type);

#endif /* OBSERVABILITY_NONLINEAR_H */
