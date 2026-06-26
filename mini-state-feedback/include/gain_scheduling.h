/**
 * @file gain_scheduling.h
 * @brief Gain Scheduling — Parameter-Dependent State Feedback
 *
 * Knowledge Coverage:
 *   L1 — Gain scheduling: K = K(θ) where θ is scheduling parameter.
 *        u = -K(θ)x, θ may be exogenous or endogenous
 *   L2 — Linear Parameter Varying (LPV) systems:
 *        dx/dt = A(θ)x + B(θ)u, with θ measurable in real-time
 *   L5 — Interpolation strategies: linear, polynomial, spline
 *        Frozen-parameter stability analysis
 *   L8 — Advanced: stability of LPV systems (quadratic, parameter-dependent
 *        Lyapunov functions), rate-bounded scheduling
 *
 * Course Alignment:
 *   MIT 6.243 — Nonlinear systems (gain scheduling as linearization-based)
 *   Berkeley ME 234 — Nonlinear control
 *   ETH 151-0563 — Robust control (LPV methods)
 *   Cambridge 4F3 — Nonlinear & adaptive
 */

#ifndef GAIN_SCHEDULING_H
#define GAIN_SCHEDULING_H

#include "state_feedback.h"

/* ================================================================
 * L1: Gain Schedule Structure
 * ================================================================ */

/**
 * @brief A single design point in a gain schedule
 *
 * At scheduling parameter value theta, the system is described by
 * (A(θ), B(θ)) and has been designed with gain K(θ).
 */
typedef struct {
    double theta;         /* scheduling parameter value */
    double *A;            /* n×n system matrix at theta */
    double *B;            /* n×m input matrix at theta */
    double *K;            /* m×n feedback gain at theta */
    double *P;            /* n×n Lyapunov matrix at theta (optional) */
    int n;                /* state dimension */
    int m;                /* input dimension */
} gs_design_point_t;

/**
 * @brief A gain schedule: collection of design points + interpolation
 *
 * The schedule covers a range [theta_min, theta_max] of the
 * scheduling parameter with N design points. Gains between
 * design points are obtained by interpolation.
 */
typedef struct {
    gs_design_point_t *points; /* N design points */
    int n_points;              /* number of design points */
    double theta_min;          /* scheduling parameter lower bound */
    double theta_max;          /* scheduling parameter upper bound */
    int n;                     /* state dimension */
    int m;                     /* input dimension */
} gain_schedule_t;

/**
 * @brief Create an empty gain schedule
 * @param n_points number of design points
 * @param n state dimension, m input dimension
 */
gain_schedule_t *gs_create(int n_points, int n, int m);

/**
 * @brief Free gain schedule
 */
void gs_free(gain_schedule_t *gs);

/**
 * @brief Set a design point in the schedule
 * @param gs schedule
 * @param idx index of point (0 to n_points-1)
 * @param theta scheduling parameter value
 * @param A system matrix at theta (copied)
 * @param B input matrix at theta (copied)
 * @param K feedback gain at theta (copied)
 */
void gs_set_point(gain_schedule_t *gs, int idx, double theta,
                  const double *A, const double *B, const double *K);

/* ================================================================
 * L5: Interpolation Methods
 * ================================================================ */

/**
 * @brief Interpolate gain at a given scheduling parameter value
 *
 * Interpolation strategy (selectable):
 *   0: Nearest neighbor (constant between points)
 *   1: Linear interpolation between two nearest points
 *   2: Cubic spline (smooth, maintains C² continuity)
 *
 * @param gs gain schedule
 * @param theta scheduling parameter value
 * @param K_out output m×n interpolated gain
 * @param strategy 0=nearest, 1=linear, 2=spline
 * @return 0 on success, -1 if theta out of range
 */
int gs_interpolate(const gain_schedule_t *gs, double theta,
                   double *K_out, int strategy);

/**
 * @brief Linear interpolation between two design points
 *
 * Given gains K₁ at θ₁ and K₂ at θ₂, compute:
 *   K(θ) = K₁ + (K₂ - K₁)·(θ - θ₁)/(θ₂ - θ₁)
 *
 * This is the most commonly used method in practice (e.g., F-16 flight control).
 */
int gs_interpolate_linear(const gain_schedule_t *gs, double theta,
                          double *K_out);

/**
 * @brief Cubic spline interpolation for smooth gain transitions
 *
 * Computes C²-continuous piecewise cubic polynomials.
 * Assumes natural spline boundary conditions (zero 2nd derivative at endpoints).
 * Suitable for applications where actuator smoothness is critical
 * (e.g., precision motion control, satellite attitude).
 */
int gs_interpolate_spline(const gain_schedule_t *gs, double theta,
                          double *K_out);

/* ================================================================
 * L2: LPV System Analysis
 * ================================================================ */

/**
 * @brief Check frozen-parameter stability across a grid of theta values
 *
 * Computes eigenvalues of A(θ)-B(θ)K(θ) at each grid point.
 * Frozen-parameter stability is a necessary (but not sufficient)
 * condition for LPV stability.
 *
 * @param gs gain schedule
 * @param n_grid number of grid evaluation points
 * @return true if all frozen points are stable
 */
bool gs_frozen_stability(const gain_schedule_t *gs, int n_grid);

/**
 * @brief Common Lyapunov function check for LPV stability
 *
 * If there exists a single P > 0 such that:
 *   (A(θ)-B(θ)K(θ))'P + P(A(θ)-B(θ)K(θ)) < 0  for all θ
 *
 * then the LPV system is quadratically stable for arbitrarily
 * fast parameter variations.
 *
 * @param gs gain schedule with Lyapunov matrices at each design point
 * @param P output common Lyapunov matrix (n×n, pre-allocated)
 * @return true if common P exists
 */
bool gs_common_lyapunov(const gain_schedule_t *gs, double *P);

/**
 * @brief Parameter-dependent Lyapunov function analysis
 *
 * For slow parameter variations, checks existence of P(θ) with
 * bounded derivative satisfying:
 *   (A-BK)'P(θ) + P(θ)(A-BK) + dP/dθ · θ_dot_max < 0
 *   (for dP/dθ = (P(θ+dθ)-P(θ))/dθ)
 *
 * @param theta_dot_max maximum rate of parameter change
 * @return true if stable for bounded-rate scheduling
 */
bool gs_bounded_rate_stability(const gain_schedule_t *gs,
                                double theta_dot_max);

/* ================================================================
 * L7: Application Utilities
 * ================================================================ */

/**
 * @brief Build a gain schedule by gridding a parameter-dependent LQR design
 *
 * For each theta in a grid, solves LQR for (A(θ), B(θ)) and stores
 * the resulting gain. This is the most common way to construct
 * gain schedules in aerospace applications.
 *
 * @param gs schedule (pre-allocated with n_points)
 * @param theta_vec scheduling parameter grid (n_points values)
 * @param A_fn function returning A(θ) as n×n matrix
 * @param B_fn function returning B(θ) as n×m matrix
 * @param Q, R LQR weights (may be constant or parameter-dependent)
 * @return 0 on success
 */
typedef void (*mat_fn)(double theta, double *M, int rows, int cols);
int gs_from_lqr_grid(gain_schedule_t *gs, const double *theta_vec,
                     mat_fn A_fn, mat_fn B_fn,
                     const double *Q, const double *R);

#endif /* GAIN_SCHEDULING_H */
