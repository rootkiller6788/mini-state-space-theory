/**
 * @file ss_solve.h
 * @brief State equation solvers and numerical integration for state-space models
 *
 * L5 Computational Methods: ODE solvers, matrix exponential computation,
 * time-domain simulation algorithms.
 *
 * Course alignment:
 *   MIT 6.241: Dynamic Systems - state equation solution
 *   Stanford ENGR 207B: Linear Systems - matrix exponential
 *   ETH 151-0555: Numerical methods for linear systems
 */

#ifndef SS_SOLVE_H
#define SS_SOLVE_H

#include "ss_model.h"

/* ==========================================================================
 * L5: Matrix Exponential Algorithms (Higham 2005, 2009)
 * ========================================================================== */

/** Compute exp(A*t) using scaling-and-squaring with Pade (6,6) approximant.
 *  This is the state-of-the-art method. Reference:
 *  Higham, "The Scaling and Squaring Method for the Matrix Exponential
 *  Revisited," SIAM Review, 51(4):747-764, 2009.
 *  expAt must be pre-allocated (n x n). */
void expm_scaling_squaring(const Matrix *A, double t, Matrix *expAt);

/** Compute exp(A)*v for a vector v using Krylov subspace (Arnoldi) method.
 *  More efficient than full matrix exponential when only the action on a
 *  vector is needed. krylov_dim is the subspace dimension.
 *  w must be pre-allocated (n). */
void expm_krylov(const Matrix *A, double t, const double *v,
                 double *w, int n, int krylov_dim);

/** Compute exp(A) via Taylor series with truncation.
 *  Simple method suitable for small ||A||. expA must be pre-allocated (n x n). */
void expm_taylor(const Matrix *A, Matrix *expA, int terms);

/** Compute exp(A) via eigenvalue decomposition (only for diagonalizable A).
 *  expA must be pre-allocated (n x n). Returns 0 on success, -1 if not
 *  diagonalizable. */
int expm_eigen(const Matrix *A, Matrix *expA);

/* ==========================================================================
 * L5: ODE Solvers for State Equations
 * ========================================================================== */

/** Forward Euler: x_{k+1} = x_k + h * (A*x_k + B*u_k)
 *  First-order method, suitable for quick prototyping.
 *  x_out must be pre-allocated (npoints * n). */
void ss_simulate_euler(const StateSpace *sys, double h, int nsteps,
                       const double *x0, const double *u_seq,
                       double *x_out);

/** RK4 (4th-order Runge-Kutta): Classical method with O(h^4) local error.
 *  Gold standard for non-stiff ODE simulation.
 *  h = step size, nsteps = number of steps.
 *  u_seq: input at each step, size nsteps * m (row-major).
 *  x_out: output states, size (nsteps+1) * n (row-major). */
void ss_simulate_rk4_fixed(const StateSpace *sys, double h, int nsteps,
                            const double *x0, const double *u_seq,
                            double *x_out, double *y_out);

/** Dormand-Prince 5(4) adaptive step size (DOPRI54).
 *  Embedded Runge-Kutta pair with error estimation.
 *  h_init: initial step size, rtol: relative tolerance, atol: absolute tolerance.
 *  Returns array of (t, x, y) at adaptively chosen time points.
 *  Caller must free with resp_free(). */
SystemResponse ss_simulate_dopri54(const StateSpace *sys, double t_end,
                                    const double *x0, InputFunction u_func,
                                    double h_init, double rtol, double atol);

/** Backward Euler (implicit): x_{k+1} = x_k + h * (A*x_{k+1} + B*u_{k+1})
 *  => (I - h*A)*x_{k+1} = x_k + h*B*u_{k+1}
 *  A-stable, suitable for stiff systems.
 *  x_out must be pre-allocated ((nsteps+1) * n). */
void ss_simulate_backward_euler(const StateSpace *sys, double h, int nsteps,
                                 const double *x0, const double *u_seq,
                                 double *x_out);

/** Trapezoidal rule (Crank-Nicolson): 2nd-order, A-stable.
 *  x_{k+1} = x_k + (h/2)*(f(x_k,u_k) + f(x_{k+1},u_{k+1}))
 *  x_out must be pre-allocated ((nsteps+1) * n). */
void ss_simulate_trapezoidal(const StateSpace *sys, double h, int nsteps,
                              const double *x0, const double *u_seq,
                              double *x_out);

/* ==========================================================================
 * L5: State Transition via Numerical Integration
 * ========================================================================== */

/** Compute forced response via convolution quadrature:
 *  x(t) = exp(A*t)*x0 + integral_0^t exp(A*(t-tau))*B*u(tau) dtau
 *  Uses composite Simpson rule for the integral.
 *  t_target is the time at which to evaluate x. */
void ss_forced_response(const StateSpace *sys, double t_target,
                        const double *x0, InputFunction u_func,
                        int quad_n, double *x_out);

/** Compute impulse response matrix h(t) = C*exp(A*t)*B + D*delta(t)
 *  at time t. h must be pre-allocated (p x m). */
void ss_impulse_response_matrix(const StateSpace *sys, double t, Matrix *h);

/* ==========================================================================
 * L5: Zero-Input and Zero-State Response Decomposition
 * ========================================================================== */

/** Zero-input response (free response): y_zi(t) = C*exp(A*t)*x0
 *  y_out must be pre-allocated (p). */
void ss_zero_input_response(const StateSpace *sys, double t,
                            const double *x0, double *y_out);

/** Zero-state response: y_zs(t) = integral_0^t C*exp(A*(t-tau))*B*u(tau) dtau
 *  + D*u(t). For continuous-time systems. Uses composite Simpson integration.
 *  y_out must be pre-allocated (p). */
void ss_zero_state_response(const StateSpace *sys, double t,
                            InputFunction u_func, double *y_out,
                            int quad_n);

/* ==========================================================================
 * L5: Discrete-Time State Equation Solutions
 * ========================================================================== */

/** Compute state at step k given initial state x0 and input sequence:
 *  x[k] = A^k*x0 + sum_{i=0}^{k-1} A^{k-1-i}*B*u[i]
 *  Uses iterative multiplication (more stable than computing A^k directly).
 *  x_out must be pre-allocated (n). */
void ss_discrete_state_at(const StateSpace *sys, int k, const double *x0,
                          const double *u_seq, double *x_out);

/** Compute A^k efficiently using binary exponentiation.
 *  Ak must be pre-allocated (n x n). */
void matrix_pow(const Matrix *A, int k, Matrix *Ak);

/* ==========================================================================
 * L8: Time-Varying State Equation Solver
 * ========================================================================== */

/** Solve time-varying state equation: dx/dt = A(t)*x + B(t)*u(t)
 *  A_func(t, A_out) evaluates A(t), B_func(t, B_out) evaluates B(t).
 *  Uses RK4 with function evaluations at each step.
 *  x_out must be pre-allocated ((nsteps+1) * n). */
typedef void (*MatrixFunction)(double t, Matrix *M_out);

void ss_simulate_tv_rk4(int n, int m, MatrixFunction A_func,
                         MatrixFunction B_func, InputFunction u_func,
                         double h, int nsteps, const double *x0,
                         double *x_out);

#endif /* SS_SOLVE_H */
