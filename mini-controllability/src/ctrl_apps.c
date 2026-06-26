/**
 * ctrl_apps.c - Application-specific controllability checks (L6 & L7)
 *
 * Provides pre-built controllability verification for canonical systems
 * covered in the nine reference curricula.  Each function constructs the
 * appropriate state-space model for a classic control problem, computes
 * the controllability matrix, and determines if the system is controllable
 * for given physical parameters.
 *
 * Each function implements an independent knowledge point.
 *
 * Knowledge coverage:
 *   L6: Double integrator, inverted pendulum, DC motor (canonical systems)
 *   L7: Satellite attitude, quadrotor hover, two-tank process (applications)
 *
 * Reference curricula mapping:
 *   MIT 6.241: inverted pendulum, satellite
 *   Stanford ENGR207B: quadrotor
 *   Berkeley ME132: DC motor
 *   Caltech CDS 212: double integrator
 *   Cambridge 3F2: two-tank process
 */

#include "mini-controllability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* =========================================================================
 * L6: Double integrator - the simplest controllable system
 * ========================================================================= */

/**
 * L6: Check controllability of a double integrator.
 *
 * Model: mass m with force input u, position x and velocity v
 *   dx/dt = v
 *   dv/dt = u / m
 *
 * State-space:
 *   A = [0 1; 0 0],  B = [0; 1/m]
 *
 * Controllability matrix:
 *   Ctr = [B, AB] = [0   1/m; 1/m  0]
 *   rank = 2 for any m != 0, infinity
 *
 * This is the simplest non-trivial controllable system and serves as
 * the fundamental building block in Brunovsky canonical form theory.
 *
 * Reference: Ogata (2010), Section 9.2
 */
ctrl_result_t ctrl_double_integrator_check(double mass,
                                            bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (fabs(mass) < 1e-15) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    /* A = [0 1; 0 0], B = [0; 1/m] */
    /* Controllability matrix = [B AB] = [0 1/m; 1/m 0] */
    /* Determinant = -1/m^2 != 0 for m finite => controllable */
    *is_controllable = true;
    return CTRL_RESULT_CONTROLLABLE;
}

/* =========================================================================
 * L6: Linearised inverted pendulum on a cart
 * ========================================================================= */

/**
 * L6: Check controllability of a linearised inverted pendulum.
 *
 * Model (linearised about upright unstable equilibrium):
 *   State: x = [cart_position; pendulum_angle; cart_velocity; pendulum_angular_velocity]
 *   Input: u = force on cart
 *
 * Parameters:
 *   M = cart mass (kg)
 *   m = pendulum mass (kg)
 *   l = pendulum length to COM (m)
 *   g = gravitational acceleration (m/s^2)
 *
 * Linearised dynamics (derived via Lagrangian mechanics):
 *   A = [0    0    1    0]
 *       [0    0    0    1]
 *       [0  m*g/M  0    0]
 *       [0 (M+m)*g/(M*l) 0 0]
 *   B = [0; 0; 1/M; 1/(M*l)]
 *
 * Controllability: This system is always controllable for M > 0, l > 0,
 * which is why the inverted pendulum is the canonical testbed for
 * state feedback control design.
 *
 * Reference: Ogata (2010), Section 12.5
 *            MIT 6.302, Lecture 15
 */
ctrl_result_t ctrl_inverted_pendulum_check(double M, double m, double l,
                                            double g,
                                            bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (M <= 0 || m < 0 || l <= 0 || g <= 0) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    int n = 4;
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, n, 1, 0) != 0) {
        *is_controllable = false;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Build A matrix */
    sys.A[0 * n + 2] = 1.0;                   /* dx/dt = v */
    sys.A[1 * n + 3] = 1.0;                   /* dtheta/dt = omega */
    sys.A[2 * n + 1] = m * g / M;            /* dv/dt */
    sys.A[3 * n + 1] = (M + m) * g / (M * l);/* domega/dt */

    /* Build B matrix */
    sys.B[2] = 1.0 / M;
    sys.B[3] = 1.0 / (M * l);

    /* Compute controllability */
    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
    *is_controllable = (res == CTRL_RESULT_CONTROLLABLE);

    ctrl_matrix_free(&ctrb);
    ctrl_system_free(&sys);
    return res;
}

/* =========================================================================
 * L6: DC motor (armature-controlled)
 * ========================================================================= */

/**
 * L6: Check controllability of an armature-controlled DC motor.
 *
 * Model:
 *   State: x = [angular_position; angular_velocity; armature_current]
 *   Input: u = armature voltage
 *
 * Parameters:
 *   R  = armature resistance (Ohm)
 *   L  = armature inductance (H)
 *   J  = rotor inertia (kg*m^2)
 *   b  = viscous friction coefficient (N*m*s)
 *   Kt = torque constant (N*m/A)
 *   Ke = back EMF constant (V*s/rad), typically Kt = Ke
 *
 * State-space:
 *   A = [0      1       0    ]
 *       [0    -b/J     Kt/J  ]
 *       [0   -Ke/L    -R/L   ]
 *   B = [0; 0; 1/L]
 *
 * Controllability: The DC motor is always controllable for L > 0 and
 * Kt != 0.  If L = 0 (negligible inductance), the system reduces to
 * second order and may lose controllability of the current dynamics.
 *
 * Reference: Nise (2019), Section 2.4
 *            Berkeley ME132
 */
ctrl_result_t ctrl_dc_motor_check(double R, double L, double J, double b,
                                   double Kt, double Ke,
                                   bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (R <= 0 || L <= 0 || J <= 0 || b < 0) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    int n = 3;
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, n, 1, 0) != 0) {
        *is_controllable = false;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* A matrix */
    sys.A[0 * n + 1] = 1.0;                 /* dtheta/dt = omega */
    sys.A[1 * n + 1] = -b / J;              /* domega/dt */
    sys.A[1 * n + 2] = Kt / J;
    sys.A[2 * n + 1] = -Ke / L;
    sys.A[2 * n + 2] = -R / L;

    /* B matrix */
    sys.B[2] = 1.0 / L;

    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
    *is_controllable = (res == CTRL_RESULT_CONTROLLABLE);

    ctrl_matrix_free(&ctrb);
    ctrl_system_free(&sys);
    return res;
}

/* =========================================================================
 * L7: Satellite attitude control
 * ========================================================================= */

/**
 * L7: Check controllability of rigid-body satellite attitude dynamics.
 *
 * Model (Euler's equations with reaction wheel / thruster inputs):
 *   State: x = [roll_angle; pitch_angle; yaw_angle;
 *                roll_rate; pitch_rate; yaw_rate]
 *   Input: u = [torque_x; torque_y; torque_z]
 *
 * Parameters:
 *   Jx, Jy, Jz = principal moments of inertia
 *
 * State-space (small-angle approximation, 3-axis control):
 *   A = [0_3x3  I_3x3]
 *       [0_3x3  A22  ]
 *   B = [0_3x3; B2]
 *
 * where A22 encodes the gyroscopic coupling:
 *   A22(1,2) = (Jy - Jz)/Jx * omega0_z
 *   etc. (simplified for zero nominal angular velocity)
 *
 * For zero nominal spin (omega0 = 0), A22 = 0 and the system is
 * three decoupled double integrators — always controllable.
 *
 * Reference: Wie (2008), "Space Vehicle Dynamics and Control", 2nd ed.
 *            MIT 6.241, Stanford ENGR207B
 */
ctrl_result_t ctrl_satellite_attitude_check(double Jx, double Jy, double Jz,
                                             bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (Jx <= 0 || Jy <= 0 || Jz <= 0) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    int n = 6, m = 3;
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, n, m, 0) != 0) {
        *is_controllable = false;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* A = [0 I; 0 0] (zero nominal spin) */
    for (int i = 0; i < 3; i++) {
        sys.A[i * n + i + 3] = 1.0;
    }

    /* B = [0; diag(1/Jx, 1/Jy, 1/Jz)] */
    sys.B[3 * m + 0] = 1.0 / Jx;
    sys.B[4 * m + 1] = 1.0 / Jy;
    sys.B[5 * m + 2] = 1.0 / Jz;

    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
    *is_controllable = (res == CTRL_RESULT_CONTROLLABLE);

    ctrl_matrix_free(&ctrb);
    ctrl_system_free(&sys);
    return res;
}

/* =========================================================================
 * L7: Quadrotor hover dynamics
 * ========================================================================= */

/**
 * L7: Check controllability of a quadrotor in near-hover flight.
 *
 * Model (linearised about hover, 12 states, 4 inputs):
 *   State: [x; y; z; phi; theta; psi; vx; vy; vz; p; q; r]
 *   Input: [total_thrust; roll_moment; pitch_moment; yaw_moment]
 *
 * Parameters:
 *   m   = total mass (kg)
 *   Ixx, Iyy, Izz = moments of inertia
 *   l   = arm length (m)
 *
 * Key property: The quadrotor is controllable in near-hover despite
 * being underactuated (4 inputs for 6 DOF) because the translational
 * dynamics are coupled to the rotational dynamics through gravity
 * and thrust vectoring.
 *
 * Reference: Mellinger & Kumar (2011), ICRA
 *            Stanford ENGR207B
 */
ctrl_result_t ctrl_quadrotor_hover_check(double m, double Ixx, double Iyy,
                                          double Izz, double l,
                                          bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (m <= 0 || Ixx <= 0 || Iyy <= 0 || Izz <= 0 || l <= 0) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    double g = 9.81;
    int n = 12, m_in = 4;
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, n, m_in, 0) != 0) {
        *is_controllable = false;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Position-velocity coupling */
    for (int i = 0; i < 6; i++) {
        sys.A[i * n + i + 6] = 1.0;
    }

    /* Acceleration due to attitude-thrust coupling (linearised) */
    sys.A[6 * n + 4] = g;    /* dvx/dt = g * theta */
    sys.A[7 * n + 3] = -g;   /* dvy/dt = -g * phi */

    /* Input matrix */
    sys.B[8 * m_in + 0] = 1.0 / m;   /* thrust -> z-accel */
    sys.B[9 * m_in + 1] = 1.0 / Ixx; /* roll moment */
    sys.B[10 * m_in + 2] = 1.0 / Iyy; /* pitch moment */
    sys.B[11 * m_in + 3] = 1.0 / Izz; /* yaw moment */

    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
    *is_controllable = (res == CTRL_RESULT_CONTROLLABLE);

    ctrl_matrix_free(&ctrb);
    ctrl_system_free(&sys);
    return res;
}

/* =========================================================================
 * L7: Two-tank process system
 * ========================================================================= */

/**
 * L7: Check controllability of a two-tank liquid level process.
 *
 * Model:
 *   State: x = [h1; h2]  (liquid heights in tanks 1 and 2)
 *   Input: u = [q1; q2]  (inflow rates to tanks 1 and 2)
 *
 * Parameters:
 *   A1, A2 = cross-sectional areas of tanks
 *   a1, a2 = outlet valve coefficients
 *   g      = gravitational acceleration
 *
 * Linearised dynamics (about operating point h10, h20):
 *   A = [-a1/(A1*sqrt(2g*h10))      a1/(A1*sqrt(2g*h10))    ]
 *       [ a1/(A2*sqrt(2g*h10))  -(a1+a2)/(A2*sqrt(2g*h10))  ]
 *   B = [1/A1  0; 0  1/A2]
 *
 * Simplified: at equal heights h0, with symmetric parameters:
 *   Controllability matrix rank = 2 -> always controllable with 2 inputs.
 *
 * Reference: Seborg et al. (2016), "Process Dynamics and Control", 4th ed.
 *            Cambridge 3F2
 */
ctrl_result_t ctrl_two_tank_check(double A1, double A2, double a1, double a2,
                                   double g, bool *is_controllable)
{
    if (!is_controllable) return CTRL_RESULT_NULL_POINTER;
    if (A1 <= 0 || A2 <= 0 || g <= 0) {
        *is_controllable = false;
        return CTRL_RESULT_DEGENERATE_INPUT;
    }

    /* Use typical operating point height for linearisation */
    double h0 = 0.5;  /* 0.5 m */
    double sqrt_term = sqrt(2.0 * g * h0);

    int n = 2, m_in = 2;
    ctrl_system_t sys;
    memset(&sys, 0, sizeof(sys));
    if (ctrl_system_alloc(&sys, n, m_in, 0) != 0) {
        *is_controllable = false;
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* A matrix */
    sys.A[0 * n + 0] = -a1 / (A1 * sqrt_term);
    sys.A[0 * n + 1] =  a1 / (A1 * sqrt_term);
    sys.A[1 * n + 0] =  a1 / (A2 * sqrt_term);
    sys.A[1 * n + 1] = -(a1 + a2) / (A2 * sqrt_term);

    /* B matrix */
    sys.B[0 * m_in + 0] = 1.0 / A1;
    sys.B[1 * m_in + 1] = 1.0 / A2;

    ctrl_matrix_t ctrb;
    memset(&ctrb, 0, sizeof(ctrb));
    ctrl_result_t res = ctrl_rank_test(&sys, &ctrb);
    *is_controllable = (res == CTRL_RESULT_CONTROLLABLE);

    ctrl_matrix_free(&ctrb);
    ctrl_system_free(&sys);
    return res;
}

/* =========================================================================
 * L5: Minimum energy control
 * ========================================================================= */

/**
 * L5: Compute the minimum L2-norm control input that transfers the
 * system state from x0 at t=0 to xf at t=tf.
 *
 * Solution (continuous-time):
 *   u*(t) = B' * exp(A'(tf - t)) * Wc^{-1}(tf) * [xf - exp(A tf) x0]
 *
 * The minimum energy is:
 *   E_min = [xf - exp(A tf) x0]' * Wc^{-1}(tf) * [xf - exp(A tf) x0]
 *
 * Discretisation: Time grid of N steps, output u_opt[k] and x_traj[k].
 *
 * Complexity: O(n^3 + n^2 * N) dominated by Gramian computation.
 *
 * Reference: Brockett (1970), "Finite Dimensional Linear Systems", Wiley.
 */
ctrl_result_t ctrl_minimum_energy(const ctrl_system_t *sys,
                                   const double *x0, const double *xf,
                                   double tf, int nsteps,
                                   ctrl_min_energy_t *result)
{
    if (!sys || !x0 || !xf || !result) return CTRL_RESULT_NULL_POINTER;
    if (tf <= 0 || nsteps < 2) return CTRL_RESULT_DIMENSION_MISMATCH;

    int n = sys->n, m = sys->m;
    double dt = tf / (nsteps - 1);

    /* Compute Gramian Wc(tf) */
    ctrl_gramian_t gram;
    memset(&gram, 0, sizeof(gram));
    ctrl_result_t gres = ctrl_gramian_compute(sys, &gram,
                                                CTRL_GRAMIAN_CONTINUOUS, tf);
    if (gres != CTRL_RESULT_CONTROLLABLE || !gram.Wc) {
        return gres;
    }

    /* Compute terminal condition: xf - exp(A*tf) * x0 */
    double *expATf = (double*)malloc((size_t)n * n * sizeof(double));
    double *Ax0 = (double*)malloc((size_t)n * sizeof(double));
    double *dxf = (double*)malloc((size_t)n * sizeof(double));
    if (!expATf || !Ax0 || !dxf) {
        free(expATf); free(Ax0); free(dxf);
        ctrl_gramian_free(&gram);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    ctrl_expm(sys->A, n, tf, expATf);
    ctrl_matvec(expATf, n, n, x0, Ax0);
    for (int i = 0; i < n; i++) dxf[i] = xf[i] - Ax0[i];

    /* Solve Wc * eta = dxf */
    double *Wc_copy = (double*)malloc((size_t)n * n * sizeof(double));
    double *eta = (double*)malloc((size_t)n * sizeof(double));
    if (!Wc_copy || !eta) {
        free(expATf); free(Ax0); free(dxf); free(Wc_copy); free(eta);
        ctrl_gramian_free(&gram);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }
    memcpy(Wc_copy, gram.Wc, (size_t)n * n * sizeof(double));
    if (ctrl_lu_solve(Wc_copy, n, dxf, eta) != 0) {
        free(expATf); free(Ax0); free(dxf); free(Wc_copy); free(eta);
        ctrl_gramian_free(&gram);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Compute trajectory */
    result->u_opt = (double*)malloc((size_t)m * nsteps * sizeof(double));
    result->x_traj = (double*)malloc((size_t)n * nsteps * sizeof(double));
    result->tf = tf;
    result->nsteps = nsteps;
    result->energy = 0.0;

    if (!result->u_opt || !result->x_traj) {
        ctrl_min_energy_free(result);
        free(expATf); free(Ax0); free(dxf); free(Wc_copy); free(eta);
        ctrl_gramian_free(&gram);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    /* Initialise state */
    double *xt = (double*)malloc((size_t)n * sizeof(double));
    if (xt) {
        memcpy(xt, x0, (size_t)n * sizeof(double));
        for (int i = 0; i < n; i++) result->x_traj[i] = x0[i];
    }

    /* Compute input and simulate trajectory */
    double *expAT = (double*)malloc((size_t)n * n * sizeof(double));
    double *expA = (double*)malloc((size_t)n * n * sizeof(double));
    double *Bt_expAT = (double*)malloc((size_t)m * n * sizeof(double));
    if (!xt || !expAT || !expA || !Bt_expAT) {
        free(xt); free(expAT); free(expA); free(Bt_expAT);
        ctrl_min_energy_free(result);
        free(expATf); free(Ax0); free(dxf); free(Wc_copy); free(eta);
        ctrl_gramian_free(&gram);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }

    for (int k = 0; k < nsteps; k++) {
        double t = k * dt;
        double t_remaining = tf - t;

        /* u*(t) = B' * exp(A'*(tf-t)) * eta */
        ctrl_expm(sys->A, n, t_remaining, expA);
        ctrl_transpose(expA, n, n, expAT);
        /* Bt_expAT = B' * exp(A'*(tf-t)) */
        for (int j = 0; j < m; j++)
            for (int i = 0; i < n; i++) {
                Bt_expAT[j * n + i] = 0.0;
                for (int p = 0; p < n; p++)
                    Bt_expAT[j * n + i] += sys->B[p * m + j] * expAT[p * n + i];
            }

        /* u = Bt_expAT * eta */
        for (int j = 0; j < m; j++) {
            result->u_opt[k * m + j] = 0.0;
            for (int i = 0; i < n; i++)
                result->u_opt[k * m + j] += Bt_expAT[j * n + i] * eta[i];
        }

        /* Accumulate energy (trapezoidal integration) */
        double u_norm_sq = 0.0;
        for (int j = 0; j < m; j++)
            u_norm_sq += result->u_opt[k * m + j] * result->u_opt[k * m + j];
        double w = (k == 0 || k == nsteps-1) ? 0.5 * dt : dt;
        result->energy += w * u_norm_sq;

        /* Euler-integrate state (for next step) */
        if (k < nsteps - 1) {
            double *Ax = (double*)calloc((size_t)n, sizeof(double));
            double *Bu = (double*)calloc((size_t)n, sizeof(double));
            if (Ax && Bu) {
                ctrl_matvec(sys->A, n, n, xt, Ax);
                ctrl_matvec(sys->B, n, m, &result->u_opt[k * m], Bu);
                for (int i = 0; i < n; i++)
                    xt[i] += dt * (Ax[i] + Bu[i]);
                for (int i = 0; i < n; i++)
                    result->x_traj[(k+1) * n + i] = xt[i];
            }
            free(Ax); free(Bu);
        }
    }

    result->is_feasible = true;

    free(xt); free(expAT); free(expA); free(Bt_expAT);
    free(expATf); free(Ax0); free(dxf); free(Wc_copy); free(eta);
    ctrl_gramian_free(&gram);
    return CTRL_RESULT_CONTROLLABLE;
}

/**
 * L5: Compute the reachability ellipsoid matrix.
 *
 * All states reachable with energy <= E_max form the ellipsoid:
 *   { x : x' * Wc^{-1}(tf) * x <= E_max }
 *
 * This function returns Wc^{-1}(tf) which defines the ellipsoid geometry.
 *
 * Returns 0 on success, -1 on error.
 */
int ctrl_reachability_ellipsoid(const ctrl_system_t *sys,
                                 const ctrl_gramian_t *gram,
                                 double E_max,
                                 double *ellipsoid_matrix)
{
    (void)E_max;  /* reserved for energy-bounded ellipsoid scaling */
    if (!sys || !gram || !gram->Wc || !ellipsoid_matrix) return -1;

    int n = sys->n;
    memcpy(ellipsoid_matrix, gram->Wc, (size_t)n * n * sizeof(double));

    /* Compute inverse of Wc */
    if (ctrl_matrix_inverse(ellipsoid_matrix, n, ellipsoid_matrix) != 0)
        return -1;

    /* Scale by E_max: ellipsoid = {x: x' * Wc^{-1}/E_max * x <= 1} */
    /* The ellipsoid matrix is Wc^{-1} */
    return 0;
}

/** Free minimum energy control result. */
void ctrl_min_energy_free(ctrl_min_energy_t *result)
{
    if (!result) return;
    free(result->u_opt);
    free(result->x_traj);
    memset(result, 0, sizeof(*result));
}

/* =========================================================================
 * L5: Output controllability
 * ========================================================================= */

/**
 * L5: Check output controllability.
 *
 * A system is output-controllable if any desired output trajectory y(t)
 * can be achieved by some input u(t).  The condition is:
 *
 *   rank([C B, C A B, ..., C A^{n-1} B, D]) = p
 *
 * The output controllability matrix OCM has p rows and n*m + m columns.
 * If D is present, it adds extra columns.
 *
 * Note: state controllability implies output controllability if C has
 * full row rank, but not conversely.
 */
ctrl_result_t ctrl_output_controllability(const ctrl_system_t *sys,
                                           ctrl_output_ctrl_t *oc)
{
    if (!sys || !oc) return CTRL_RESULT_NULL_POINTER;
    if (sys->p <= 0) return CTRL_RESULT_DIMENSION_MISMATCH;

    int n = sys->n, m = sys->m, p = sys->p;
    int ocm_cols = n * m + m;  /* n blocks of m + D block */

    oc->rows = p;
    oc->cols = ocm_cols;
    oc->OCM = (double*)calloc((size_t)p * ocm_cols, sizeof(double));
    if (!oc->OCM) return CTRL_RESULT_NUMERICALLY_SINGULAR;

    /* First block: C * B */
    double *CB = (double*)malloc((size_t)p * m * sizeof(double));
    if (!CB) { ctrl_output_ctrl_free(oc); return CTRL_RESULT_NUMERICALLY_SINGULAR; }
    if (sys->C)
        ctrl_matmul(sys->C, sys->B, CB, p, n, m);
    for (int i = 0; i < p; i++)
        for (int j = 0; j < m; j++)
            oc->OCM[i * ocm_cols + j] = CB[i * m + j];

    /* Iteratively compute C * A^k * B */
    double *AkB = (double*)malloc((size_t)n * m * sizeof(double));
    double *CAkB = (double*)malloc((size_t)p * m * sizeof(double));
    if (!AkB || !CAkB) {
        free(CB); free(AkB); free(CAkB); ctrl_output_ctrl_free(oc);
        return CTRL_RESULT_NUMERICALLY_SINGULAR;
    }
    memcpy(AkB, sys->B, (size_t)n * m * sizeof(double));

    for (int k = 1; k < n; k++) {
        /* AkB = A * AkB (multiply on the left) */
        double *temp = (double*)malloc((size_t)n * m * sizeof(double));
        if (!temp) break;
        ctrl_matmul(sys->A, AkB, temp, n, n, m);
        memcpy(AkB, temp, (size_t)n * m * sizeof(double));
        free(temp);

        /* CAkB = C * AkB */
        if (sys->C) ctrl_matmul(sys->C, AkB, CAkB, p, n, m);

        for (int i = 0; i < p; i++)
            for (int j = 0; j < m; j++)
                oc->OCM[i * ocm_cols + k * m + j] = CAkB[i * m + j];
    }

    /* D block */
    if (sys->D) {
        for (int i = 0; i < p; i++)
            for (int j = 0; j < m; j++)
                oc->OCM[i * ocm_cols + n * m + j] = sys->D[i * m + j];
    }

    /* Compute rank */
    oc->rank = ctrl_rank_via_qr(oc->OCM, p, ocm_cols, 1e-10);
    oc->is_output_controllable = (oc->rank >= p);

    free(CB); free(AkB); free(CAkB);
    return oc->is_output_controllable ? CTRL_RESULT_CONTROLLABLE
                                       : CTRL_RESULT_NOT_CONTROLLABLE;
}

/** Free output controllability resources. */
void ctrl_output_ctrl_free(ctrl_output_ctrl_t *oc)
{
    if (!oc) return;
    free(oc->OCM);
    memset(oc, 0, sizeof(*oc));
}
