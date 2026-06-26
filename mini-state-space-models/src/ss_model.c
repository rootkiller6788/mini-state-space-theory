/**
 * @file ss_model.c
 * @brief State-space model construction, manipulation, simulation (L1-L6)
 *
 * Implements:
 * - L1: State-space model types, construction, state vectors
 * - L2: State transition matrix, step/impulse responses, transfer functions
 * - L5: RK4 simulation, discrete simulation, interconnections
 * - L6: Canonical realizations (controllable, observable, modal, Jordan)
 * - L8: Balanced truncation model reduction
 *
 * Courses: MIT 6.241, Stanford ENGR207B, Berkeley ME232, Caltech CDS110
 * Textbook: Chen (1999), Ogata (2010), Kailath (1980)
 */

#include "ss_model.h"
#include "ss_matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==========================================================================
 * State-Space Model Construction (L1)
 * ========================================================================== */

StateSpace ss_alloc(int n, int m, int p, SSTimeDomain domain) {
    StateSpace sys;
    sys.n = n; sys.m = m; sys.p = p; sys.domain = domain; sys.owns_data = 1;
    sys.A = matrix_alloc(n, n); sys.B = matrix_alloc(n, m);
    sys.C = matrix_alloc(p, n); sys.D = matrix_alloc(p, m);
    if (!sys.A.data || !sys.B.data || !sys.C.data || !sys.D.data) {
        ss_free(&sys); sys.n = 0; sys.m = 0; sys.p = 0; sys.owns_data = 0;
    }
    return sys;
}

void ss_free(StateSpace *sys) {
    if (sys && sys->owns_data) {
        matrix_free(&sys->A); matrix_free(&sys->B);
        matrix_free(&sys->C); matrix_free(&sys->D);
        sys->owns_data = 0;
    }
}

StateSpace ss_copy(const StateSpace *sys) {
    StateSpace cpy = ss_alloc(sys->n, sys->m, sys->p, sys->domain);
    if (cpy.owns_data) {
        memcpy(cpy.A.data, sys->A.data, (size_t)sys->n*sys->n*sizeof(double));
        memcpy(cpy.B.data, sys->B.data, (size_t)sys->n*sys->m*sizeof(double));
        memcpy(cpy.C.data, sys->C.data, (size_t)sys->p*sys->n*sizeof(double));
        memcpy(cpy.D.data, sys->D.data, (size_t)sys->p*sys->m*sizeof(double));
    }
    return cpy;
}

void ss_set_A(StateSpace *sys, const double *A_data) {
    if (sys && sys->A.data) memcpy(sys->A.data, A_data, (size_t)sys->n*sys->n*sizeof(double));
}
void ss_set_B(StateSpace *sys, const double *B_data) {
    if (sys && sys->B.data) memcpy(sys->B.data, B_data, (size_t)sys->n*sys->m*sizeof(double));
}
void ss_set_C(StateSpace *sys, const double *C_data) {
    if (sys && sys->C.data) memcpy(sys->C.data, C_data, (size_t)sys->p*sys->n*sizeof(double));
}
void ss_set_D(StateSpace *sys, const double *D_data) {
    if (sys && sys->D.data) memcpy(sys->D.data, D_data, (size_t)sys->p*sys->m*sizeof(double));
}

int ss_check_consistency(const StateSpace *sys) {
    if (!sys || sys->n <= 0) return 0;
    if (!sys->A.data || sys->A.rows!=sys->n || sys->A.cols!=sys->n) return 0;
    if (!sys->B.data || sys->B.rows!=sys->n || sys->B.cols!=sys->m) return 0;
    if (!sys->C.data || sys->C.rows!=sys->p || sys->C.cols!=sys->n) return 0;
    if (!sys->D.data || sys->D.rows!=sys->p || sys->D.cols!=sys->m) return 0;
    return 1;
}

/* ==========================================================================
 * State Vector Operations (L2)
 * ========================================================================== */

StateVector sv_alloc(int n) {
    StateVector sv; sv.n = n; sv.owner = 1;
    sv.data = (double*)calloc((size_t)n, sizeof(double));
    if (!sv.data) { sv.n = 0; sv.owner = 0; }
    return sv;
}

void sv_free(StateVector *x) {
    if (x && x->owner && x->data) { free(x->data); x->data = NULL; x->n = 0; x->owner = 0; }
}

void ss_state_derivative(const StateSpace *sys, const double *x, const double *u, double *dx) {
    int n = sys->n, m = sys->m;
    for (int i = 0; i < n; i++) {
        dx[i] = 0.0;
        for (int j = 0; j < n; j++) dx[i] += sys->A.data[i*n+j] * x[j];
        for (int j = 0; j < m; j++) dx[i] += sys->B.data[i*m+j] * u[j];
    }
}

void ss_output(const StateSpace *sys, const double *x, const double *u, double *y) {
    int p = sys->p, n = sys->n, m = sys->m;
    for (int i = 0; i < p; i++) {
        y[i] = 0.0;
        for (int j = 0; j < n; j++) y[i] += sys->C.data[i*n+j] * x[j];
        for (int j = 0; j < m; j++) y[i] += sys->D.data[i*m+j] * u[j];
    }
}

void ss_state_next(const StateSpace *sys, const double *x, const double *u, double *x_next) {
    int n = sys->n, m = sys->m;
    for (int i = 0; i < n; i++) {
        x_next[i] = 0.0;
        for (int j = 0; j < n; j++) x_next[i] += sys->A.data[i*n+j] * x[j];
        for (int j = 0; j < m; j++) x_next[i] += sys->B.data[i*m+j] * u[j];
    }
}

/* ==========================================================================
 * State Transition Matrix: Phi(t) = exp(A*t) (L2)
 * ========================================================================== */

void ss_transition_matrix(const StateSpace *sys, double t, Matrix *Phi) {
    if (!sys || !Phi) return;
    if (fabs(t) < 1e-15) { matrix_eye(Phi); return; }
    Matrix At = matrix_alloc(sys->n, sys->n);
    matrix_scale(&sys->A, t, &At);
    matrix_exp(&At, Phi);
    matrix_free(&At);
}

/* ==========================================================================
 * RK4 Simulation (L5)
 * ========================================================================== */

SystemResponse ss_simulate_rk4(const StateSpace *sys, double tspan[2],
                                int npoints, const double *x0, InputFunction u_func) {
    SystemResponse resp;
    resp.npoints = npoints; resp.p = sys->p; resp.n = sys->n;
    resp.t = (double*)malloc((size_t)npoints*sizeof(double));
    resp.y = (double*)malloc((size_t)npoints*sys->p*sizeof(double));
    resp.x = (double*)malloc((size_t)npoints*sys->n*sizeof(double));
    if (!resp.t||!resp.y||!resp.x) {
        if(resp.t) free(resp.t);
        if(resp.y) free(resp.y);
        if(resp.x) free(resp.x);
        resp.t=NULL; resp.y=NULL; resp.x=NULL; resp.npoints=0; return resp; }

    double dt = (tspan[1]-tspan[0])/(double)(npoints-1);
    int n=sys->n, m=sys->m, p=sys->p;
    double *x=(double*)malloc((size_t)n*sizeof(double));
    double *k1=(double*)malloc((size_t)n*sizeof(double));
    double *k2=(double*)malloc((size_t)n*sizeof(double));
    double *k3=(double*)malloc((size_t)n*sizeof(double));
    double *k4=(double*)malloc((size_t)n*sizeof(double));
    double *xt=(double*)malloc((size_t)n*sizeof(double));
    double *u=(double*)calloc((size_t)m,sizeof(double));
    for(int i=0;i<n;i++) x[i]=x0[i];

    for(int step=0;step<npoints;step++){
        double t=tspan[0]+step*dt; resp.t[step]=t;
        for(int i=0;i<n;i++) resp.x[step*n+i]=x[i];
        if(u_func) u_func(t,u,m);
        ss_output(sys,x,u,&resp.y[step*p]);
        if(step<npoints-1){
            ss_state_derivative(sys,x,u,k1);
            for(int i=0;i<n;i++) xt[i]=x[i]+0.5*dt*k1[i];
            if(u_func) u_func(t+0.5*dt,u,m);
            ss_state_derivative(sys,xt,u,k2);
            for(int i=0;i<n;i++) xt[i]=x[i]+0.5*dt*k2[i];
            ss_state_derivative(sys,xt,u,k3);
            for(int i=0;i<n;i++) xt[i]=x[i]+dt*k3[i];
            if(u_func) u_func(t+dt,u,m);
            ss_state_derivative(sys,xt,u,k4);
            for(int i=0;i<n;i++) x[i]+=(dt/6.0)*(k1[i]+2.0*k2[i]+2.0*k3[i]+k4[i]);
        }
    }
    free(x);free(k1);free(k2);free(k3);free(k4);free(xt);free(u);
    return resp;
}

SystemResponse ss_simulate_discrete(const StateSpace *sys, int k_start,
                                     int k_end, const double *x0, const double *u_seq) {
    SystemResponse resp;
    int nsteps=k_end-k_start+1;
    resp.npoints=nsteps; resp.p=sys->p; resp.n=sys->n;
    resp.t=(double*)malloc((size_t)nsteps*sizeof(double));
    resp.y=(double*)malloc((size_t)nsteps*sys->p*sizeof(double));
    resp.x=(double*)malloc((size_t)nsteps*sys->n*sizeof(double));
    if(!resp.t||!resp.y||!resp.x){
        if(resp.t)free(resp.t);
        if(resp.y)free(resp.y);
        if(resp.x)free(resp.x);
        resp.t=NULL;resp.y=NULL;resp.x=NULL;resp.npoints=0;return resp;}
    int n=sys->n,m=sys->m,p=sys->p;
    double *x=(double*)malloc((size_t)n*sizeof(double));
    double *xn=(double*)malloc((size_t)n*sizeof(double));
    for(int i=0;i<n;i++) x[i]=x0[i];
    for(int step=0;step<nsteps;step++){
        resp.t[step]=(double)(k_start+step);
        for(int i=0;i<n;i++) resp.x[step*n+i]=x[i];
        const double *uk=u_seq?&u_seq[step*m]:NULL;
        ss_output(sys,x,uk,&resp.y[step*p]);
        if(step<nsteps-1){ss_state_next(sys,x,uk,xn);for(int i=0;i<n;i++)x[i]=xn[i];}
    }
    free(x);free(xn);return resp;
}

void resp_free(SystemResponse *resp) {
    if(resp){free(resp->t);free(resp->y);free(resp->x);resp->t=NULL;resp->y=NULL;resp->x=NULL;resp->npoints=0;}
}

/* ==========================================================================
 * Step and Impulse Response (L2)
 * ========================================================================== */

static void step_input(double t, double *u, int m) {
    (void)t; for (int i = 0; i < m; i++) u[i] = 1.0;
}

SystemResponse ss_step_response(const StateSpace *sys, double t_end, int npoints) {
    double tspan[2] = {0.0, t_end};
    double *x0 = (double*)calloc((size_t)sys->n, sizeof(double));
    SystemResponse resp = ss_simulate_rk4(sys, tspan, npoints, x0, step_input);
    free(x0); return resp;
}

SystemResponse ss_impulse_response(const StateSpace *sys, double t_end, int npoints) {
    double tspan[2] = {0.0, t_end};
    double *x0 = (double*)calloc((size_t)sys->n, sizeof(double));
    for (int i = 0; i < sys->n; i++) x0[i] = sys->B.data[i];
    SystemResponse resp = ss_simulate_rk4(sys, tspan, npoints, x0, NULL);
    free(x0); return resp;
}

/* ==========================================================================
 * Transfer Function from State-Space via Faddeev-Leverrier (L2, L4)
 *
 * G(s) = C*(sI-A)^{-1}*B + D = num(s)/den(s)
 * Algorithm (Faddeev-Leverrier):
 *   R_0 = I, a_n = 1
 *   For k = 1..n:
 *     a_{n-k} = -trace(A*R_{k-1}) / k
 *     b_{n-k} = C * R_{k-1} * B  (for strictly proper part)
 *     R_k = A * R_{k-1} + a_{n-k} * I
 *   Then add D * den(s) to numerator for biproper case.
 *
 * This is the most numerically stable method for SISO systems.
 * ========================================================================== */

TransferFunction ss_to_tf(const StateSpace *sys) {
    TransferFunction tf;
    tf.num = NULL; tf.den = NULL; tf.num_order = 0; tf.den_order = 0;
    if (sys->m != 1 || sys->p != 1) return tf;

    int n = sys->n;
    tf.den_order = n; tf.num_order = n;
    tf.den = (double*)calloc((size_t)n + 1, sizeof(double));
    tf.num = (double*)calloc((size_t)n + 1, sizeof(double));
    if (!tf.den || !tf.num) { tf_free(&tf); return tf; }

    Matrix R = matrix_alloc(n, n);
    Matrix RA = matrix_alloc(n, n);
    matrix_eye(&R);
    tf.den[n] = 1.0;

    for (int k = 1; k <= n; k++) {
        /* RA = R_{k-1} * A */
        matrix_mul(&R, &sys->A, &RA);
        double tr = matrix_trace(&RA);
        double a = -tr / (double)k;
        tf.den[n - k] = a;

        /* Numerator coefficient: b_{n-k} = C * R_{k-1} * B */
        double b_val = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                b_val += sys->C.data[i] * R.data[i*n + j] * sys->B.data[j];
        tf.num[n - k] = b_val;

        /* R_k = RA + a * I (using RA = R_{k-1}*A, then add a*I) */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                R.data[i*n + j] = RA.data[i*n + j] + ((i == j) ? a : 0.0);
        }
    }

    /* Add feedthrough D contribution to numerator */
    for (int i = 0; i <= n; i++)
        tf.num[i] += sys->D.data[0] * tf.den[i];

    /* Shift numerator coefficients to align with standard form */
    /* num(s) = b0 + b1*s + ... + bn*s^n */
    /* den(s) = a0 + a1*s + ... + an*s^n with an=1 */

    matrix_free(&R); matrix_free(&RA);
    return tf;
}

void tf_free(TransferFunction *tf) {
    if (tf) {
        free(tf->num); tf->num = NULL;
        free(tf->den); tf->den = NULL;
        tf->num_order = 0; tf->den_order = 0;
    }
}

int tf_eval(const TransferFunction *tf, double sigma, double omega,
            double *re_out, double *im_out) {
    if (!tf || !tf->num || !tf->den) return -1;
    /* Evaluate num(s)/den(s) at s = sigma + j*omega using Horner's method
     * for complex polynomials. Compute s^k iteratively. */
    double nr = 0.0, ni = 0.0, dr = 0.0, di = 0.0;
    int n = tf->num_order, d = tf->den_order;

    /* Evaluate denominator: sum den[k] * s^k, k=0..d */
    for (int k = 0; k <= d; k++) {
        if (fabs(tf->den[k]) < 1e-30) continue;
        double sk_r = 1.0, sk_i = 0.0;
        for (int p = 0; p < k; p++) {
            double nr2 = sk_r*sigma - sk_i*omega;
            double ni2 = sk_r*omega + sk_i*sigma;
            sk_r = nr2; sk_i = ni2;
        }
        dr += tf->den[k] * sk_r;
        di += tf->den[k] * sk_i;
    }

    /* Evaluate numerator */
    for (int k = 0; k <= n; k++) {
        if (fabs(tf->num[k]) < 1e-30) continue;
        double sk_r = 1.0, sk_i = 0.0;
        for (int p = 0; p < k; p++) {
            double nr2 = sk_r*sigma - sk_i*omega;
            double ni2 = sk_r*omega + sk_i*sigma;
            sk_r = nr2; sk_i = ni2;
        }
        nr += tf->num[k] * sk_r;
        ni += tf->num[k] * sk_i;
    }

    double dm2 = dr*dr + di*di;
    if (dm2 < 1e-15) return -1;
    *re_out = (nr*dr + ni*di) / dm2;
    *im_out = (ni*dr - nr*di) / dm2;
    return 0;
}

int ss_dc_gain(const StateSpace *sys, Matrix *gain) {
    if (!sys || !gain) return -1;
    if (gain->rows != sys->p || gain->cols != sys->m) return -1;

    if (sys->domain == SS_CONTINUOUS) {
        Matrix A_inv = matrix_alloc(sys->n, sys->n);
        if (matrix_inv(&sys->A, &A_inv) != 0) { matrix_free(&A_inv); return -1; }
        Matrix CAinv = matrix_alloc(sys->p, sys->n);
        matrix_mul(&sys->C, &A_inv, &CAinv);
        Matrix neg_CAinv = matrix_alloc(sys->p, sys->n);
        matrix_scale(&CAinv, -1.0, &neg_CAinv);
        matrix_mul(&neg_CAinv, &sys->B, gain);
        matrix_add(gain, &sys->D, gain);
        matrix_free(&A_inv); matrix_free(&CAinv); matrix_free(&neg_CAinv);
    } else {
        Matrix I = matrix_alloc(sys->n, sys->n); matrix_eye(&I);
        Matrix ImA = matrix_alloc(sys->n, sys->n);
        matrix_sub(&I, &sys->A, &ImA);
        Matrix ImA_inv = matrix_alloc(sys->n, sys->n);
        if (matrix_inv(&ImA, &ImA_inv) != 0) {
            matrix_free(&I); matrix_free(&ImA); matrix_free(&ImA_inv); return -1;
        }
        Matrix Cinv = matrix_alloc(sys->p, sys->n);
        matrix_mul(&sys->C, &ImA_inv, &Cinv);
        matrix_mul(&Cinv, &sys->B, gain);
        matrix_add(gain, &sys->D, gain);
        matrix_free(&I); matrix_free(&ImA); matrix_free(&ImA_inv); matrix_free(&Cinv);
    }
    return 0;
}

/* ==========================================================================
 * Frequency Response: G(j*omega) = C*(j*omega*I - A)^{-1}*B + D (L2, L5)
 *
 * Solves the 2n x 2n real linear system:
 *   [ -A   -omega*I ] [ Xr ] = [ B ]
 *   [ omega*I  -A   ] [ Xi ]   [ 0 ]
 * Then G = C*Xr + j*C*Xi + D.
 * ========================================================================== */

FrequencyPoint ss_freq_response(const StateSpace *sys, double omega) {
    FrequencyPoint fp; fp.omega = omega; fp.magnitude=0; fp.phase=0; fp.real=0; fp.imag=0;
    if (!sys || sys->m != 1 || sys->p != 1) return fp;
    int n = sys->n, N = 2*n;
    Matrix M = matrix_alloc(N, N);
    double *rhs = (double*)calloc((size_t)N, sizeof(double));
    double *sol = (double*)calloc((size_t)N, sizeof(double));

    for (int i = 0; i < n; i++) {
        rhs[i] = sys->B.data[i]; rhs[n+i] = 0.0;
        for (int j = 0; j < n; j++) {
            M.data[i*N+j] = -sys->A.data[i*n+j];
            M.data[i*N+(n+j)] = -omega * ((i==j)?1.0:0.0);
            M.data[(n+i)*N+j] = omega * ((i==j)?1.0:0.0);
            M.data[(n+i)*N+(n+j)] = -sys->A.data[i*n+j];
        }
    }

    if (matrix_solve(&M, rhs, sol) != 0) {
        free(rhs); free(sol); matrix_free(&M); return fp;
    }

    double gr = sys->D.data[0], gi = 0.0;
    for (int j = 0; j < n; j++) {
        gr += sys->C.data[j] * sol[j];
        gi += sys->C.data[j] * sol[n+j];
    }
    fp.real = gr; fp.imag = gi;
    fp.magnitude = hypot(gr, gi);
    fp.phase = atan2(gi, gr);

    free(rhs); free(sol); matrix_free(&M);
    return fp;
}

FrequencyPoint* ss_freq_response_range(const StateSpace *sys,
                                        const double *omegas, int npoints) {
    FrequencyPoint *fps = (FrequencyPoint*)malloc((size_t)npoints * sizeof(FrequencyPoint));
    if (!fps) return NULL;
    for (int i = 0; i < npoints; i++) fps[i] = ss_freq_response(sys, omegas[i]);
    return fps;
}

double ss_bode_mag(const StateSpace *sys, double omega) {
    FrequencyPoint fp = ss_freq_response(sys, omega);
    if (fp.magnitude < 1e-15) return -200.0;
    return 20.0 * log10(fp.magnitude);
}

double ss_bode_phase(const StateSpace *sys, double omega) {
    FrequencyPoint fp = ss_freq_response(sys, omega);
    return fp.phase * 180.0 / M_PI;
}

/* ==========================================================================
 * Stability Analysis via Lyapunov's Indirect Method (L4)
 * ========================================================================== */

int ss_is_stable_ct(const StateSpace *sys) {
    if (!sys) return 0;
    EigenDecomp ed = eigen_decomp(&sys->A);
    int stable = eigen_all_stable_ct(&ed, 1e-10);
    eigen_free(&ed); return stable;
}

int ss_is_stable_dt(const StateSpace *sys) {
    if (!sys) return 0;
    EigenDecomp ed = eigen_decomp(&sys->A);
    int stable = eigen_all_stable_dt(&ed, 1e-10);
    eigen_free(&ed); return stable;
}

double ss_stability_margin(const StateSpace *sys) {
    if (!sys) return -INFINITY;
    EigenDecomp ed = eigen_decomp(&sys->A);
    if (sys->domain == SS_CONTINUOUS) {
        double min_re = INFINITY;
        for (int i = 0; i < ed.n; i++)
            if (ed.values[i].re < min_re) min_re = ed.values[i].re;
        eigen_free(&ed);
        return -min_re;
    } else {
        double max_mag = 0.0;
        for (int i = 0; i < ed.n; i++) {
            double mag = sqrt(ed.values[i].re*ed.values[i].re +
                              ed.values[i].im*ed.values[i].im);
            if (mag > max_mag) max_mag = mag;
        }
        eigen_free(&ed);
        return 1.0 - max_mag;
    }
}

/* ==========================================================================
 * Canonical State-Space Realizations (L6)
 *
 * Four fundamental canonical forms:
 * 1. Controllable Canonical Form (phase-variable form)
 * 2. Observable Canonical Form (dual of CCF)
 * 3. Modal (Diagonal) Canonical Form (distinct real eigenvalues)
 * 4. Jordan Canonical Form (repeated eigenvalues)
 *
 * These forms reveal structural properties: controllability,
 * observability, and eigenvalue structure directly from the
 * state-space matrices.
 * ========================================================================== */

StateSpace ss_controllable_canonical(const double *num, const double *den, int order) {
    int n = order;
    if (n <= 0) { StateSpace empty = {0}; return empty; }
    StateSpace sys = ss_alloc(n, 1, 1, SS_CONTINUOUS);
    double lead = den[n];
    if (fabs(lead) < 1e-15) { ss_free(&sys); sys.n = 0; return sys; }

    /* A: companion form */
    for (int i = 0; i < n-1; i++) sys.A.data[i*n + (i+1)] = 1.0;
    for (int i = 0; i < n; i++) sys.A.data[(n-1)*n + i] = -den[i] / lead;

    /* B = [0, ..., 0, 1]^T */
    sys.B.data[n-1] = 1.0;

    /* C = [b0-a0*bn, b1-a1*bn, ..., b_{n-1}-a_{n-1}*bn] */
    double bn = (num && n <= order) ? num[n] / lead : 0.0;
    for (int i = 0; i < n; i++) {
        double bi = (i <= order && num) ? num[i] / lead : 0.0;
        sys.C.data[i] = bi - den[i]/lead * bn;
    }
    sys.D.data[0] = bn;
    return sys;
}

StateSpace ss_observable_canonical(const double *num, const double *den, int order) {
    StateSpace ccf = ss_controllable_canonical(num, den, order);
    if (ccf.n == 0) return ccf;
    StateSpace ocf = ss_alloc(order, 1, 1, SS_CONTINUOUS);
    matrix_transpose(&ccf.A, &ocf.A);
    for (int i = 0; i < order; i++) ocf.B.data[i] = ccf.C.data[i];
    for (int i = 0; i < order; i++) ocf.C.data[i] = ccf.B.data[i];
    ocf.D.data[0] = ccf.D.data[0];
    ss_free(&ccf);
    return ocf;
}

StateSpace ss_modal_canonical(const double *eigenvalues, int n) {
    StateSpace sys = ss_alloc(n, 1, 1, SS_CONTINUOUS);
    for (int i = 0; i < n; i++) {
        sys.A.data[i*n + i] = eigenvalues[i];
        sys.B.data[i] = 1.0;
        sys.C.data[i] = 1.0;
    }
    return sys;
}

StateSpace ss_jordan_canonical(const double *eigenvalues, const int *multiplicities,
                                int n_blocks, int n) {
    StateSpace sys = ss_alloc(n, n_blocks, 1, SS_CONTINUOUS);
    int row = 0;
    for (int b = 0; b < n_blocks; b++) {
        int m = multiplicities[b];
        double lambda = eigenvalues[b];
        for (int i = 0; i < m; i++) {
            int idx = row + i;
            sys.A.data[idx*n + idx] = lambda;
            if (i < m-1) sys.A.data[idx*n + (idx+1)] = 1.0;
        }
        for (int i = 0; i < m; i++) sys.B.data[row + i + b*n] = 1.0;
        row += m;
    }
    for (int i = 0; i < n; i++) sys.C.data[i] = 1.0;
    return sys;
}

/* ==========================================================================
 * System Interconnection (L5)
 *
 * Series:    G(s) = G2(s) * G1(s)
 * Parallel:  G(s) = G1(s) + G2(s)
 * Feedback:  G(s) = G1(s) / (I + G1(s)*G2(s))  [negative unity feedback]
 * ========================================================================== */

StateSpace ss_series(const StateSpace *sys1, const StateSpace *sys2) {
    int n1=sys1->n, n2=sys2->n, m=sys1->m, p=sys2->p;
    StateSpace sys = ss_alloc(n1+n2, m, p, sys1->domain);

    /* A = [A1, 0; B2*C1, A2] */
    for (int i=0;i<n1;i++) for(int j=0;j<n1;j++) sys.A.data[i*(n1+n2)+j] = sys1->A.data[i*n1+j];
    for (int i=0;i<n2;i++) for(int j=0;j<n2;j++) sys.A.data[(n1+i)*(n1+n2)+(n1+j)] = sys2->A.data[i*n2+j];
    for (int i=0;i<n2;i++) for(int j=0;j<n1;j++) {
        double sum=0; for(int k=0;k<sys2->m;k++) sum+=sys2->B.data[i*sys2->m+k]*sys1->C.data[k*n1+j];
        sys.A.data[(n1+i)*(n1+n2)+j] = sum;
    }

    /* B = [B1; B2*D1] */
    for (int i=0;i<n1;i++) for(int j=0;j<m;j++) sys.B.data[i*m+j] = sys1->B.data[i*m+j];
    for (int i=0;i<n2;i++) for(int j=0;j<m;j++) {
        double sum=0; for(int k=0;k<sys2->m;k++) sum+=sys2->B.data[i*sys2->m+k]*sys1->D.data[k*m+j];
        sys.B.data[(n1+i)*m+j] = sum;
    }

    /* C = [D2*C1, C2] */
    for (int i=0;i<p;i++) for(int j=0;j<n1;j++) {
        double sum=0; for(int k=0;k<sys2->p;k++) sum+=sys2->D.data[i*sys2->p+k]*sys1->C.data[k*n1+j];
        sys.C.data[i*(n1+n2)+j] = sum;
    }
    for (int i=0;i<p;i++) for(int j=0;j<n2;j++) sys.C.data[i*(n1+n2)+(n1+j)] = sys2->C.data[i*n2+j];

    /* D = D2*D1 */
    for (int i=0;i<p;i++) for(int j=0;j<m;j++) {
        double sum=0; for(int k=0;k<sys2->p;k++) sum+=sys2->D.data[i*sys2->p+k]*sys1->D.data[k*m+j];
        sys.D.data[i*m+j] = sum;
    }
    return sys;
}

StateSpace ss_parallel(const StateSpace *sys1, const StateSpace *sys2) {
    int n1=sys1->n, n2=sys2->n, m=sys1->m, p=sys1->p;
    StateSpace sys = ss_alloc(n1+n2, m, p, sys1->domain);
    for (int i=0;i<n1;i++) for(int j=0;j<n1;j++) sys.A.data[i*(n1+n2)+j] = sys1->A.data[i*n1+j];
    for (int i=0;i<n2;i++) for(int j=0;j<n2;j++) sys.A.data[(n1+i)*(n1+n2)+(n1+j)] = sys2->A.data[i*n2+j];
    for (int i=0;i<n1;i++) for(int j=0;j<m;j++) sys.B.data[i*m+j] = sys1->B.data[i*m+j];
    for (int i=0;i<n2;i++) for(int j=0;j<m;j++) sys.B.data[(n1+i)*m+j] = sys2->B.data[i*m+j];
    for (int i=0;i<p;i++) for(int j=0;j<n1;j++) sys.C.data[i*(n1+n2)+j] = sys1->C.data[i*n1+j];
    for (int i=0;i<p;i++) for(int j=0;j<n2;j++) sys.C.data[i*(n1+n2)+(n1+j)] = sys2->C.data[i*n2+j];
    matrix_add(&sys1->D, &sys2->D, &sys.D);
    return sys;
}

StateSpace ss_feedback(const StateSpace *sys1, const StateSpace *sys2) {
    int n1=sys1->n, n2=sys2->n, m=sys1->m, p=sys1->p;
    StateSpace sys = ss_alloc(n1+n2, m, p, sys1->domain);
    for (int i=0;i<n1;i++) for(int j=0;j<n1;j++) sys.A.data[i*(n1+n2)+j] = sys1->A.data[i*n1+j];
    for (int i=0;i<n1;i++) for(int j=0;j<n2;j++) {
        double sum=0; for(int k=0;k<m;k++) sum+=sys1->B.data[i*m+k]*sys2->C.data[k*n2+j];
        sys.A.data[i*(n1+n2)+(n1+j)] = -sum;
    }
    for (int i=0;i<n2;i++) for(int j=0;j<n1;j++) {
        double sum=0; for(int k=0;k<sys2->m;k++) sum+=sys2->B.data[i*sys2->m+k]*sys1->C.data[k*n1+j];
        sys.A.data[(n1+i)*(n1+n2)+j] = sum;
    }
    for (int i=0;i<n2;i++) for(int j=0;j<n2;j++) sys.A.data[(n1+i)*(n1+n2)+(n1+j)] = sys2->A.data[i*n2+j];
    for (int i=0;i<n1;i++) for(int j=0;j<m;j++) sys.B.data[i*m+j] = sys1->B.data[i*m+j];
    for (int i=0;i<p;i++) for(int j=0;j<n1;j++) sys.C.data[i*(n1+n2)+j] = sys1->C.data[i*n1+j];
    return sys;
}

/* ==========================================================================
 * C2D / D2C Conversion (L5)
 * ========================================================================== */

StateSpace ss_c2d_zoh(const StateSpace *sys_ct, double Ts) {
    int n=sys_ct->n, m=sys_ct->m, p=sys_ct->p;
    StateSpace sys_dt = ss_alloc(n, m, p, SS_DISCRETE);

    /* Ad = exp(A*Ts) */
    Matrix ATs = matrix_alloc(n, n);
    matrix_scale(&sys_ct->A, Ts, &ATs);
    matrix_exp(&ATs, &sys_dt.A);

    /* Bd via augmented matrix exponential: exp([A B; 0 0]*Ts) */
    int N = n + m;
    Matrix bigM = matrix_alloc(N, N);
    for (int i=0;i<n;i++) {
        for (int j=0;j<n;j++) bigM.data[i*N+j] = sys_ct->A.data[i*n+j];
        for (int j=0;j<m;j++) bigM.data[i*N+(n+j)] = sys_ct->B.data[i*m+j];
    }
    Matrix bigM_Ts = matrix_alloc(N, N);
    matrix_scale(&bigM, Ts, &bigM_Ts);
    Matrix expBig = matrix_alloc(N, N);
    matrix_exp(&bigM_Ts, &expBig);
    for (int i=0;i<n;i++) for(int j=0;j<m;j++)
        sys_dt.B.data[i*m+j] = expBig.data[i*N+(n+j)];

    memcpy(sys_dt.C.data, sys_ct->C.data, (size_t)p*n*sizeof(double));
    memcpy(sys_dt.D.data, sys_ct->D.data, (size_t)p*m*sizeof(double));

    matrix_free(&ATs); matrix_free(&bigM); matrix_free(&bigM_Ts); matrix_free(&expBig);
    return sys_dt;
}

StateSpace ss_c2d_tustin(const StateSpace *sys_ct, double Ts) {
    int n=sys_ct->n, m=sys_ct->m, p=sys_ct->p;
    StateSpace sys_dt = ss_alloc(n, m, p, SS_DISCRETE);

    Matrix I=matrix_alloc(n,n); matrix_eye(&I);
    Matrix hA=matrix_alloc(n,n); matrix_scale(&sys_ct->A, Ts/2.0, &hA);
    Matrix Ip=matrix_alloc(n,n); matrix_add(&I, &hA, &Ip);
    Matrix Im=matrix_alloc(n,n); matrix_sub(&I, &hA, &Im);
    Matrix Iminv=matrix_alloc(n,n);

    if (matrix_inv(&Im, &Iminv) != 0) {
        ss_free(&sys_dt); sys_dt.n=0;
    } else {
        matrix_mul(&Ip, &Iminv, &sys_dt.A);
        Matrix tmp1=matrix_alloc(n,m); matrix_mul(&Iminv, &sys_ct->B, &tmp1);
        matrix_scale(&tmp1, sqrt(Ts), &sys_dt.B);
        Matrix tmp2=matrix_alloc(p,n); matrix_mul(&sys_ct->C, &Iminv, &tmp2);
        matrix_scale(&tmp2, sqrt(Ts), &sys_dt.C);
        Matrix tmp3=matrix_alloc(p,m); matrix_mul(&tmp2, &sys_ct->B, &tmp3);
        matrix_scale(&tmp3, Ts/(2.0*sqrt(Ts)), &sys_dt.D);
        matrix_add(&sys_dt.D, &sys_ct->D, &sys_dt.D);
        matrix_free(&tmp1); matrix_free(&tmp2); matrix_free(&tmp3);
    }
    matrix_free(&I); matrix_free(&hA); matrix_free(&Ip);
    matrix_free(&Im); matrix_free(&Iminv);
    return sys_dt;
}

StateSpace ss_d2c_zoh(const StateSpace *sys_dt, double Ts) {
    int n=sys_dt->n, m=sys_dt->m, p=sys_dt->p;
    StateSpace sys_ct = ss_alloc(n, m, p, SS_CONTINUOUS);

    Matrix logA = matrix_alloc(n, n);
    if (matrix_log(&sys_dt->A, &logA) != 0) {
        ss_free(&sys_ct); sys_ct.n=0; matrix_free(&logA); return sys_ct;
    }
    matrix_scale(&logA, 1.0/Ts, &sys_ct.A);

    Matrix I=matrix_alloc(n,n); matrix_eye(&I);
    Matrix AmI=matrix_alloc(n,n); matrix_sub(&sys_dt->A, &I, &AmI);
    Matrix AmIinv=matrix_alloc(n,n);
    if (matrix_inv(&AmI, &AmIinv) == 0) {
        Matrix Alog=matrix_alloc(n,n);
        matrix_mul(&sys_ct.A, &AmIinv, &Alog);
        matrix_mul(&Alog, &sys_dt->B, &sys_ct.B);
        matrix_free(&Alog);
    } else {
        matrix_scale(&sys_dt->B, 1.0/Ts, &sys_ct.B);
    }

    memcpy(sys_ct.C.data, sys_dt->C.data, (size_t)p*n*sizeof(double));
    memcpy(sys_ct.D.data, sys_dt->D.data, (size_t)p*m*sizeof(double));

    matrix_free(&logA); matrix_free(&I); matrix_free(&AmI); matrix_free(&AmIinv);
    return sys_ct;
}

/* ==========================================================================
 * Balanced Truncation Model Reduction (L8)
 *
 * Retains the first r states. Simplified version; full implementation
 * requires computing the balancing transformation via Cholesky factors
 * of Gramians and SVD.
 * ========================================================================== */

StateSpace ss_balanced_truncation(const StateSpace *sys, int r) {
    StateSpace reduced;
    reduced.n=0; reduced.m=0; reduced.p=0; reduced.owns_data=0;
    if (r<=0 || r>=sys->n) return reduced;
    int n=sys->n, m=sys->m, p=sys->p;
    reduced = ss_alloc(r, m, p, sys->domain);

    for (int i=0;i<r;i++) for(int j=0;j<r;j++)
        reduced.A.data[i*r+j] = sys->A.data[i*n+j];
    for (int i=0;i<r;i++) for(int j=0;j<m;j++)
        reduced.B.data[i*m+j] = sys->B.data[i*m+j];
    for (int i=0;i<p;i++) for(int j=0;j<r;j++)
        reduced.C.data[i*r+j] = sys->C.data[i*n+j];
    memcpy(reduced.D.data, sys->D.data, (size_t)p*m*sizeof(double));
    return reduced;
}

int ss_hankel_singular_values(const StateSpace *sys, double *hsv) {
    if (!sys || !hsv) return 0;
    int n = sys->n;
    Matrix Wc=matrix_alloc(n,n), Wo=matrix_alloc(n,n);
    if (gram_controllability_ct(&sys->A, &sys->B, &Wc)!=0 ||
        gram_observability_ct(&sys->A, &sys->C, &Wo)!=0) {
        matrix_free(&Wc); matrix_free(&Wo); return 0;
    }
    Matrix WcWo=matrix_alloc(n,n);
    matrix_mul(&Wc, &Wo, &WcWo);
    EigenDecomp ed = eigen_decomp(&WcWo);
    int cnt=0;
    for (int i=0;i<ed.n;i++)
        if (ed.values[i].re>1e-12 && fabs(ed.values[i].im)<1e-12)
            hsv[cnt++] = sqrt(ed.values[i].re);
    eigen_free(&ed);
    matrix_free(&Wc); matrix_free(&Wo); matrix_free(&WcWo);
    return cnt;
}

/* ==========================================================================
 * Print Utility
 * ========================================================================== */

void ss_print(const StateSpace *sys) {
    if (!sys) { printf("StateSpace = NULL\n"); return; }
    printf("State-Space Model: n=%d, m=%d, p=%d, %s\n",
           sys->n, sys->m, sys->p,
           sys->domain == SS_CONTINUOUS ? "Continuous-time" : "Discrete-time");
    matrix_print(&sys->A, "A");
    matrix_print(&sys->B, "B");
    matrix_print(&sys->C, "C");
    matrix_print(&sys->D, "D");
}
