/**
 * @file ex_mass_spring.c
 * @brief Mass-Spring-Damper System - State-Space Analysis (L6)
 *
 * Classic 2nd-order mechanical system: mass-spring-damper.
 * This is the fundamental building block of mechanical modeling,
 * appearing in vehicle suspensions, building vibration control,
 * and MEMS devices.
 *
 * Equation: m * d2x/dt2 + c * dx/dt + k * x = F(t)
 *
 * State-space form:
 *   States: x = [position; velocity]
 *   dx/dt = [0, 1; -k/m, -c/m] * x + [0; 1/m] * F
 *   y = position = [1, 0] * x
 *
 * Parameters (vehicle suspension quarter-car model):
 *   m = 300 kg   (quarter of vehicle mass)
 *   c = 1000 Ns/m (damping coefficient)
 *   k = 15000 N/m (spring stiffness)
 *
 * Natural frequency: wn = sqrt(k/m) = 7.07 rad/s
 * Damping ratio: zeta = c/(2*sqrt(m*k)) = 0.236 (underdamped)
 */

#include "ss_model.h"
#include "ss_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Mass-Spring-Damper System ===\n\n");

    /* Parameters */
    double m = 300.0, c = 1000.0, k = 15000.0;

    /* Analytical predictions */
    double wn = sqrt(k / m);  /* natural frequency */
    double zeta = c / (2.0 * sqrt(m * k));  /* damping ratio */
    double wd = wn * sqrt(1.0 - zeta * zeta);  /* damped natural frequency */

    printf("Physical parameters: m=%.1f kg, c=%.1f Ns/m, k=%.1f N/m\n", m, c, k);
    printf("Natural frequency: wn = %.4f rad/s\n", wn);
    printf("Damping ratio: zeta = %.4f (underdamped)\n", zeta);
    printf("Damped frequency: wd = %.4f rad/s\n", wd);

    /* Build state-space model */
    StateSpace msd = ss_alloc(2, 1, 1, SS_CONTINUOUS);

    /* A = [0, 1; -k/m, -c/m] */
    msd.A.data[0] = 0.0;     msd.A.data[1] = 1.0;
    msd.A.data[2] = -k / m;  msd.A.data[3] = -c / m;

    /* B = [0; 1/m] */
    msd.B.data[0] = 0.0;     msd.B.data[1] = 1.0 / m;

    /* C = [1, 0] */
    msd.C.data[0] = 1.0;     msd.C.data[1] = 0.0;

    ss_print(&msd);

    /* Eigenvalue analysis */
    printf("\n--- Poles ---\n");
    EigenDecomp ed = eigen_decomp(&msd.A);
    eigen_print(&ed);

    /* Verify pole formula: s = -zeta*wn +/- j*wn*sqrt(1-zeta^2) */
    printf("Expected: %.4f +/- j%.4f\n", -zeta*wn, wd);

    /* Transfer function */
    printf("\n--- Transfer Function ---\n");
    TransferFunction tf = ss_to_tf(&msd);
    printf("G(s) = %.6f / (%.4f + %.4f*s + s^2)\n",
           tf.num[0]/tf.den[2], tf.den[0]/tf.den[2],
           tf.den[1]/tf.den[2]);
    printf("Expected: 1/%d / (s^2 + %.4f*s + %.4f)\n",
           (int)m, c/m, k/m);

    /* Step response */
    printf("\n--- Step Response (1N force) ---\n");
    double x0[2] = {0.0, 0.0};
    SystemResponse resp = ss_step_response(&msd, 2.0, 80);
    printf("  t[s]      position[m]\n");
    for (int i = 0; i < 80; i += 8) {
        printf("  %.4f    %.6f\n", resp.t[i], resp.y[i]);
    }

    /* Response characteristics */
    double rt = response_rise_time(resp.t, resp.y, 80);
    double st = response_settling_time(resp.t, resp.y, 80, 2.0);
    double os = response_overshoot(resp.t, resp.y, 80);
    double pt = response_peak_time(resp.t, resp.y, 80);
    double ess = response_steady_state_error(resp.y, 80, 1.0/k*m);
    printf("\nRise time (10-90%%): %.4f s\n", rt);
    printf("Settling time (2%%): %.4f s\n", st);
    printf("Overshoot: %.2f%%\n", os);
    printf("Peak time: %.4f s\n", pt);
    printf("Steady-state error: %.6f\n", ess);

    resp_free(&resp);

    /* Frequency response */
    printf("\n--- Bode Plot Points ---\n");
    double omegas[] = {0.5*wn, wn, 2.0*wn, 5.0*wn};
    for (int i = 0; i < 4; i++) {
        FrequencyPoint fp = ss_freq_response(&msd, omegas[i]);
        printf("  w=%.2f (w/wn=%.2f): mag=%.2f dB, phase=%.2f deg\n",
               omegas[i], omegas[i]/wn,
               20.0*log10(fp.magnitude),
               fp.phase*180.0/M_PI);
    }

    /* Discrete-time conversion and comparison */
    printf("\n--- ZOH Discretization at Ts=0.01s ---\n");
    StateSpace msd_dt = ss_c2d_zoh(&msd, 0.01);
    printf("Continuous poles: %.4f +/- j%.4f\n", -zeta*wn, wd);

    EigenDecomp ed_dt = eigen_decomp(&msd_dt.A);
    printf("Discrete poles: %.6f +/- j%.6f\n",
           ed_dt.values[0].re, fabs(ed_dt.values[0].im));
    /* Discrete poles should be exp(Ts * continuous_poles) */
    double expected_dt_re = exp(-zeta*wn*0.01) * cos(wd*0.01);
    printf("Expected discrete: %.6f +/- j%.6f\n",
           expected_dt_re, exp(-zeta*wn*0.01) * sin(wd*0.01));
    eigen_free(&ed_dt);

    /* Cleanup */
    tf_free(&tf);
    eigen_free(&ed);
    ss_free(&msd);
    ss_free(&msd_dt);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}

/* Quick implementations of the response analysis helpers used above.
 * These are available in ss_analysis.h/c but included inline for
 * this standalone example. */

double response_rise_time(const double *t, const double *y, int n) {
    double y_final = y[n-1];
    double lo = 0.1 * y_final, hi = 0.9 * y_final;
    double t_lo = t[0], t_hi = t[n-1];
    for (int i = 1; i < n; i++) {
        if (y[i-1] < lo && y[i] >= lo) t_lo = t[i-1] + (lo - y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
        if (y[i-1] < hi && y[i] >= hi) t_hi = t[i-1] + (hi - y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1]);
    }
    return t_hi - t_lo;
}

double response_settling_time(const double *t, const double *y, int n, double pct) {
    double y_final = y[n-1];
    double band = pct / 100.0 * fabs(y_final);
    for (int i = n-1; i >= 0; i--)
        if (fabs(y[i] - y_final) > band) return t[i];
    return t[0];
}

double response_overshoot(const double *t, const double *y, int n) {
    (void)t;
    double y_final = y[n-1], y_max = y[0];
    for (int i = 1; i < n; i++) if (y[i] > y_max) y_max = y[i];
    if (y_max <= y_final) return -1.0;
    return (y_max - y_final) / fabs(y_final) * 100.0;
}

double response_peak_time(const double *t, const double *y, int n) {
    double y_max = y[0]; int max_idx = 0;
    for (int i = 1; i < n; i++) if (y[i] > y_max) { y_max = y[i]; max_idx = i; }
    return t[max_idx];
}

double response_steady_state_error(const double *y, int n, double ref) {
    return ref - y[n-1];
}
