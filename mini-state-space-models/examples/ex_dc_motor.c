/**
 * @file ex_dc_motor.c
 * @brief DC Motor State-Space Model and Analysis (L6, L7)
 *
 * Models a permanent-magnet DC motor as a 2nd-order state-space system.
 * States: [angular velocity; armature current]
 * Input: applied voltage
 * Output: angular velocity
 *
 * Physical parameters (typical small DC motor):
 *   R = 1.0 Ohm    (armature resistance)
 *   L = 0.5 H      (armature inductance)
 *   K = 0.01 Nm/A  (torque/back-EMF constant)
 *   J = 0.01 kg.m^2 (rotor inertia)
 *   b = 0.1 Nms    (viscous friction)
 *
 * State equations:
 *   d/dt [w; i] = [-b/J, K/J; -K/L, -R/L] * [w; i] + [0; 1/L] * V
 *   y = w = [1, 0] * [w; i]
 *
 * DC motors are ubiquitous in control applications: robotics,
 * automotive (Tesla, Toyota), aerospace actuators, industrial
 * automation. This example demonstrates state-space modeling,
 * simulation, stability analysis, and transfer function computation.
 */

#include "ss_model.h"
#include "ss_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor State-Space Analysis ===\n\n");

    /* Physical parameters */
    double R = 1.0, L = 0.5, K = 0.01, J = 0.01, b = 0.1;

    /* Build state-space model */
    StateSpace motor = ss_alloc(2, 1, 1, SS_CONTINUOUS);

    /* A = [-b/J,  K/J; -K/L, -R/L] */
    motor.A.data[0] = -b / J;   motor.A.data[1] =  K / J;
    motor.A.data[2] = -K / L;   motor.A.data[3] = -R / L;

    /* B = [0; 1/L] */
    motor.B.data[0] = 0.0;      motor.B.data[1] = 1.0 / L;

    /* C = [1, 0] (measure angular velocity) */
    motor.C.data[0] = 1.0;      motor.C.data[1] = 0.0;

    /* D = 0 */
    motor.D.data[0] = 0.0;

    ss_print(&motor);

    /* Stability analysis */
    printf("\n--- Stability Analysis ---\n");
    EigenDecomp ed = eigen_decomp(&motor.A);
    eigen_print(&ed);
    printf("Asymptotically stable: %s\n",
           ss_is_stable_ct(&motor) ? "YES" : "NO");
    printf("Stability margin: %.6f\n", ss_stability_margin(&motor));
    eigen_free(&ed);

    /* DC gain */
    printf("\n--- DC Gain ---\n");
    Matrix dc_gain = matrix_alloc(1, 1);
    ss_dc_gain(&motor, &dc_gain);
    printf("G(0) = %.6f rad/s/V\n", dc_gain.data[0]);
    matrix_free(&dc_gain);

    /* Transfer function */
    printf("\n--- Transfer Function ---\n");
    TransferFunction tf = ss_to_tf(&motor);
    printf("G(s) = (%.6f + %.6f s) / (%.6f + %.6f s + %.6f s^2)\n",
           tf.num[0], tf.num[1], tf.den[0], tf.den[1], tf.den[2]);
    tf_free(&tf);

    /* Step response simulation */
    printf("\n--- Step Response (0 to 1V) ---\n");
    double x0[2] = {0.0, 0.0};
    SystemResponse resp = ss_step_response(&motor, 5.0, 100);
    printf("  t[s]      omega[rad/s]\n");
    for (int i = 0; i < 100; i += 10) {
        printf("  %.4f    %.6f\n", resp.t[i], resp.y[i]);
    }
    resp_free(&resp);

    /* Frequency response at key points */
    printf("\n--- Frequency Response ---\n");
    double omegas[] = {0.1, 1.0, 10.0, 100.0};
    for (int i = 0; i < 4; i++) {
        FrequencyPoint fp = ss_freq_response(&motor, omegas[i]);
        printf("  w=%.1f rad/s: mag=%.4f dB, phase=%.2f deg\n",
               omegas[i], 20.0*log10(fp.magnitude),
               fp.phase * 180.0 / M_PI);
    }

    /* Discrete-time conversion */
    printf("\n--- ZOH Discretization (Ts=0.01s) ---\n");
    StateSpace motor_dt = ss_c2d_zoh(&motor, 0.01);
    printf("Discrete Ad:\n");
    matrix_print(&motor_dt.A, "  Ad");

    ss_free(&motor);
    ss_free(&motor_dt);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
