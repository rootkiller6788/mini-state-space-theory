/**
 * Example: Vehicle State Estimation Observability
 * ================================================
 *
 * L6: Canonical problem — vehicle lateral dynamics
 * L7: Application — automotive ESP, autonomous driving (Tesla, Detroit OEMs)
 *
 * Analyzes observability of a vehicle's lateral states (sideslip,
 * yaw rate) from IMU + GPS measurements for stability control.
 *
 * Reference: Rajamani (2012), "Vehicle Dynamics and Control"
 *            Toyota / Bosch ESP systems
 *            Tesla Autopilot sensor fusion
 */

#include "observability_core.h"
#include "observability_matrix.h"
#include "observability_gramian.h"
#include "observability_pbh.h"
#include "observability_decomposition.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("╔═══════════════════════════════════════════════╗\n");
    printf("║  Vehicle State Estimation Observability     ║\n");
    printf("║  Automotive ESP / Tesla Autopilot           ║\n");
    printf("╚═══════════════════════════════════════════════╝\n\n");

    /* === Bicycle model (linearized) === */
    /* States: [v_y, r] (lateral velocity, yaw rate) */
    /* Measurements: yaw rate (gyro), lateral acceleration (IMU) */
    /* Parameters: Toyota Camry class sedan */
    double m = 1500.0;      /* mass [kg] */
    double Iz = 2500.0;     /* yaw inertia [kg·m²] */
    double lf = 1.2, lr = 1.5;  /* distances to axles [m] */
    double Cf = 80000.0, Cr = 80000.0;  /* cornering stiffness [N/rad] */
    double Vx = 20.0;       /* forward speed [m/s] */

    int n = 2, m_input = 1, p_output = 2;

    /* Linearized bicycle model:
     * d/dt [v_y; r] = A [v_y; r] + B δ (steering)
     * A = [-(Cf+Cr)/(m*Vx),  -(lf*Cf - lr*Cr)/(m*Vx) - Vx]
     *     [-(lf*Cf - lr*Cr)/(Iz*Vx), -(lf^2*Cf + lr^2*Cr)/(Iz*Vx)]
     */
    StateSpace vehicle = ss_alloc(n, m_input, p_output);

    double a11 = -(Cf + Cr) / (m * Vx);
    double a12 = -(lf*Cf - lr*Cr) / (m * Vx) - Vx;
    double a21 = -(lf*Cf - lr*Cr) / (Iz * Vx);
    double a22 = -(lf*lf*Cf + lr*lr*Cr) / (Iz * Vx);

    vehicle.A[0 + 0*n] = a11;  vehicle.A[0 + 1*n] = a12;
    vehicle.A[1 + 0*n] = a21;  vehicle.A[1 + 1*n] = a22;

    /* B: steering angle input */
    double b1 = Cf / (m * Vx);
    double b2 = lf * Cf / Iz;
    vehicle.B[0] = b1;  vehicle.B[1] = b2;

    /* C: yaw rate (gyro) + lateral acceleration (IMU) */
    vehicle.C[0 + 0*p_output] = 0.0;  vehicle.C[1 + 0*p_output] = 1.0;  /* r */
    vehicle.C[0 + 1*p_output] = a11;   vehicle.C[1 + 1*p_output] = a12;  /* a_y */

    printf("Vehicle Model (Toyota Camry-class, Vx=%.0f m/s = %.0f km/h):\n",
           Vx, Vx * 3.6);
    printf("  States: lateral velocity vy, yaw rate r\n");
    printf("  Sensors: gyro (r) + accelerometer (ay)\n");
    printf("  A = [[%.3f, %.3f]; [%.3f, %.3f]]\n\n",
           a11, a12, a21, a22);

    /* 1. Basic observability */
    int is_obs = obsv_check_kalman_rank(&vehicle);
    printf("━━━ Kalman Rank Test ━━━\n");
    printf("  gyro + accelerometer: %s\n",
           is_obs ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* 2. Sensor configurations */
    printf("\n━━━ Sensor Configuration Analysis ━━━\n");

    /* Gyro only */
    StateSpace v_gyro = ss_alloc(n, m_input, 1);
    memcpy(v_gyro.A, vehicle.A, (size_t)n*n*sizeof(double));
    memcpy(v_gyro.B, vehicle.B, (size_t)n*m_input*sizeof(double));
    v_gyro.C[1] = 1.0;  /* only yaw rate */
    int obs_gyro = obsv_check_kalman_rank(&v_gyro);
    printf("  Gyro only: %s\n",
           obs_gyro ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗ (cannot observe vy)");

    /* GPS only (position + velocity → can reconstruct vy indirectly) */
    StateSpace v_gps = ss_copy(&vehicle);
    v_gps.C[0 + 1*p_output] = 0.0;  /* remove gyro */
    v_gps.C[0 + 0*p_output] = 1.0;  v_gps.C[1 + 1*p_output] = 1.0;
    int obs_gps = obsv_check_kalman_rank(&v_gps);
    printf("  GPS-derived states: %s\n",
           obs_gps ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* Full suite (gyro + accel + GPS) */
    StateSpace v_full = ss_alloc(n, m_input, 3);
    memcpy(v_full.A, vehicle.A, (size_t)n*n*sizeof(double));
    memcpy(v_full.B, vehicle.B, (size_t)n*m_input*sizeof(double));
    v_full.C[0 + 1*3] = 0.0; v_full.C[1 + 1*3] = 1.0;  /* gyro */
    v_full.C[0 + 0*3] = a11; v_full.C[1 + 0*3] = a12;    /* accel */
    v_full.C[0 + 2*3] = 1.0; v_full.C[1 + 2*3] = 0.0;    /* GPS vy */
    int obs_full = obsv_check_kalman_rank(&v_full);
    printf("  Full suite (gyro+accel+GPS): %s\n\n",
           obs_full ? "OBSERVABLE ✓" : "UNOBSERVABLE ✗");

    /* 3. Gramian analysis */
    printf("━━━ Observability Gramian ━━━\n");
    ObsvGramian og = obsv_gram_alloc(n);
    obsv_gramian_compute(&vehicle, &og);
    printf("  Condition number: %.2e\n", og.cond_num);

    double degree[2];
    obsv_degree(&og, degree);
    printf("  Degree of observability:\n");
    printf("    vy (lateral vel): %.4e\n", degree[0]);
    printf("    r  (yaw rate):    %.4e\n\n", degree[1]);

    /* 4. Speed dependency of observability */
    printf("━━━ Speed Dependency ━━━\n");
    printf("  Vx [km/h] | observable? | Gram condition\n");
    printf("  ──────────┼─────────────┼───────────────\n");
    double speeds[] = {5.0, 10.0, 20.0, 30.0, 50.0};
    for (int s = 0; s < 5; s++) {
        double V = speeds[s];
        StateSpace v_test = ss_alloc(n, m_input, p_output);

        double a11_t = -(Cf + Cr) / (m * V);
        double a12_t = -(lf*Cf - lr*Cr) / (m * V) - V;
        double a21_t = -(lf*Cf - lr*Cr) / (Iz * V);
        double a22_t = -(lf*lf*Cf + lr*lr*Cr) / (Iz * V);

        v_test.A[0+0*n] = a11_t; v_test.A[0+1*n] = a12_t;
        v_test.A[1+0*n] = a21_t; v_test.A[1+1*n] = a22_t;
        v_test.B[0] = Cf / (m * V); v_test.B[1] = lf * Cf / Iz;
        v_test.C[0+0*p_output] = 0.0; v_test.C[1+0*p_output] = 1.0;
        v_test.C[0+1*p_output] = a11_t; v_test.C[1+1*p_output] = a12_t;

        int obs = obsv_check_kalman_rank(&v_test);
        ObsvGramian og_t = obsv_gram_alloc(n);
        obsv_gramian_compute(&v_test, &og_t);

        printf("  %6.0f km/h | %s | %.2e\n",
               V * 3.6, obs ? "YES  " : "NO   ", og_t.cond_num);

        obsv_gram_free(&og_t);
        ss_free(&v_test);
    }

    /* 5. Kalman decomposition */
    printf("\n━━━ Unobservable Subspace ━━━\n");
    ObsvMatrix om = obsv_matrix_alloc(n, p_output);
    obsv_unobservable_subspace(&vehicle, &om);
    printf("  Unobservable subspace dimension: %d\n", om.unobs_dim);
    if (om.unobs_dim > 0) {
        printf("  (System has unobservable modes)\n");
    }

    /* 6. Application: Tesla Autopilot sensor fusion */
    printf("\n━━━ Application Note ━━━\n");
    printf("  Tesla Autopilot (HW3/HW4): sensor suite includes\n");
    printf("  8 cameras, 12 ultrasonic, radar, GPS/IMU.\n");
    printf("  Observability analysis ensures all vehicle states\n");
    printf("  (position, velocity, attitude, slip angle) can be\n");
    printf("  estimated from the sensor suite. Redundancy provides\n");
    printf("  fault-tolerant observability.\n");

    /* Cleanup */
    obsv_gram_free(&og);
    obsv_matrix_free(&om);
    ss_free(&vehicle); ss_free(&v_gyro); ss_free(&v_gps); ss_free(&v_full);

    printf("\n═══════════════════════════════════════════════\n");
    printf("  Vehicle Observability Analysis Complete\n");
    printf("═══════════════════════════════════════════════\n");
    return 0;
}
