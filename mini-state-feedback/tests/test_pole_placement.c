/**
 * @file test_pole_placement.c
 * @brief Tests for pole placement algorithms
 *
 * Tests: Ackermann SISO, Bass-Gura, desired pole creation,
 * polynomial operations, pole placement verification.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "pole_placement.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

#define TOL 1e-4

void test_desired_poles_2nd_order(void)
{
    TEST("desired_poles_from_second_order");
    /* ωₙ=2, ζ=0.7, n=3 → dominant: -1.4±j1.428, third: -11.2 */
    desired_poles_t *dp = desired_poles_from_second_order(2.0, 0.7, 3, 8.0);
    assert(dp != NULL);
    assert(dp->n == 3);
    /* Dominant pole real part: -ζωₙ = -0.7*2 = -1.4 */
    assert(fabs(dp->poles_real[0] - (-1.4)) < TOL);
    /* Imag part: ωₙ√(1-ζ²) = 2*sqrt(1-0.49) = 2*0.714 = 1.428 */
    assert(fabs(dp->poles_imag[0] - 1.428) < 0.01);
    /* Third pole at factor * σ = 8 * (-1.4) = -11.2 */
    assert(fabs(dp->poles_real[2] - (-11.2)) < 0.1);
    desired_poles_free(dp);
    PASS();
}

void test_ackermann_siso(void)
{
    TEST("ackermann_siso — double integrator");
    /* A=[0 1; 0 0], b=[0; 1], desired poles at {-2, -3}
     * Expected K = [6, 5] (Ackermann formula) */
    double A[4] = {0, 1, 0, 0};
    double b[2] = {0, 1};
    double des_r[2] = {-2, -3};
    double des_i[2] = {0, 0};
    desired_poles_t *dp = desired_poles_from_list(des_r, des_i, 2);

    double K[2];
    int ret = ackermann_siso(A, b, dp, K, 2);
    assert(ret == 0);
    /* K should be approximately [6, 5] */
    assert(fabs(K[0] - 6.0) < 0.1);
    assert(fabs(K[1] - 5.0) < 0.1);

    /* Verify: eigenvalues of A - bK are at -2, -3 */
    double verr = verify_pole_placement(A, b, K, dp, 2, 1, TOL);
    assert(verr < 0.1);

    desired_poles_free(dp);
    PASS();
}

void test_char_poly_from_poles(void)
{
    TEST("build_char_poly_from_poles");
    /* Poles at -2, -3: p(s) = (s+2)(s+3) = s² + 5s + 6 */
    double re[2] = {-2, -3};
    double im[2] = {0, 0};
    double coeffs[3]; /* [1, 5, 6] */
    build_char_poly_from_poles(re, im, 2, coeffs);
    assert(fabs(coeffs[0] - 1.0) < TOL);
    assert(fabs(coeffs[1] - 5.0) < TOL);
    assert(fabs(coeffs[2] - 6.0) < TOL);
    PASS();
}

void test_bass_gura(void)
{
    TEST("bass_gura_siso — double integrator");
    double A[4] = {0, 1, 0, 0};
    double b[2] = {0, 1};
    double des_r[2] = {-2, -3};
    double des_i[2] = {0, 0};
    desired_poles_t *dp = desired_poles_from_list(des_r, des_i, 2);

    double K[2];
    int ret = bass_gura_siso(A, b, dp, K, 2);
    assert(ret == 0);
    /* Same expected K ≈ [6, 5] */
    assert(fabs(K[0] - 6.0) < 0.2);
    assert(fabs(K[1] - 5.0) < 0.2);

    desired_poles_free(dp);
    PASS();
}

void test_desired_poles_from_time_specs(void)
{
    TEST("desired_poles_from_time_specs");
    /* ts=2s, Mp=16.3% → ζ≈0.5, ωₙ≈4/(0.5*2)=4 */
    desired_poles_t *dp = desired_poles_from_time_specs(2.0, 16.3, 3);
    assert(dp != NULL);
    /* Dominant pole: σ ≈ -ζωₙ ≈ -2 */
    assert(fabs(dp->poles_real[0] - (-2.0)) < 0.5);
    desired_poles_free(dp);
    PASS();
}

void test_verify_placement(void)
{
    TEST("verify_pole_placement — correct placement check");
    double A[4] = {0, 1, 0, 0};
    double B[2] = {0, 1};
    double K[2] = {6.0, 5.0}; /* poles at -2, -3 */
    double des_r[2] = {-2, -3};
    double des_i[2] = {0, 0};
    desired_poles_t *dp = desired_poles_from_list(des_r, des_i, 2);

    double err = verify_pole_placement(A, B, K, dp, 2, 1, TOL);
    assert(err < TOL);

    desired_poles_free(dp);
    PASS();
}

int main(void)
{
    printf("=== Pole Placement Tests ===\n\n");

    test_desired_poles_2nd_order();
    test_char_poly_from_poles();
    test_desired_poles_from_time_specs();
    test_ackermann_siso();
    test_bass_gura();
    test_verify_placement();

    printf("\n=== Results: %d/%d passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
