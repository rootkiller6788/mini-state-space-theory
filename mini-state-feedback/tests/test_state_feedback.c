/**
 * @file test_state_feedback.c
 * @brief Tests for core state feedback operations
 *
 * Tests: LTI system creation, matrix operations, controllability
 * check, closed-loop formation, eigenvalue computation, step response.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "state_feedback.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

/* Tolerance for floating-point comparisons */
#define TOL 1e-6

static int double_eq(double a, double b) {
    return fabs(a - b) < TOL;
}

void test_system_create(void)
{
    TEST("lti_system_create / lti_system_free");
    lti_system_t *sys = lti_system_create(3, 2, 2, false);
    assert(sys != NULL);
    assert(sys->n == 3);
    assert(sys->m == 2);
    assert(sys->p == 2);
    assert(sys->is_discrete == false);
    lti_system_free(sys);
    PASS();
}

void test_matrix_mul(void)
{
    TEST("mat_mul correctness");
    double A[4] = {1, 2, 3, 4}; /* 2x2 */
    double B[4] = {5, 6, 7, 8}; /* 2x2 */
    double C[4];
    mat_mul(A, B, C, 2, 2, 2);
    /* C[0][0] = 1*5 + 2*7 = 19 */
    /* C[0][1] = 1*6 + 2*8 = 22 */
    /* C[1][0] = 3*5 + 4*7 = 43 */
    /* C[1][1] = 3*6 + 4*8 = 50 */
    assert(double_eq(C[0], 19.0));
    assert(double_eq(C[1], 22.0));
    assert(double_eq(C[2], 43.0));
    assert(double_eq(C[3], 50.0));
    PASS();
}

void test_matrix_add_sub(void)
{
    TEST("mat_add and mat_sub");
    double A[4] = {1, 2, 3, 4};
    double B[4] = {5, 6, 7, 8};
    double C[4];
    mat_add(A, B, C, 2, 2);
    assert(double_eq(C[0], 6.0));
    assert(double_eq(C[1], 8.0));
    assert(double_eq(C[3], 12.0));

    mat_sub(A, B, C, 2, 2);
    assert(double_eq(C[0], -4.0));
    assert(double_eq(C[1], -4.0));
    PASS();
}

void test_matrix_transpose(void)
{
    TEST("mat_transpose");
    double A[6] = {1, 2, 3, 4, 5, 6}; /* 2x3 */
    double B[6];
    mat_transpose(A, B, 2, 3);
    /* B[0]=1, B[1]=4, B[2]=2, B[3]=5, B[4]=3, B[5]=6 */
    assert(double_eq(B[0], 1.0));
    assert(double_eq(B[1], 4.0));
    assert(double_eq(B[2], 2.0));
    assert(double_eq(B[3], 5.0));
    assert(double_eq(B[4], 3.0));
    assert(double_eq(B[5], 6.0));
    PASS();
}

void test_gaussian_elimination(void)
{
    TEST("mat_solve_gauss — solve 2x2 system");
    /* [2 1][x1] = [5]
     * [1 3][x2]   [6]
     * Solution: x1=1.8, x2=1.4 */
    double A[4] = {2, 1, 1, 3};
    double b[2] = {5, 6};
    int ret = mat_solve_gauss(A, b, 2);
    assert(ret == 0);
    assert(double_eq(b[0], 1.8));
    assert(double_eq(b[1], 1.4));
    PASS();
}

void test_controllability_check(void)
{
    TEST("is_controllable — controllable system");
    /* Double integrator: A=[0 1;0 0], B=[0;1] — controllable */
    double A[4] = {0, 1, 0, 0};
    double B[2] = {0, 1};
    assert(is_controllable(A, B, 2, 1) == true);
    PASS();
}

void test_controllability_uncontrollable(void)
{
    TEST("is_controllable — uncontrollable system");
    /* Parallel first-order: A=[-1 0;0 -1], B=[1;0] — only one mode controllable */
    double A[4] = {-1, 0, 0, -1};
    double B[2] = {1, 0};
    assert(is_controllable(A, B, 2, 1) == false);
    PASS();
}

void test_closed_loop_formation(void)
{
    TEST("cl_system_form — stable closed loop");
    /* Double integrator: A=[0 1;0 0], B=[0;1]
     * Desired poles at -2, -3 → K = [6, 5] (Ackermann)
     * A-BK = [0 1; -6 -5] with poles at -2, -3 */
    lti_system_t *sys = lti_system_create(2, 1, 1, false);
    sys->A[0] = 0; sys->A[1] = 1;
    sys->A[2] = 0; sys->A[3] = 0;
    sys->B[0] = 0; sys->B[1] = 1;
    sys->C[0] = 1; sys->C[1] = 0;

    state_feedback_gain_t *K = sf_gain_create(1, 2);
    K->K[0] = 6.0; K->K[1] = 5.0; /* places poles at -2, -3 */

    closed_loop_system_t *cl = cl_system_form(sys, K);
    assert(cl != NULL);
    assert(cl->is_stable == true);

    /* Check eigenvalues are at -2, -3 approximately */
    int found_minus2 = 0, found_minus3 = 0;
    for (int i = 0; i < 2; i++) {
        if (fabs(cl->eigvals_real[i] - (-2.0)) < 0.1) found_minus2 = 1;
        if (fabs(cl->eigvals_real[i] - (-3.0)) < 0.1) found_minus3 = 1;
    }
    assert(found_minus2 && found_minus3);

    cl_system_free(cl);
    sf_gain_free(K);
    lti_system_free(sys);
    PASS();
}

void test_sf_gain_create(void)
{
    TEST("sf_gain_create / sf_gain_free");
    state_feedback_gain_t *g = sf_gain_create(2, 5);
    assert(g != NULL);
    assert(g->m == 2);
    assert(g->n == 5);
    assert(double_eq(g->K[0], 0.0));
    sf_gain_free(g);
    PASS();
}

void test_controllability_gramian(void)
{
    TEST("controllability_gramian — stable system");
    /* A = [-1 0; 0 -2], B = [1; 1] */
    double A[4] = {-1, 0, 0, -2};
    double B[2] = {1, 1};
    double Wc[4];
    int ret = controllability_gramian(A, B, Wc, 2, 1);
    assert(ret == 0);
    /* Wc should be positive definite */
    assert(Wc[0] > 0);
    assert(Wc[3] > 0);
    PASS();
}

int main(void)
{
    printf("=== Mini-State-Feedback Core Tests ===\n\n");

    test_system_create();
    test_matrix_mul();
    test_matrix_add_sub();
    test_matrix_transpose();
    test_gaussian_elimination();
    test_controllability_check();
    test_controllability_uncontrollable();
    test_closed_loop_formation();
    test_sf_gain_create();
    test_controllability_gramian();

    printf("\n=== Results: %d/%d passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
