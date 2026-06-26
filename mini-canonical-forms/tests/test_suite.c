/**
 * @file test_suite.c
 * @brief Comprehensive test suite for mini-canonical-forms
 */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "canonical_forms.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  %s... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHKF(a, b, tol, msg) \
    do { if (fabs((a)-(b)) > (tol)) { FAIL(msg); printf("    %.6f vs %.6f\n", a, b); return; } } while(0)

static void test_matrix_ops(void) {
    TEST("matrix alloc/get/set");
    matrix_t *m = matrix_alloc(3, 4);
    CHECK(m && matrix_rows(m)==3 && matrix_cols(m)==4, "alloc");
    matrix_set(m, 0, 0, 5.0);
    CHKF(matrix_get(m, 0, 0), 5.0, 1e-10, "get/set");
    matrix_free(m);
    PASS();
}

static void test_matrix_identity(void) {
    TEST("matrix_identity");
    matrix_t *I = matrix_identity(3);
    CHECK(I, "alloc");
    for (size_t i = 0; i < 3; i++)
        for (size_t j = 0; j < 3; j++)
            CHKF(matrix_get(I,i,j), (i==j)?1.0:0.0, 1e-10, "identity");
    matrix_free(I);
    PASS();
}

static void test_matrix_arithmetic(void) {
    TEST("matrix arithmetic");
    matrix_t *A = matrix_alloc(2,2), *B = matrix_alloc(2,2);
    matrix_set(A,0,0,1); matrix_set(A,0,1,2);
    matrix_set(A,1,0,3); matrix_set(A,1,1,4);
    matrix_set(B,0,0,5); matrix_set(B,0,1,6);
    matrix_set(B,1,0,7); matrix_set(B,1,1,8);
    matrix_t *C = matrix_add(A,B);
    CHECK(C, "add"); CHKF(matrix_get(C,0,0), 6.0, 1e-10, "add");
    matrix_t *D = matrix_mul(A,B);
    CHECK(D, "mul"); CHKF(matrix_get(D,0,0), 19.0, 1e-10, "mul[0,0]");
    CHKF(matrix_get(D,1,1), 50.0, 1e-10, "mul[1,1]");
    matrix_t *At = matrix_transpose(A);
    CHECK(At, "transpose"); CHKF(matrix_get(At,0,1), 3.0, 1e-10, "trans");
    matrix_free(A); matrix_free(B); matrix_free(C); matrix_free(D); matrix_free(At);
    PASS();
}

static void test_matrix_inverse(void) {
    TEST("matrix inverse");
    matrix_t *A = matrix_alloc(2,2);
    matrix_set(A,0,0,4); matrix_set(A,0,1,7);
    matrix_set(A,1,0,2); matrix_set(A,1,1,6);
    matrix_t *Ai = matrix_inverse(A);
    CHECK(Ai, "inverse");
    CHKF(matrix_get(Ai,0,0), 0.6, 1e-8, "inv[0,0]");
    CHKF(matrix_get(Ai,0,1), -0.7, 1e-8, "inv[0,1]");
    matrix_free(A); matrix_free(Ai);
    PASS();
}

static void test_matrix_det(void) {
    TEST("matrix determinant");
    matrix_t *A = matrix_alloc(2,2);
    matrix_set(A,0,0,1); matrix_set(A,0,1,2);
    matrix_set(A,1,0,3); matrix_set(A,1,1,4);
    double d = matrix_det(A);
    CHKF(d, -2.0, 1e-10, "det");
    matrix_free(A);
    PASS();
}

static void test_ss_lifecycle(void) {
    TEST("state-space lifecycle");
    state_space_t *ss = ss_alloc(3, 1, 1);
    CHECK(ss && ss->n==3 && ss->m==1 && ss->p==1, "alloc");
    ss_free(ss);
    PASS();
}

static void test_controllability(void) {
    TEST("controllability test");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,0); matrix_set(ss->A,0,1,1);
    matrix_set(ss->A,1,0,-2); matrix_set(ss->A,1,1,-3);
    matrix_set(ss->B,1,0,1);
    controllability_result_t *cr = ss_test_controllability(ss);
    CHECK(cr && cr->is_controllable && cr->rank==2, "controllable");
    controllability_result_free(cr);
    ss_free(ss);
    PASS();
}

static void test_observability(void) {
    TEST("observability test");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,0); matrix_set(ss->A,0,1,1);
    matrix_set(ss->A,1,0,-2); matrix_set(ss->A,1,1,-3);
    matrix_set(ss->C,0,0,1);
    observability_result_t *or_ = ss_test_observability(ss);
    CHECK(or_ && or_->is_observable && or_->rank==2, "observable");
    observability_result_free(or_);
    ss_free(ss);
    PASS();
}

static void test_ccf(void) {
    TEST("controllable canonical form");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,0); matrix_set(ss->A,0,1,1);
    matrix_set(ss->A,1,0,-2); matrix_set(ss->A,1,1,-3);
    matrix_set(ss->B,1,0,1); matrix_set(ss->C,0,0,1);
    matrix_t *T = NULL;
    state_space_t *ccf = ss_to_controllable_canonical(ss, &T);
    CHECK(ccf && T, "CCF transform");
    CHKF(matrix_get(ccf->B,1,0), 1.0, 1e-6, "B_ccf");
    matrix_free(T); ss_free(ccf); ss_free(ss);
    PASS();
}

static void test_tf_to_ccf(void) {
    TEST("TF to CCF");
    transfer_function_t *tf = tf_alloc(0, 2);
    tf->num[0] = 1.0;
    tf->den[0] = 2.0; tf->den[1] = 3.0; tf->den[2] = 1.0;
    state_space_t *ss = tf_to_controllable_canonical(tf);
    CHECK(ss && ss->n==2, "realization");
    CHKF(matrix_get(ss->A,1,0), -2.0, 1e-6, "A[1,0]");
    CHKF(matrix_get(ss->A,1,1), -3.0, 1e-6, "A[1,1]");
    ss_free(ss); tf_free(tf);
    PASS();
}

static void test_stability(void) {
    TEST("stability");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,-1); matrix_set(ss->A,1,1,-2);
    CHECK(ss_is_stable_ct(ss), "should be stable");
    matrix_set(ss->A,0,0,1);
    CHECK(!ss_is_stable_ct(ss), "should be unstable");
    ss_free(ss);
    PASS();
}

static void test_similarity(void) {
    TEST("similarity transform");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,0); matrix_set(ss->A,0,1,1);
    matrix_set(ss->A,1,0,-2); matrix_set(ss->A,1,1,-3);
    matrix_set(ss->B,1,0,1);
    matrix_t *T = matrix_identity(2);
    state_space_t *ts = ss_similarity_transform(ss, T);
    CHECK(ts, "transform");
    CHKF(matrix_get(ts->A,0,0), 0.0, 1e-6, "A same");
    ss_free(ss); matrix_free(T); ss_free(ts);
    PASS();
}

static void test_gramian(void) {
    TEST("controllability gramian");
    state_space_t *ss = ss_alloc(2, 1, 1);
    matrix_set(ss->A,0,0,-1); matrix_set(ss->A,1,1,-2);
    matrix_set(ss->B,1,0,1);
    matrix_t *Wc = controllability_gramian(ss);
    CHECK(Wc, "gramian");
    CHKF(matrix_get(Wc,1,1), 0.25, 1e-6, "Wc[1,1]");
    matrix_free(Wc); ss_free(ss);
    PASS();
}

int main(void) {
    printf("=== mini-canonical-forms Test Suite ===\n\n");
    test_matrix_ops();
    test_matrix_identity();
    test_matrix_arithmetic();
    test_matrix_inverse();
    test_matrix_det();
    test_ss_lifecycle();
    test_controllability();
    test_observability();
    test_ccf();
    test_tf_to_ccf();
    test_stability();
    test_similarity();
    test_gramian();
    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
