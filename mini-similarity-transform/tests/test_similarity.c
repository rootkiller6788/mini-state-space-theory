#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "similarity_transform.h"
#include "canonical_forms.h"
#include "modal_decomposition.h"
#include "balancing_transform.h"
#include "invariance_verification.h"

#define TOL 1e-6
static int tests = 0, passed = 0;
#define CHECK(cond, msg) do { tests++; if (cond) { passed++; fprintf(stderr,"  PASS: %s\n",msg); } else { fprintf(stderr,"  FAIL: %s\n",msg); } } while(0)

int main(void) {
    fprintf(stderr, "\n=== mini-similarity-transform Test Suite ===\n\n"); fflush(stderr);

    /* 1. Matrix lifecycle */
    fprintf(stderr, "1..."); fflush(stderr);
    Matrix *m = matrix_create(2, 3);
    CHECK(m != NULL, "matrix_create");
    CHECK(m->rows == 2 && m->cols == 3, "matrix dimensions");
    Matrix *I = matrix_identity(3);
    CHECK(I != NULL && I->data[0][0] == 1.0, "matrix_identity");
    matrix_destroy(I);
    Matrix *c = matrix_copy(m);
    CHECK(c != NULL, "matrix_copy");
    matrix_fill(m, 7.0);
    CHECK(m->data[0][0] == 7.0, "matrix_fill");
    matrix_set(m, 1, 1, 42.0);
    CHECK(matrix_get(m, 1, 1) == 42.0, "matrix_set/get");
    CHECK(isnan(matrix_get(m, -1, 0)), "matrix_get bounds");
    matrix_destroy(c); matrix_destroy(m);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 2. Matrix arithmetic */
    fprintf(stderr, "2..."); fflush(stderr);
    Matrix *A = matrix_create(2, 2), *B = matrix_create(2, 2);
    A->data[0][0]=1; A->data[0][1]=2; A->data[1][0]=3; A->data[1][1]=4;
    B->data[0][0]=5; B->data[0][1]=6; B->data[1][0]=7; B->data[1][1]=8;
    Matrix *C = matrix_add(A, B);
    CHECK(C && fabs(C->data[0][0]-6.0)<TOL, "matrix_add");
    matrix_destroy(C);
    C = matrix_multiply(A, B);
    CHECK(C && fabs(C->data[0][0]-19.0)<TOL, "matrix_multiply");
    matrix_destroy(C);
    C = matrix_transpose(A);
    CHECK(C && fabs(C->data[0][1]-3.0)<TOL, "matrix_transpose");
    matrix_destroy(C);
    matrix_destroy(A); matrix_destroy(B);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 3. Determinant, trace, inverse */
    fprintf(stderr, "3..."); fflush(stderr);
    A = matrix_create(3, 3);
    A->data[0][0]=2; A->data[0][1]=1; A->data[0][2]=0;
    A->data[1][0]=1; A->data[1][1]=2; A->data[1][2]=1;
    A->data[2][0]=0; A->data[2][1]=1; A->data[2][2]=2;
    CHECK(fabs(matrix_determinant(A)-4.0)<1e-5, "matrix_determinant");
    CHECK(fabs(matrix_trace(A)-6.0)<TOL, "matrix_trace");
    Matrix *inv = matrix_inverse(A);
    CHECK(inv != NULL, "matrix_inverse");
    matrix_destroy(inv);
    matrix_destroy(A);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 4. Eigenvalues */
    fprintf(stderr, "4..."); fflush(stderr);
    A = matrix_create(2, 2);
    A->data[0][0]=-2; A->data[0][1]=1; A->data[1][0]=0; A->data[1][1]=-3;
    double *eig = matrix_eigenvalues(A, 100, 1e-10);
    CHECK(eig != NULL, "matrix_eigenvalues");
    double max_eig_err = 0;
    for (int i=0;i<2;i++) {
        double v=fabs(eig[2*i]+2.0), w=fabs(eig[2*i]+3.0);
        double best = (v<w)?v:w;
        if (best>max_eig_err) max_eig_err=best;
    }
    CHECK(max_eig_err<1e-5, "eigenvalue values");
    free(eig);
    matrix_destroy(A);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 5. SSModel and similarity transform */
    fprintf(stderr, "5..."); fflush(stderr);
    SSModel *sys = ss_model_create(2, 1, 1);
    sys->A.data[0][0]=-2; sys->A.data[0][1]=1;
    sys->A.data[1][0]=0; sys->A.data[1][1]=-3;
    sys->B.data[0][0]=1; sys->B.data[1][0]=1;
    sys->C.data[0][0]=1; sys->C.data[0][1]=0;
    Matrix *T = matrix_create(2,2);
    T->data[0][0]=2; T->data[0][1]=1; T->data[1][0]=1; T->data[1][1]=2;
    SSModel *trans = ss_similarity_transform(sys, T);
    CHECK(trans != NULL, "ss_similarity_transform");
    double ev_diff = ss_verify_eigenvalue_invariance(sys, T, 200, 1e-12);
    CHECK(ev_diff < 1e-3, "eigenvalue invariance");
    double tf_diff = ss_verify_transfer_function_invariance(sys, T, 5);
    CHECK(tf_diff < 1e-5, "transfer function invariance");
    ss_model_destroy(trans);
    matrix_destroy(T);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 6. Controllability and observability matrices */
    fprintf(stderr, "6..."); fflush(stderr);
    Matrix *Ctrb = ss_controllability_matrix(sys);
    CHECK(Ctrb != NULL, "controllability matrix");
    matrix_destroy(Ctrb);
    Matrix *Obsv = ss_observability_matrix(sys);
    CHECK(Obsv != NULL, "observability matrix");
    matrix_destroy(Obsv);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 7. PBH tests */
    fprintf(stderr, "7..."); fflush(stderr);
    int pbh_c = pbh_controllability_test(sys, 1e-8);
    CHECK(pbh_c == 1, "PBH controllability");
    int pbh_o = pbh_observability_test(sys, 1e-8);
    CHECK(pbh_o == 1, "PBH observability");
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 8. Canonical forms */
    fprintf(stderr, "8..."); fflush(stderr);
    CanonicalResult *ccf = canonical_controller_form(sys);
    CHECK(ccf != NULL && ccf->sys != NULL, "controller canonical form");
    canonical_result_destroy(ccf);
    fprintf(stderr, "OK\n"); fflush(stderr);

    fprintf(stderr, "9..."); fflush(stderr);
    CanonicalResult *ocf = canonical_observer_form(sys);
    CHECK(ocf != NULL && ocf->sys != NULL, "observer canonical form");
    canonical_result_destroy(ocf);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 10. Modal decomposition */
    fprintf(stderr, "10..."); fflush(stderr);
    Matrix *Adiag = matrix_create(2, 2);
    Adiag->data[0][0]=-1; Adiag->data[1][1]=-2;
    ModalDecomposition *md = modal_decompose(Adiag, 100, 1e-10);
    CHECK(md != NULL && md->n == 2, "modal_decompose");
    CHECK(modal_is_asymptotically_stable(md), "modal_is_asymptotically_stable");
    double tau = modal_dominant_time_constant(md);
    CHECK(fabs(tau-1.0)<1e-5, "dominant time constant");
    modal_decomposition_destroy(md);
    matrix_destroy(Adiag);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 11. Hankel singular values */
    fprintf(stderr, "11..."); fflush(stderr);
    double *hsv = hankel_singular_values(sys);
    CHECK(hsv != NULL && hsv[0] > 0, "hankel_singular_values");
    double hn = hankel_norm(sys);
    CHECK(hn > 0, "hankel_norm");
    CHECK(is_minimal(sys, 1e-10), "is_minimal");
    free(hsv);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 12. Characteristic polynomial */
    fprintf(stderr, "12..."); fflush(stderr);
    double coeffs[2];
    int cp_ret = characteristic_polynomial(&sys->A, coeffs);
    CHECK(cp_ret == 0, "characteristic_polynomial");
    CHECK(fabs(coeffs[0]-6.0)<1e-5 && fabs(coeffs[1]-5.0)<1e-5, "char poly values");
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 13. Companion matrix */
    fprintf(stderr, "13..."); fflush(stderr);
    double comp_coeffs[] = {5.0, 6.0, 1.0};
    Matrix *Acomp = companion_matrix_from_poly(comp_coeffs, 3);
    CHECK(Acomp != NULL, "companion_matrix_from_poly");
    CHECK(fabs(Acomp->data[2][0]+5.0)<TOL, "companion matrix values");
    matrix_destroy(Acomp);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 14. Matrix exponential */
    fprintf(stderr, "14..."); fflush(stderr);
    Matrix *Aexp = matrix_create(2, 2);
    Aexp->data[0][0]=0; Aexp->data[0][1]=1; Aexp->data[1][0]=0; Aexp->data[1][1]=0;
    Matrix *expA = matrix_exponential(Aexp, 20);
    CHECK(expA != NULL, "matrix_exponential");
    CHECK(fabs(expA->data[0][0]-1.0)<TOL && fabs(expA->data[0][1]-1.0)<TOL, "exp(nilpotent)");
    matrix_destroy(expA);
    matrix_destroy(Aexp);
    fprintf(stderr, "OK\n"); fflush(stderr);

    /* 15. Invariance report */
    fprintf(stderr, "15..."); fflush(stderr);
    T = matrix_create(2,2);
    T->data[0][0]=2; T->data[0][1]=1; T->data[1][0]=1; T->data[1][1]=2;
    int failures = run_full_invariance_report(sys, T, 1e-6);
    CHECK(failures == 0, "invariance report");
    matrix_destroy(T);
    fprintf(stderr, "OK\n"); fflush(stderr);

    ss_model_destroy(sys);

    /* 16. Border cases */
    fprintf(stderr, "16..."); fflush(stderr);
    CHECK(matrix_create(-1, 1) == NULL, "matrix_create invalid dim");
    CHECK(matrix_create(0, 1) == NULL, "matrix_create zero dim");
    A = matrix_create(2, 3);
    CHECK(isnan(matrix_determinant(A)), "determinant non-square");
    matrix_destroy(A);
    A = matrix_create(2, 2);
    A->data[0][0]=1; A->data[0][1]=2; A->data[1][0]=2; A->data[1][1]=4;
    CHECK(matrix_inverse(A) == NULL, "inverse singular");
    matrix_destroy(A);
    matrix_destroy(NULL);
    ss_model_destroy(NULL);
    fprintf(stderr, "OK\n"); fflush(stderr);

    fprintf(stderr, "\n=== RESULTS: %d / %d passed ===\n", passed, tests);
    return (passed == tests) ? 0 : 1;
}
