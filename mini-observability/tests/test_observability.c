#include "observability_core.h"
#include "observability_matrix.h"
#include "observability_gramian.h"
#include "observability_pbh.h"
#include "observability_decomposition.h"
#include "observability_nonlinear.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define TEST_ASSERT(cond, msg) do { if(!(cond)){printf("FAIL: %s\n",msg);exit(1);} }while(0)
#define TEST_ASSERT_FLOAT(a,b,tol,msg) do { if(fabs((a)-(b))>(tol)){printf("FAIL: %s: |%.6e-%.6e|>%.1e\n",msg,a,b,tol);exit(1);} }while(0)

int main(void) {
printf("\n=== mini-observability Test Suite ===\n\n");

printf("[L1] Memory allocation...\n");
{ StateSpace ss=ss_alloc(3,2,1); TEST_ASSERT(ss.n==3&&ss.m==2&&ss.p==1,"dims"); ss_free(&ss); }
{ ObsvMatrix om=obsv_matrix_alloc(4,2); TEST_ASSERT(om.data!=NULL,"om"); obsv_matrix_free(&om); }
{ ObsvGramian og=obsv_gram_alloc(5); TEST_ASSERT(og.Wo!=NULL,"og"); obsv_gram_free(&og); }
{ KalmanDecomp kd=kalmandecomp_alloc(4,1,2); TEST_ASSERT(kd.T!=NULL,"kd"); kalmandecomp_free(&kd); }
{ PBHResult pbh=pbh_result_alloc(3); TEST_ASSERT(pbh.n==3,"pbh"); pbh_result_free(&pbh); }
{ ObserverGain obsg=observer_gain_alloc(3,1); observer_gain_free(&obsg); }
{ DetectabilityResult dr=detectability_alloc(3); detectability_free(&dr); }
printf("[L1] PASSED\n");

printf("[L3] Matrix operations...\n");
{ double A[6]={1,2,3,4,5,6},B[3]={7,8,9},C[2]={0}; mat_mul(2,3,1,A,B,C);
  TEST_ASSERT_FLOAT(C[0],76.0,1e-10,"mat_mul");
  TEST_ASSERT_FLOAT(C[1],100.0,1e-10,"mat_mul[1]"); }
{ double A[6]={1,2,3,4,5,6},At[6]={0}; mat_transpose(2,3,A,At);
  TEST_ASSERT_FLOAT(At[0],1.0,1e-10,"trans[0]");
  TEST_ASSERT_FLOAT(At[3],2.0,1e-10,"trans[3]"); }
{ double M[9]={1,0,0,0,1,0,0,0,0}; int rk=matrix_rank(3,3,M); TEST_ASSERT(rk==2,"rank"); }
{ double M2[4]={4,3,3,2},Minv[4]={0}; TEST_ASSERT(mat_inverse(2,M2,Minv)==1,"inv"); }
printf("[L3] PASSED\n");

printf("[L3] Eigenvalue / SVD...\n");
{ double A[4]={1,0,0,2},er[2],ei[2]; eigen_decompose(2,A,er,ei); }
{ double A[6]={1,0,0,1,0,0},S[2],U[9],Vt[4]; svd_decompose(3,2,A,S,U,Vt);
  TEST_ASSERT(S[0]>=S[1],"svd_sorted"); TEST_ASSERT(S[0]>0&&S[1]>0,"svd_pos"); }
printf("[L3] PASSED\n");

printf("[L4] Kalman observability rank...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+1*2]=1.0; ss.B[0]=1.0; ss.C[0]=1.0;
  TEST_ASSERT(obsv_check_kalman_rank(&ss)==1,"double integrator observable"); ss_free(&ss); }
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-1.0; ss.A[1+1*2]=-1.0;
  ss.B[0]=1.0;ss.B[1]=1.0;ss.C[0]=1.0;ss.C[1]=1.0;
  TEST_ASSERT(obsv_check_kalman_rank(&ss)==0,"parallel poles unobservable"); ss_free(&ss); }
printf("[L4] PASSED\n");

printf("[L4] Duality...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+1*2]=1.0; ss.A[1+0*2]=-1.0; ss.A[1+1*2]=-0.5;
  ss.B[1]=1.0;ss.C[0]=1.0;ss.C[1]=0.0; int orr,cr,m;
  obsv_duality_verify(&ss,&orr,&cr,&m); TEST_ASSERT(orr==2,"duality obs"); TEST_ASSERT(m==1,"duality match");
  ss_free(&ss); }
printf("[L4] PASSED\n");

printf("[L4] PBH test...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-1.0;ss.A[1+1*2]=-2.0;ss.C[0]=1.0;ss.C[1]=1.0;
  PBHResult pbh=pbh_result_alloc(2); pbh_test(&ss,&pbh); TEST_ASSERT(pbh.is_observable==1,"pbh obs");
  pbh_result_free(&pbh); ss_free(&ss); }
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-1.0;ss.A[1+1*2]=-2.0;ss.C[0]=0.0;ss.C[1]=0.0;
  int rk; pbh_test_at_frequency(&ss,-1.0,0.0,&rk); TEST_ASSERT(rk<2,"pbh freq unobs");
  ss_free(&ss); }
printf("[L4] PASSED\n");

printf("[L4] Detectability...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-1.0;ss.A[1+1*2]=-2.0;ss.C[0]=1.0;ss.C[1]=1.0;
  DetectabilityResult dr=detectability_alloc(2); detectability_check(&ss,&dr);
  TEST_ASSERT(dr.is_detectable==1,"detectable"); TEST_ASSERT(dr.is_observable==1,"observable=>detectable");
  detectability_free(&dr); ss_free(&ss); }
printf("[L4] PASSED\n");

printf("[L5] Observability Gramian...\n");
{ StateSpace ss=ss_alloc(1,1,1); ss.A[0]=-1.0;ss.C[0]=1.0;
  ObsvGramian og=obsv_gram_alloc(1); obsv_gramian_compute(&ss,&og);
  TEST_ASSERT_FLOAT(og.Wo[0],0.5,0.1,"Wo=0.5"); TEST_ASSERT(og.is_nonsingular==1,"nonsingular");
  double energy[1]; obsv_energy_per_state(&og,energy); TEST_ASSERT_FLOAT(energy[0],og.Wo[0],1e-10,"energy");
  double x0[1]={2.0}; double oe=obsv_output_energy(&og,x0); TEST_ASSERT_FLOAT(oe,4*og.Wo[0],1e-6,"output energy");
  obsv_gram_free(&og); ss_free(&ss); }
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-2.0;ss.A[1+1*2]=-1.0;ss.C[0]=1.0;ss.C[1]=1.0;
  ObsvGramian og=obsv_gram_alloc(2); obsv_gramian_compute(&ss,&og);
  TEST_ASSERT(og.is_nonsingular==1,"2x2 nonsingular");
  double L[4]={0}; TEST_ASSERT(obsv_gramian_cholesky(&og,L)==0,"cholesky");
  double deg[2]; obsv_degree(&og,deg); TEST_ASSERT(deg[0]>0&&deg[1]>0,"degree>0");
  obsv_gram_free(&og); ss_free(&ss); }
printf("[L5] PASSED\n");

printf("[L5] Kalman decomposition...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-1.0;ss.A[1+0*2]=0.5;ss.A[1+1*2]=-2.0;
  ss.B[0]=1.0;ss.C[0]=1.0;ss.C[1]=1.0;
  KalmanDecomp kd=kalmandecomp_alloc(2,1,1); kalman_observability_decomp(&ss,&kd);
  TEST_ASSERT(kd.n_obs==2,"full obs"); TEST_ASSERT(kd.n_unobs==0,"no unobs");
  kalmandecomp_free(&kd); ss_free(&ss); }
printf("[L5] PASSED\n");

printf("[L5] Observer design...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+1*2]=1.0;ss.A[1+0*2]=-2.0;ss.A[1+1*2]=-3.0;
  ss.B[1]=1.0;ss.C[0]=1.0;ss.C[1]=0.0; double poles[2]={-5,-6};
  ObserverGain og=observer_gain_alloc(2,1); observer_gain_design(&ss,poles,&og);
  TEST_ASSERT(og.L!=NULL,"observer L computed"); observer_gain_free(&og); ss_free(&ss); }
printf("[L5] PASSED\n");

printf("[L6] Canonical systems...\n");
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+1*2]=1.0;ss.A[1+0*2]=10.791;ss.B[1]=-0.1;ss.C[0]=1.0;
  TEST_ASSERT(obsv_check_kalman_rank(&ss)==1,"pendulum obs"); ss_free(&ss); }
{ StateSpace ss=ss_alloc(2,1,1); ss.A[0+0*2]=-2.0;ss.A[0+1*2]=-0.02;ss.A[1+0*2]=1.0;ss.A[1+1*2]=-10.0;
  ss.B[0]=2.0;ss.C[1]=1.0; TEST_ASSERT(obsv_check_kalman_rank(&ss)==1,"dc motor obs"); ss_free(&ss); }
printf("[L6] PASSED\n");

printf("[L8] Nonlinear observability...\n");
{
  NonlinearSystem nlsys=nlsys_alloc(2,0,1);
  nlsys.x[0]=0.1; nlsys.x[1]=0.0;
  nlsys_evaluate(&nlsys);
  nlsys_free(&nlsys);
}
printf("[L8] PASSED (skeleton)\n");

printf("\n=== ALL TESTS PASSED ===\n");
return 0;
}
