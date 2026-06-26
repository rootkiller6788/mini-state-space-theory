#include "output_feedback.h"
#include "static_output_feedback.h"
#include "observer_controller.h"
#include "lqg_controller.h"
#include "output_feedback_analysis.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>

static int passed = 0, failed = 0;
#define T(n) do{printf("  %s ... ",n);}while(0)
#define P() do{printf("PASSED\n");passed++;}while(0)
#define F(m) do{printf("FAILED: %s\n",m);failed++;}while(0)
#define C(c,m) do{if(c)P();else F(m);}while(0)

static void t_matrix_create(void){
    T("matrix_create");
    Matrix *m=matrix_create(3,4);
    C(m&&m->rows==3&&m->cols==4,"create failed");
    matrix_destroy(m);
}
static void t_matrix_eye(void){
    T("matrix_eye");
    Matrix *m=matrix_eye(3);
    int ok=(m!=NULL);
    if(ok){int i;for(i=0;i<3;i++){if(m->data[i*3+i]!=1.0)ok=0;}}
    C(ok,"eye check failed");
    matrix_destroy(m);
}
static void t_matrix_mult(void){
    T("matrix_multiply");
    double Ad[]={1,2,3,4},Bd[]={1,0,0,1};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    Matrix *B=matrix_create_from_array(2,2,Bd);
    Matrix *Cmat=matrix_multiply(A,B);
    int ok=(Cmat&&fabs(Cmat->data[0]-1.0)<1e-10&&fabs(Cmat->data[1]-2.0)<1e-10
            &&fabs(Cmat->data[2]-3.0)<1e-10&&fabs(Cmat->data[3]-4.0)<1e-10);
    C(ok,"mult result wrong");
    matrix_destroy(A);matrix_destroy(B);matrix_destroy(Cmat);
}
static void t_matrix_transpose(void){
    T("matrix_transpose");
    double Ad[]={1,2,3,4,5,6};
    Matrix *A=matrix_create_from_array(2,3,Ad);
    Matrix *At=matrix_transpose(A);
    int ok=(At&&At->rows==3&&At->cols==2&&fabs(At->data[0]-1.0)<1e-10&&fabs(At->data[1]-4.0)<1e-10);
    C(ok,"transpose wrong");
    matrix_destroy(A);matrix_destroy(At);
}
static void t_matrix_solve(void){
    T("matrix_solve");
    double Ad[]={2,1,1,3},bd[]={5,6};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    Vector *b=vector_create_from_array(2,bd);
    Vector *x=matrix_solve(A,b);
    int ok=(x&&fabs(x->data[0]-1.8)<0.01&&fabs(x->data[1]-1.4)<0.01);
    C(ok,"solve wrong");
    matrix_destroy(A);vector_destroy(b);vector_destroy(x);
}
static void t_eigenvalues(void){
    T("matrix_eigenvalues");
    double Ad[]={0,1,-2,-3};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    double real[4],imag[4];
    int n=matrix_eigenvalues(A,real,imag,200);
    int ok=(n==2);
    if(ok)ok=((fabs(real[0]+1.0)<0.2&&fabs(real[1]+2.0)<0.2)||
              (fabs(real[0]+2.0)<0.2&&fabs(real[1]+1.0)<0.2));
    C(ok,"eig wrong");
    matrix_destroy(A);
}
static void t_ss_create(void){
    T("ss_create");
    SSModel *sys=ss_create(2,1,1);
    C(sys&&sys->n==2&&sys->m==1&&sys->p==1,"create failed");
    ss_destroy(sys);
}
static void t_ss_stability(void){
    T("ss_stability");
    double Ad[]={0,1,-2,-3},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    C(ss_check_stability(sys,1e-6)==OF_STABLE,"should be stable");
    ss_destroy(sys);
}
static void t_controllability(void){
    T("controllability");
    double Ad[]={0,1,-2,-3},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    Matrix *Cmat=ss_controllability_matrix(sys);
    int r=matrix_rank(Cmat,1e-6);
    C(r==2,"should be rank 2");
    matrix_destroy(Cmat);ss_destroy(sys);
}
static void t_observability(void){
    T("observability");
    double Ad[]={0,1,-2,-3},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    Matrix *Omat=ss_observability_matrix(sys);
    int r=matrix_rank(Omat,1e-6);
    C(r==2,"should be rank 2");
    matrix_destroy(Omat);ss_destroy(sys);
}

static void t_lyapunov(void){
    T("lyapunov_stability");
    double Ad[]={-2,1,0,-3};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    C(lyapunov_stability_test(A)==1,"should be stable");
    matrix_destroy(A);
}
static void t_are(void){
    T("are_solver");
    /* Use a stable open-loop system: A = [-1 1; 0 -2] */
    double Ad[]={-1.0,1.0,0.0,-2.0},Bd[]={0.0,1.0};
    double Qd[]={1.0,0.0,0.0,1.0},Rd[]={1.0};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    Matrix *B=matrix_create_from_array(2,1,Bd);
    Matrix *Q=matrix_create_from_array(2,2,Qd);
    Matrix *R=matrix_create_from_array(1,1,Rd);
    Matrix *P=are_solve_ct(A,B,Q,R);
    /* For stable system, Kleinman iteration converges quickly */
    int ok=(P&&P->data[0]>=0.0&&P->data[3]>=0.0);
    C(ok,"ARE solution not positive semidefinite");
    matrix_destroy(A);matrix_destroy(B);matrix_destroy(Q);matrix_destroy(R);matrix_destroy(P);
}
static void t_sof(void){
    T("sof_verify");
    double Ad[]={0,1,-2,-3},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    Matrix *K=matrix_create(1,1);
    K->data[0]=2.0;
    C(sof_verify(sys,K)==1,"SOF should stabilize");
    matrix_destroy(K);ss_destroy(sys);
}
static void t_lqr(void){
    T("lqr_design");
    double Ad[]={0,1,0,0},Bd[]={0,1},Qd[]={1,0,0,1},Rd[]={1};
    Matrix *A=matrix_create_from_array(2,2,Ad);
    Matrix *B=matrix_create_from_array(2,1,Bd);
    Matrix *Q=matrix_create_from_array(2,2,Qd);
    Matrix *R=matrix_create_from_array(1,1,Rd);
    LQRDesign *lqr=lqr_design(A,B,Q,R);
    C(lqr&&lqr->K&&lqr->converged,"LQR failed");
    lqr_design_destroy(lqr);
    matrix_destroy(A);matrix_destroy(B);matrix_destroy(Q);matrix_destroy(R);
}
static void t_lqg(void){
    T("lqg_design");
    double Ad[]={0,1,0,0},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    Matrix *Q=matrix_eye(2),*R_mat=matrix_eye(1),*Qw=matrix_eye(2),*Rv=matrix_eye(1);
    LQGDesign *lqg=lqg_design(sys,Q,R_mat,Qw,Rv);
    C(lqg&&lqg->lqg&&lqg->obc,"LQG failed");
    lqg_design_destroy(lqg);
    matrix_destroy(Q);matrix_destroy(R_mat);matrix_destroy(Qw);matrix_destroy(Rv);ss_destroy(sys);
}
static void t_observer(void){
    T("observer_design");
    double Ad[]={0,1,-2,-3},Bd[]={0,1},Cd[]={1,0};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    double pr[]={-5,-6},pi[]={0,0};
    ObserverDesign *od=observer_design_full_order(sys,pr,pi);
    C(od&&od->L,"observer failed");
    observer_design_destroy(od);ss_destroy(sys);
}
static void t_separation(void){
    T("separation_principle");
    C(separation_principle_demo()==1,"separation failed");
}
static void t_h2(void){
    T("h2_norm");
    double Ad[]={-1,0,0,-2},Bd[]={1,1},Cd[]={1,1};
    SSModel *sys=ss_create_from_data(2,1,1,Ad,Bd,Cd,NULL,0,0.0);
    C(h2_norm(sys)>=0,"H2 norm negative");
    ss_destroy(sys);
}
int main(void){
    printf("=== mini-output-feedback Test Suite ===\n\n");
    printf("--- L1: Definitions ---\n");
    t_matrix_create();t_matrix_eye();t_ss_create();
    printf("\n--- L3: Matrix Operations ---\n");
    t_matrix_mult();t_matrix_transpose();t_matrix_solve();t_eigenvalues();
    printf("\n--- L2/L4: Stability ---\n");
    t_ss_stability();t_controllability();t_observability();t_lyapunov();
    printf("\n--- L5: Algorithms ---\n");
    t_are();t_sof();t_lqr();t_lqg();t_observer();
    printf("\n--- L6: Canonical Systems ---\n");
    t_separation();t_h2();
    printf("\n=== %d passed, %d failed ===\n",passed,failed);
    return (failed>0)?1:0;
}
