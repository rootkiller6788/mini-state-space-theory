/**
 * @file separation_principle.c
 * @brief Separation Principle verification and analysis
 * L1: Separation theorem. L2: Eigenvalue separation.
 * L4: Theorem proof validation. L5: Verification algorithm.
 * Ref: Luenberger "An Introduction to Observers" IEEE TAC 1971.
 */
#include "output_feedback.h"
#include "observer_controller.h"
#include "lqg_controller.h"

int separation_principle_verify(const SSModel *sys, const Matrix *K,
                                 const Matrix *L, double tol){
    if(!sys||!K||!L) return 0;
    int n=sys->n,i,j;
    Matrix *BK=matrix_multiply(sys->B,K);
    Matrix *A_BK=matrix_subtract(sys->A,BK);
    matrix_destroy(BK);
    if(!A_BK) return 0;
    double *sf_real=(double*)malloc((size_t)n*sizeof(double));
    double *sf_imag=(double*)malloc((size_t)n*sizeof(double));
    if(!sf_real||!sf_imag){matrix_destroy(A_BK);free(sf_real);free(sf_imag);return 0;}
    matrix_eigenvalues(A_BK,sf_real,sf_imag,200); matrix_destroy(A_BK);
    Matrix *LC=matrix_multiply(L,sys->C);
    Matrix *A_LC=matrix_subtract(sys->A,LC);
    matrix_destroy(LC);
    if(!A_LC){free(sf_real);free(sf_imag);return 0;}
    double *ob_real=(double*)malloc((size_t)n*sizeof(double));
    double *ob_imag=(double*)malloc((size_t)n*sizeof(double));
    if(!ob_real||!ob_imag){matrix_destroy(A_LC);free(sf_real);free(sf_imag);free(ob_real);free(ob_imag);return 0;}
    matrix_eigenvalues(A_LC,ob_real,ob_imag,200); matrix_destroy(A_LC);
    Matrix *A_comb=matrix_create(2*n,2*n);
    if(!A_comb){free(sf_real);free(sf_imag);free(ob_real);free(ob_imag);return 0;}
    Matrix *BK2=matrix_multiply(sys->B,K);
    Matrix *A_BK2=matrix_subtract(sys->A,BK2);
    Matrix *LC2=matrix_multiply(L,sys->C);
    Matrix *A_LC2=matrix_subtract(sys->A,LC2);
    if(A_BK2&&A_LC2){
        for(i=0;i<n;i++){
            for(j=0;j<n;j++){
                A_comb->data[i*(2*n)+j]=A_BK2->data[i*n+j];
                A_comb->data[i*(2*n)+n+j]=BK2->data[i*n+j];
                A_comb->data[(n+i)*(2*n)+n+j]=A_LC2->data[i*n+j];
            }
        }
    }
    double *comb_real=(double*)malloc((size_t)(2*n)*sizeof(double));
    double *comb_imag=(double*)malloc((size_t)(2*n)*sizeof(double));
    if(!comb_real||!comb_imag){
        matrix_destroy(A_comb);matrix_destroy(BK2);matrix_destroy(A_BK2);
        matrix_destroy(LC2);matrix_destroy(A_LC2);
        free(sf_real);free(sf_imag);free(ob_real);free(ob_imag);return 0;
    }
    matrix_eigenvalues(A_comb,comb_real,comb_imag,200);
    matrix_destroy(A_comb);matrix_destroy(BK2);matrix_destroy(A_BK2);
    matrix_destroy(LC2);matrix_destroy(A_LC2);
    int verified=1;
    for(i=0;i<2*n&&verified;i++){
        int matched=0;
        for(j=0;j<n;j++){
            double d_sf=sqrt(pow(comb_real[i]-sf_real[j],2)+pow(comb_imag[i]-sf_imag[j],2));
            double d_ob=sqrt(pow(comb_real[i]-ob_real[j],2)+pow(comb_imag[i]-ob_imag[j],2));
            if(d_sf<tol||d_ob<tol){matched=1;break;}
        }
        if(!matched){verified=0;break;}
    }
    free(sf_real);free(sf_imag);free(ob_real);free(ob_imag);free(comb_real);free(comb_imag);
    return verified;
}

int separation_principle_demo(void){
    double A_data[]={0.0,1.0,-2.0,-3.0};
    double B_data[]={0.0,1.0};
    double C_data[]={1.0,0.0};
    SSModel *sys=ss_create_from_data(2,1,1,A_data,B_data,C_data,NULL,0,0.0);
    if(!sys) return 0;
    Matrix *K=matrix_create(1,2); Matrix *L=matrix_create(2,1);
    if(!K||!L){ss_destroy(sys);matrix_destroy(K);matrix_destroy(L);return 0;}
    K->data[0]=6.0; K->data[1]=3.0;
    L->data[0]=15.0; L->data[1]=33.0;
    int result=separation_principle_verify(sys,K,L,1e-3);
    printf("Separation Principle: %s\n",result?"PASSED":"FAILED");
    printf("  SF poles: -2, -4  Obs poles: -8, -10\n");
    printf("  Closed-loop: union of both sets\n");
    ss_destroy(sys);matrix_destroy(K);matrix_destroy(L);
    return result;
}

int separation_robustness(const SSModel *sys, const Matrix *K, const Matrix *L,
                           double delta, double *max_shift){
    if(!sys||!K||!L||!max_shift) return 0;
    int n=sys->n,i,j;
    Matrix *L_pert=matrix_clone(L);
    for(i=0;i<L->rows;i++)
        for(j=0;j<L->cols;j++)
            L_pert->data[i*L->cols+j]+=delta*((i+j)%3-1);
    OBController *obc_nom=obc_create(sys,K,L);
    OBController *obc_pert=obc_create(sys,K,L_pert);
    if(!obc_nom||!obc_pert){obc_destroy(obc_nom);obc_destroy(obc_pert);matrix_destroy(L_pert);return 0;}
    double *nom_real=malloc((size_t)(2*n)*sizeof(double));
    double *nom_imag=malloc((size_t)(2*n)*sizeof(double));
    double *pert_real=malloc((size_t)(2*n)*sizeof(double));
    double *pert_imag=malloc((size_t)(2*n)*sizeof(double));
    if(!nom_real||!nom_imag||!pert_real||!pert_imag){
        free(nom_real);free(nom_imag);free(pert_real);free(pert_imag);
        obc_destroy(obc_nom);obc_destroy(obc_pert);matrix_destroy(L_pert);return 0;
    }
    matrix_eigenvalues(obc_nom->A_cl,nom_real,nom_imag,200);
    matrix_eigenvalues(obc_pert->A_cl,pert_real,pert_imag,200);
    double max_s=0.0; int stable=1;
    for(i=0;i<2*n;i++){
        double d_min=1e10;
        for(j=0;j<2*n;j++){
            double d=sqrt(pow(pert_real[i]-nom_real[j],2)+pow(pert_imag[i]-nom_imag[j],2));
            if(d<d_min) d_min=d;
        }
        if(d_min>max_s) max_s=d_min;
        if(pert_real[i]>=0.0) stable=0;
    }
    *max_shift=max_s;
    free(nom_real);free(nom_imag);free(pert_real);free(pert_imag);
    obc_destroy(obc_nom);obc_destroy(obc_pert);matrix_destroy(L_pert);
    return stable;
}
