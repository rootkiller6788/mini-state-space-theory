/**
 * @file lqg_controller.c
 * @brief LQG Controller: LQR + Kalman filter optimal output feedback
 * L1: LQG structure. L2: Certainty equivalence, separation theorem for LQG.
 * L3: Two Riccati equations. L4: Separation theorem proof. L5: LQG synthesis.
 * L6: LQG/LTR loop transfer recovery.
 * Ref: Anderson & Moore "Optimal Control", Doyle & Stein "LQG/LTR" IEEE TAC 1981.
 */
#include "lqg_controller.h"
#include "observer_controller.h"

LQRDesign* lqr_design(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R){
    if(!A||!B||!Q||!R) return NULL;
    int n=A->rows,m=B->cols,i,j;
    LQRDesign *d=(LQRDesign*)calloc(1,sizeof(LQRDesign)); if(!d) return NULL;
    d->P=are_solve_ct(A,B,Q,R);
    if(!d->P){lqr_design_destroy(d);return NULL;}
    d->K=matrix_create(m,n); if(!d->K){lqr_design_destroy(d);return NULL;}
    d->converged=1;
    /* K = R^{-1} B^T P */
    Matrix *BT=matrix_transpose(B);
    Matrix *BTP=matrix_multiply(BT,d->P);
    if(BTP){
        for(i=0;i<m;i++)
            for(j=0;j<n;j++)
                d->K->data[i*n+j]=BTP->data[i*n+j]/(R->data[i*R->cols+i]+1e-15);
        matrix_destroy(BTP);
    }
    matrix_destroy(BT);
    /* A_cl = A - B*K */
    Matrix *BK=matrix_multiply(B,d->K);
    d->A_cl=matrix_subtract(A,BK);matrix_destroy(BK);
    /* Cost = x0^T P x0 (for unit initial condition) */
    d->cost=matrix_trace(d->P);
    return d;
}

LQRDesign* lqr_design_dt(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R){
    if(!A||!B||!Q||!R) return NULL;
    int n=A->rows,m=B->cols,i,j;
    LQRDesign *d=(LQRDesign*)calloc(1,sizeof(LQRDesign)); if(!d) return NULL;
    d->P=are_solve_dt(A,B,Q,R);
    if(!d->P){lqr_design_destroy(d);return NULL;}
    d->K=matrix_create(m,n); if(!d->K){lqr_design_destroy(d);return NULL;}
    d->converged=1;
    Matrix *BT=matrix_transpose(B);
    Matrix *BTP=matrix_multiply(BT,d->P);
    Matrix *BTPA=matrix_multiply(BTP,A);
    /* K = (R + B^T P B)^{-1} B^T P A */
    Matrix *BTPB=matrix_multiply(BTP,B);
    Matrix *R_BTPB=matrix_add(R,BTPB);
    if(BTPA){
        for(i=0;i<m;i++)
            for(j=0;j<n;j++)
                d->K->data[i*n+j]=BTPA->data[i*n+j]/(R_BTPB->data[i*m+i]+1e-15);
    }
    matrix_destroy(BT);matrix_destroy(BTP);matrix_destroy(BTPA);matrix_destroy(BTPB);matrix_destroy(R_BTPB);
    Matrix *BK=matrix_multiply(B,d->K);
    d->A_cl=matrix_subtract(A,BK);matrix_destroy(BK);
    d->cost=matrix_trace(d->P);
    return d;
}

KalmanDesign* kalman_design(const Matrix *A, const Matrix *C, const Matrix *Q_w, const Matrix *R_v){
    if(!A||!C||!Q_w||!R_v) return NULL;
    int n=A->rows,p=C->rows,i,j;
    KalmanDesign *d=(KalmanDesign*)calloc(1,sizeof(KalmanDesign)); if(!d) return NULL;
    /* Filter ARE: A Sigma + Sigma A^T - Sigma C^T R_v^{-1} C Sigma + Q_w = 0
       = are_solve_ct(A^T, C^T, Q_w, R_v) (dual LQR) */
    Matrix *AT=matrix_transpose(A);
    Matrix *CT=matrix_transpose(C);
    d->Sigma=are_solve_ct(AT,CT,Q_w,R_v);
    matrix_destroy(AT);matrix_destroy(CT);
    if(!d->Sigma){kalman_design_destroy(d);return NULL;}
    d->L=matrix_create(n,p); if(!d->L){kalman_design_destroy(d);return NULL;}
    d->converged=1;
    /* L = Sigma C^T R_v^{-1} */
    Matrix *CT2=matrix_transpose(C);
    Matrix *SCT=matrix_multiply(d->Sigma,CT2);
    if(SCT){
        for(i=0;i<n;i++)
            for(j=0;j<p;j++)
                d->L->data[i*p+j]=SCT->data[i*p+j]/(R_v->data[j*R_v->cols+j]+1e-15);
        matrix_destroy(SCT);
    }
    matrix_destroy(CT2);
    /* A_kf = A - L*C */
    Matrix *LC=matrix_multiply(d->L,C);
    d->A_kf=matrix_subtract(A,LC);matrix_destroy(LC);
    return d;
}

KalmanDesign* kalman_design_dt(const Matrix *A, const Matrix *C, const Matrix *Q_w, const Matrix *R_v){
    if(!A||!C||!Q_w||!R_v) return NULL;
    int n=A->rows,p=C->rows,i,j;
    KalmanDesign *d=(KalmanDesign*)calloc(1,sizeof(KalmanDesign)); if(!d) return NULL;
    Matrix *AT=matrix_transpose(A);
    Matrix *CT=matrix_transpose(C);
    d->Sigma=are_solve_dt(AT,CT,Q_w,R_v);
    matrix_destroy(AT);matrix_destroy(CT);
    if(!d->Sigma){kalman_design_destroy(d);return NULL;}
    d->L=matrix_create(n,p); if(!d->L){kalman_design_destroy(d);return NULL;}
    d->converged=1;
    /* L = A Sigma C^T (R_v + C Sigma C^T)^{-1} */
    Matrix *AS=matrix_multiply(A,d->Sigma);
    Matrix *CT2=matrix_transpose(C);
    Matrix *ASCT=matrix_multiply(AS,CT2);
    Matrix *CS=matrix_multiply(C,d->Sigma);
    Matrix *CSCT=matrix_multiply(CS,CT2);
    Matrix *R_CSCT=matrix_add(R_v,CSCT);
    if(ASCT){
        for(i=0;i<n;i++)
            for(j=0;j<p;j++)
                d->L->data[i*p+j]=ASCT->data[i*p+j]/(R_CSCT->data[j*p+j]+1e-15);
    }
    matrix_destroy(AS);matrix_destroy(CT2);matrix_destroy(ASCT);
    matrix_destroy(CS);matrix_destroy(CSCT);matrix_destroy(R_CSCT);
    Matrix *LC=matrix_multiply(d->L,C);
    d->A_kf=matrix_subtract(A,LC);matrix_destroy(LC);
    return d;
}

LQGDesign* lqg_design(const SSModel *sys, const Matrix *Q, const Matrix *R,
    const Matrix *Q_w, const Matrix *R_v){
    if(!sys||!Q||!R||!Q_w||!R_v) return NULL;
    LQGDesign *d=(LQGDesign*)calloc(1,sizeof(LQGDesign)); if(!d) return NULL;
    /* Step 1: LQR */
    LQRDesign *lqr=lqr_design(sys->A,sys->B,Q,R);
    if(!lqr){lqg_design_destroy(d);return NULL;}
    /* Step 2: Kalman filter */
    KalmanDesign *kf=kalman_design(sys->A,sys->C,Q_w,R_v);
    if(!kf){lqr_design_destroy(lqr);lqg_design_destroy(d);return NULL;}
    /* Step 3: Combine */
    d->lqg=(LQGController*)calloc(1,sizeof(LQGController));
    if(!d->lqg){lqr_design_destroy(lqr);kalman_design_destroy(kf);lqg_design_destroy(d);return NULL;}
    d->lqg->K_lqr=matrix_clone(lqr->K);
    d->lqg->L_kf=matrix_clone(kf->L);
    d->lqg->P_lqr=matrix_clone(lqr->P);
    d->lqg->P_kf=matrix_clone(kf->Sigma);
    d->lqg->Q=matrix_clone(Q);
    d->lqg->R=matrix_clone(R);
    d->lqg->Q_w=matrix_clone(Q_w);
    d->lqg->R_v=matrix_clone(R_v);
    d->lqg->cost=lqr->cost;
    /* Build observer-based controller */
    d->obc=obc_create(sys,lqr->K,kf->L);
    if(d->obc) d->A_cl=matrix_clone(d->obc->A_cl);
    d->gm_min=-6.0; /* LQG has no guaranteed margins */
    d->pm_min=0.0;
    d->has_recovery=0;
    lqr_design_destroy(lqr);kalman_design_destroy(kf);
    return d;
}

LQGDesign* lqg_ltr_input(const SSModel *sys, const Matrix *Q, const Matrix *R,
    const Matrix *R_v, double q){
    if(!sys||!Q||!R||!R_v) return NULL;
    /* LQG/LTR at input: Q_w = B*B^T + q^2 * B*B^T */
    int n=sys->n,m=sys->m,i,j;
    Matrix *BBT=matrix_multiply(sys->B,matrix_transpose(sys->B));
    Matrix *Q_w=matrix_scale(BBT,1.0+q*q);
    LQGDesign *d=lqg_design(sys,Q,R,Q_w,R_v);
    if(d) d->has_recovery=1;
    matrix_destroy(BBT);matrix_destroy(Q_w);
    return d;
}

LQGDesign* lqg_ltr_output(const SSModel *sys, const Matrix *Q_w, const Matrix *R_v,
    const Matrix *R, double rho){
    if(!sys||!Q_w||!R_v||!R) return NULL;
    /* LQG/LTR at output: Q = C^T*C + rho^2 * C^T*C */
    int p=sys->p;
    Matrix *CTC=matrix_multiply(matrix_transpose(sys->C),sys->C);
    Matrix *Q_mat=matrix_scale(CTC,1.0+rho*rho);
    LQGDesign *d=lqg_design(sys,Q_mat,R,Q_w,R_v);
    if(d) d->has_recovery=1;
    matrix_destroy(CTC);matrix_destroy(Q_mat);
    return d;
}

int lqg_simulate(const LQGDesign *lqg, const double *x0, const double *xh0,
    const double *t_span, int nt, double *y_out, double *u_out){
    if(!lqg||!lqg->obc||!x0||!xh0||!t_span||nt<2||!y_out) return -1;
    int n=lqg->lqg->K_lqr->rows,m=lqg->lqg->K_lqr->cols,p=lqg->obc->oc->p;
    int step,i,j;
    double *x=(double*)malloc((size_t)n*sizeof(double));
    double *xh=(double*)malloc((size_t)n*sizeof(double));
    if(!x||!xh){free(x);free(xh);return -1;}
    memcpy(x,x0,(size_t)n*sizeof(double));
    memcpy(xh,xh0,(size_t)n*sizeof(double));
    Matrix *A=lqg->obc->oc->A,*B=lqg->obc->oc->B,*C=lqg->obc->oc->C;
    Matrix *K=lqg->lqg->K_lqr,*L=lqg->lqg->L_kf;
    for(step=0;step<nt;step++){
        double u[8]={0};
        for(i=0;i<K->rows;i++)
            for(j=0;j<K->cols;j++) u[i]-=K->data[i*K->cols+j]*xh[j];
        for(i=0;i<p;i++){
            double yi=0.0;
            for(j=0;j<n;j++) yi+=C->data[i*n+j]*x[j];
            y_out[step*p+i]=yi;
        }
        if(u_out) for(i=0;i<m;i++) u_out[step*m+i]=u[i];
        if(step<nt-1){
            double dt=t_span[step+1]-t_span[step];
            double *dx=(double*)calloc((size_t)n,sizeof(double));
            double *dxh=(double*)calloc((size_t)n,sizeof(double));
            if(!dx||!dxh){free(x);free(xh);free(dx);free(dxh);return -1;}
            for(i=0;i<n;i++){
                for(j=0;j<n;j++){dx[i]+=A->data[i*n+j]*x[j];dxh[i]+=A->data[i*n+j]*xh[j];}
                for(j=0;j<m;j++){dx[i]+=B->data[i*m+j]*u[j];dxh[i]+=B->data[i*m+j]*u[j];}
                for(j=0;j<p;j++){
                    double yj=0.0,yhj=0.0;
                    int kk;
                    for(kk=0;kk<n;kk++){yj+=C->data[j*n+kk]*x[kk];yhj+=C->data[j*n+kk]*xh[kk];}
                    dxh[i]+=L->data[i*p+j]*(yj-yhj);
                }
            }
            for(i=0;i<n;i++){x[i]+=dt*dx[i];xh[i]+=dt*dxh[i];}
            free(dx);free(dxh);
        }
    }
    free(x);free(xh);return 0;
}

double lqg_compute_cost(const double *x_data, const double *u_data,
    const Matrix *Q, const Matrix *R, int ns, int ni, int n_steps, double dt){
    double cost=0.0;
    int k,i,j;
    for(k=0;k<n_steps;k++){
        for(i=0;i<ns;i++)
            for(j=0;j<ns;j++)
                cost+=dt*x_data[k*ns+i]*Q->data[i*ns+j]*x_data[k*ns+j];
        for(i=0;i<ni;i++)
            for(j=0;j<ni;j++)
                cost+=dt*u_data[k*ni+i]*R->data[i*ni+j]*u_data[k*ni+j];
    }
    return cost;
}

void lqr_design_destroy(LQRDesign *d){
    if(d){matrix_destroy(d->K);matrix_destroy(d->P);matrix_destroy(d->A_cl);free(d);}
}
void kalman_design_destroy(KalmanDesign *d){
    if(d){matrix_destroy(d->L);matrix_destroy(d->Sigma);matrix_destroy(d->A_kf);free(d);}
}
void lqg_design_destroy(LQGDesign *d){
    if(d){
        if(d->lqg){matrix_destroy(d->lqg->K_lqr);matrix_destroy(d->lqg->L_kf);
        matrix_destroy(d->lqg->P_lqr);matrix_destroy(d->lqg->P_kf);
        matrix_destroy(d->lqg->Q);matrix_destroy(d->lqg->R);
        matrix_destroy(d->lqg->Q_w);matrix_destroy(d->lqg->R_v);free(d->lqg);}
        obc_destroy(d->obc);matrix_destroy(d->A_cl);free(d);
    }
}
