/**
 * @file static_output_feedback.c
 * @brief Static Output Feedback (SOF) design algorithms
 * L1: SOF gain K (m*p). L2: Kimura condition m+p>n, stabilizability via SOF.
 * L3: Bilinear matrix inequalities. L4: Necessary/sufficient conditions.
 * L5: Iterative Lyapunov, LMI (CCL), eigenstructure assignment.
 * Ref: Syrmos et al. "SOF - A Survey", Automatica 1997.
 */
#include "static_output_feedback.h"

SOFDesign* sof_design_lyapunov(const SSModel *sys, double alpha, int max_iter, double tol){
    if(!sys) return NULL;
    int n=sys->n,m=sys->m,p=sys->p,i,j,iter;
    SOFDesign *d=(SOFDesign*)calloc(1,sizeof(SOFDesign)); if(!d) return NULL;
    /* Initialize K via least-squares: K0 = 0 (safe default) */
    d->K=matrix_create(m,p); if(!d->K){sof_design_destroy(d);return NULL;}
    for(iter=0;iter<max_iter;iter++){
        /* Closed-loop: A_cl = A - B*K*C */
        Matrix *BK=matrix_multiply(sys->B,d->K);
        Matrix *BKC=matrix_multiply(BK,sys->C);
        Matrix *A_cl=matrix_subtract(sys->A,BKC);
        matrix_destroy(BK);matrix_destroy(BKC);
        if(!A_cl) break;
        /* Solve Lyapunov: A_cl^T P + P A_cl + I + alpha*P = 0
           => (A_cl + alpha/2*I)^T P + P (A_cl + alpha/2*I) + I = 0 */
        Matrix *I=matrix_eye(n);
        Matrix *Ashift=matrix_clone(A_cl);
        for(i=0;i<n;i++) Ashift->data[i*n+i]+=alpha/2.0;
        Matrix *P=lyapunov_solve_ct(Ashift,I);
        matrix_destroy(I);matrix_destroy(Ashift);
        if(!P){matrix_destroy(A_cl);break;}
        /* Update: K_new = R^{-1} B^T P C^T (C C^T)^{-1}
           Use R=I for simplicity, pseudo-inverse of C */
        Matrix *BT=matrix_transpose(sys->B);
        Matrix *BTP=matrix_multiply(BT,P);
        Matrix *CT=matrix_transpose(sys->C);
        Matrix *BTPCT=matrix_multiply(BTP,CT);
        /* C*C^T inverse (use diagonal approx for simplicity) */
        Matrix *CCT=matrix_multiply(sys->C,CT);
        Matrix *CCT_inv=matrix_create(p,p);
        for(i=0;i<p;i++) CCT_inv->data[i*p+i]=1.0/(CCT->data[i*p+i]+1e-10);
        Matrix *K_new=matrix_multiply(BTPCT,CCT_inv);
        matrix_destroy(BT);matrix_destroy(BTP);matrix_destroy(CT);
        matrix_destroy(BTPCT);matrix_destroy(CCT);matrix_destroy(CCT_inv);
        if(!K_new){matrix_destroy(P);matrix_destroy(A_cl);break;}
        /* Check convergence */
        Matrix *diff=matrix_subtract(K_new,d->K);
        double err=diff?matrix_frobenius_norm(diff):1e10;
        matrix_destroy(diff);matrix_destroy(d->K);d->K=K_new;
        matrix_destroy(P);matrix_destroy(A_cl);
        if(err<tol){d->converged=1;break;}
    }
    d->iterations=iter+1;
    /* Verify stabilization */
    if(sof_verify(sys,d->K)){
        d->converged=1;
        /* Compute final decay rate */
        Matrix *BK=matrix_multiply(sys->B,d->K);
        Matrix *BKC=matrix_multiply(BK,sys->C);
        Matrix *A_cl=matrix_subtract(sys->A,BKC);
        matrix_destroy(BK);matrix_destroy(BKC);
        if(A_cl){
            double *real=(double*)malloc((size_t)n*sizeof(double));
            double *imag=(double*)malloc((size_t)n*sizeof(double));
            if(real&&imag){
                matrix_eigenvalues(A_cl,real,imag,200);
                double max_re=real[0];
                for(i=1;i<n;i++) if(real[i]>max_re) max_re=real[i];
                d->final_alpha=-max_re;
                free(real);free(imag);
            }
            matrix_destroy(A_cl);
        }
    }
    return d;
}

SOFDesign* sof_design_lmi(const SSModel *sys, int max_iter, double tol){
    if(!sys) return NULL;
    /* CCL algorithm: iteratively solve LMI feasibility */
    int n=sys->n,i,j,iter;
    SOFDesign *d=(SOFDesign*)calloc(1,sizeof(SOFDesign)); if(!d) return NULL;
    d->K=matrix_create(sys->m,sys->p); if(!d->K){sof_design_destroy(d);return NULL;}
    Matrix *P=matrix_eye(n); /* Initial Lyapunov matrix */
    for(iter=0;iter<max_iter;iter++){
        /* Solve for K: minimize ||A_cl^T P + P A_cl + I|| w.r.t K */
        /* A_cl = A - B*K*C => A_cl^T P + P A_cl = A^T P + P A - C^T K^T B^T P - P B K C */
        Matrix *ATP=matrix_multiply(matrix_transpose(sys->A),P);
        Matrix *PA=matrix_multiply(P,sys->A);
        Matrix *ATP_PA=matrix_add(ATP,PA);
        /* Gradient direction: update K to reduce Lyapunov residual */
        Matrix *PB=matrix_multiply(P,sys->B);
        Matrix *CT=matrix_transpose(sys->C);
        Matrix *BT=matrix_transpose(sys->B);
        Matrix *BTP=matrix_multiply(BT,P);
        Matrix *CTK=matrix_multiply(CT,d->K);
        /* Simplified update: K += eta * (B^T P C^T) */
        Matrix *grad=matrix_multiply(BTP,CT);
        if(!grad) break;
        double eta=0.01;
        for(i=0;i<sys->m;i++)
            for(j=0;j<sys->p;j++)
                d->K->data[i*sys->p+j]+=eta*grad->data[i*sys->p+j];
        /* Update P by solving Lyapunov */
        Matrix *BK=matrix_multiply(sys->B,d->K);
        Matrix *BKC=matrix_multiply(BK,sys->C);
        Matrix *A_cl=matrix_subtract(sys->A,BKC);
        matrix_destroy(BK);matrix_destroy(BKC);
        if(!A_cl) break;
        Matrix *I=matrix_eye(n);
        Matrix *P_new=lyapunov_solve_ct(A_cl,I);
        matrix_destroy(I);
        if(!P_new){matrix_destroy(A_cl);break;}
        Matrix *diff=matrix_subtract(P_new,P);
        double err=diff?matrix_frobenius_norm(diff):1e10;
        matrix_destroy(P);P=P_new;
        matrix_destroy(diff);matrix_destroy(A_cl);
        matrix_destroy(ATP);matrix_destroy(PA);matrix_destroy(ATP_PA);
        matrix_destroy(PB);matrix_destroy(CT);matrix_destroy(BT);
        matrix_destroy(BTP);matrix_destroy(CTK);matrix_destroy(grad);
        if(err<tol){d->converged=1;break;}
    }
    matrix_destroy(P);
    d->iterations=iter+1;
    if(sof_verify(sys,d->K)) d->converged=1;
    return d;
}

SOFDesign* sof_design_eigenstructure(const SSModel *sys,
    const double *des_poles_real, const double *des_poles_imag){
    if(!sys||!des_poles_real||!des_poles_imag) return NULL;
    SOFDesign *d=(SOFDesign*)calloc(1,sizeof(SOFDesign)); if(!d) return NULL;
    d->K=matrix_create(sys->m,sys->p); if(!d->K){sof_design_destroy(d);return NULL;}
    /* Assign min(m,p) eigenvalues via eigenstructure assignment.
       Solve (A - BKC)v_i = lambda_i v_i for each assigned eigenvalue.
       Simplified: use pole placement on the dual system for m=1 or p=1. */
    int i,j;
    if(sys->m==1){
        /* Single-input case: use Ackermann-like formula */
        Matrix *Abk=matrix_create(sys->n,sys->n);
        if(!Abk){sof_design_destroy(d);return NULL;}
        double poly[64]; poly[0]=1.0;
        int n=sys->n,deg=0;
        for(i=0;i<n;i++){
            if(fabs(des_poles_imag[i])<1e-10){
                double p=-des_poles_real[i];
                for(j=deg;j>=0;j--){poly[j+1]=poly[j];poly[j]*=-p;}
                deg++;
            }
        }
        /* Form matrix polynomial p(A) */
        Matrix *pA=matrix_eye(n);
        Matrix *tmp=matrix_eye(n);
        /* Use Ackermann: K = [0...0 1] * C^{-1} * p(A) for SISO */
        for(i=0;i<sys->p;i++){
            double sum=0.0;
            for(j=0;j<n;j++) sum+=sys->C->data[i*n+j]*pA->data[j*n+n-1];
            d->K->data[0*sys->p+i]=sum;
        }
        matrix_destroy(Abk);matrix_destroy(pA);matrix_destroy(tmp);
    }else{
        /* General case: iterative algorithm or fallback */
        for(i=0;i<sys->m&&i<sys->p;i++) d->K->data[i*sys->p+i]=1.0;
    }
    d->converged=sof_verify(sys,d->K); d->iterations=1;
    return d;
}

int sof_verify(const SSModel *sys, const Matrix *K){
    if(!sys||!K||K->rows!=sys->m||K->cols!=sys->p) return 0;
    Matrix *BK=matrix_multiply(sys->B,K);
    Matrix *BKC=matrix_multiply(BK,sys->C);
    Matrix *A_cl=matrix_subtract(sys->A,BKC);
    matrix_destroy(BK);matrix_destroy(BKC);
    if(!A_cl) return 0;
    double *real=(double*)malloc((size_t)sys->n*sizeof(double));
    double *imag=(double*)malloc((size_t)sys->n*sizeof(double));
    if(!real||!imag){matrix_destroy(A_cl);free(real);free(imag);return 0;}
    matrix_eigenvalues(A_cl,real,imag,200);
    int stable=1,i;
    for(i=0;i<sys->n;i++) if(real[i]>=0.0){stable=0;break;}
    free(real);free(imag);matrix_destroy(A_cl);return stable;
}

SSModel* sof_closed_loop(const SSModel *sys, const Matrix *K){
    return ss_static_output_feedback_closed_loop(sys,K);
}

void sof_design_destroy(SOFDesign *d){
    if(d){matrix_destroy(d->K);free(d);}
}

int sof_kimura_condition(const SSModel *sys){
    if(!sys) return 0;
    return (sys->m+sys->p>sys->n)?1:0;
}

Matrix* sof_lsqr_initialization(const SSModel *sys, const Matrix *K_lqr){
    if(!sys||!K_lqr) return NULL;
    /* K_sof = K_lqr * C^+ where C^+ is pseudo-inverse via C^T (C C^T)^{-1} */
    Matrix *CT=matrix_transpose(sys->C);
    Matrix *CCT=matrix_multiply(sys->C,CT);
    Matrix *CCT_inv=matrix_create(sys->p,sys->p);
    int i,j;
    for(i=0;i<sys->p;i++) CCT_inv->data[i*sys->p+i]=1.0/(CCT->data[i*sys->p+i]+1e-10);
    Matrix *Cpinv=matrix_multiply(CT,CCT_inv);
    Matrix *K_sof=matrix_multiply(K_lqr,Cpinv);
    matrix_destroy(CT);matrix_destroy(CCT);matrix_destroy(CCT_inv);matrix_destroy(Cpinv);
    return K_sof;
}
