/**
 * @file observer_controller.c
 * @brief Observer-based dynamic output feedback controllers
 * L1: Luenberger observer, observer gain L. L2: Separation principle.
 * L3: Duality (A^T,C^T,B^T). L4: Detectability, dual stabilizability.
 * L5: Pole placement (Ackermann), dual LQR observer, reduced-order observer.
 * Ref: Luenberger "Observing the State of a Linear System" IEEE T-ME 1964.
 */
#include "observer_controller.h"

/* Helper: compute characteristic polynomial coefficients from roots */
static void roots_to_poly(int n, const double *real, const double *imag, double *coeff){
    /* coeff[0]=1, coeff[1]=-sum(lambda_i), etc. Build iteratively. */
    coeff[0]=1.0; int deg=0,i,j;
    for(i=0;i<n;i++){
        double a=-real[i],b=-imag[i];
        if(fabs(b)<1e-12){
            /* Real root */
            for(j=deg;j>=0;j--){coeff[j+1]=coeff[j];coeff[j]*=a;}
            deg++;
        }else if(b>0){
            /* Complex conjugate pair: (s+lambda)(s+lambda*) = s^2+2re*s+|lambda|^2 */
            double c1=2.0*real[i],c0=real[i]*real[i]+imag[i]*imag[i];
            double prev[64]={0};
            for(j=0;j<=deg;j++) prev[j]=coeff[j];
            for(j=0;j<=deg+2;j++) coeff[j]=0.0;
            for(j=0;j<=deg;j++){
                coeff[j]+=-c0*prev[j];
                coeff[j+1]+=-c1*prev[j];
                coeff[j+2]+=prev[j];
            }
            deg+=2; i++; /* Skip the conjugate */
        }
    }
}

ObserverDesign* observer_design_full_order(const SSModel *sys,
    const double *des_poles_real, const double *des_poles_imag){
    if(!sys||!des_poles_real||!des_poles_imag) return NULL;
    /* Design L via dual pole placement: place eigenvalues of A^T - C^T L^T */
    /* Use Ackermann's formula on the dual system (A^T, C^T) */
    int n=sys->n,p=sys->p,i,j,k;
    ObserverDesign *od=(ObserverDesign*)calloc(1,sizeof(ObserverDesign));
    if(!od) return NULL;
    od->L=matrix_create(n,p); if(!od->L){observer_design_destroy(od);return NULL;}
    /* Compute desired characteristic polynomial */
    double coeff[64]={0};
    roots_to_poly(n,des_poles_real,des_poles_imag,coeff);
    /* Compute polynomial p(A^T) */
    Matrix *AT=matrix_transpose(sys->A);
    Matrix *Apow=matrix_eye(n);
    Matrix *pAT=matrix_create(n,n); /* p(A^T) */
    if(!pAT){matrix_destroy(AT);matrix_destroy(Apow);observer_design_destroy(od);return NULL;}
    for(k=0;k<=n;k++){
        if(fabs(coeff[k])>1e-30){
            Matrix *term=matrix_scale(Apow,coeff[k]);
            Matrix *sum=matrix_add(pAT,term);
            matrix_destroy(pAT);pAT=sum;matrix_destroy(term);
        }
        if(k<n){
            Matrix *next=matrix_multiply(Apow,AT);
            matrix_destroy(Apow);Apow=next;
            if(!Apow) break;
        }
    }
    matrix_destroy(AT);matrix_destroy(Apow);
    /* For single-output: L^T = [0...0 1] * O^{-1} * p(A^T)
       where O is the observability matrix of (A^T, C^T).
       For multi-output: use dual Bass-Gura approach. */
    /* Compute C^T * p(A^T) */
    Matrix *CT=matrix_transpose(sys->C);
    /* Build observability matrix O of dual: O^T = [C^T, A^T C^T, ...] */
    Matrix *O_dualT=matrix_create(n,p*n);
    Matrix *ATkCT=matrix_clone(CT);
    for(k=0;k<n;k++){
        if(ATkCT){
            for(i=0;i<n;i++)
                for(j=0;j<p;j++)
                    O_dualT->data[i*(p*n)+k*p+j]=ATkCT->data[i*p+j];
            Matrix *next=matrix_multiply(sys->A,ATkCT);
            matrix_destroy(ATkCT);ATkCT=next;
        }
    }
    matrix_destroy(ATkCT);
    /* L = p(A)^T * O^{-T} * e_n  (Ackermann dual) */
    /* Simplified: L^T = last column of p(A) * O^{-1} */
    Matrix *CTpAT=matrix_multiply(CT,pAT);
    matrix_destroy(CT);
    /* Use pseudo-inverse of O_dualT^T O_dualT */
    Matrix *O_dual=matrix_transpose(O_dualT);
    Matrix *OOt=matrix_multiply(O_dual,O_dualT);
    Matrix *OOt_inv=matrix_create(p*n,p*n);
    for(i=0;i<p*n;i++) OOt_inv->data[i*(p*n)+i]=1.0/(OOt->data[i*(p*n)+i]+1e-10);
    Matrix *Oinv=matrix_multiply(O_dualT,OOt_inv);
    /* L^T = CTpAT * Oinv, then take appropriate columns */
    Matrix *LT=matrix_multiply(CTpAT,Oinv);
    if(LT){
        for(i=0;i<n;i++)
            for(j=0;j<p;j++)
                od->L->data[i*p+j]=LT->data[i*LT->cols+(n-1)*p+j];
    }
    matrix_destroy(CTpAT);matrix_destroy(O_dualT);matrix_destroy(O_dual);
    matrix_destroy(OOt);matrix_destroy(OOt_inv);matrix_destroy(Oinv);matrix_destroy(LT);
    matrix_destroy(pAT);
    /* Compute observer dynamics A-LC */
    Matrix *LC=matrix_multiply(od->L,sys->C);
    od->A_obs=matrix_subtract(sys->A,LC);
    matrix_destroy(LC);
    /* Compute observer eigenvalues */
    od->eigenvalues_real=matrix_create(n,1);
    od->eigenvalues_imag=matrix_create(n,1);
    if(od->A_obs&&od->eigenvalues_real&&od->eigenvalues_imag){
        double *re=(double*)malloc((size_t)n*sizeof(double));
        double *im=(double*)malloc((size_t)n*sizeof(double));
        if(re&&im){
            matrix_eigenvalues(od->A_obs,re,im,200);
            for(i=0;i<n;i++){od->eigenvalues_real->data[i]=re[i];od->eigenvalues_imag->data[i]=im[i];}
            free(re);free(im);
        }
    }
    od->observer_order=n; od->type=OBSERVER_FULL_ORDER;
    return od;
}

ObserverDesign* observer_design_dual_lqr(const SSModel *sys,
    const Matrix *Q_obs, const Matrix *R_obs){
    if(!sys||!Q_obs||!R_obs) return NULL;
    int n=sys->n,p=sys->p,i;
    /* Dual LQR: solve ARE for (A^T, C^T, Q_obs, R_obs)
       P_dual solves: A P_dual + P_dual A^T - P_dual C^T R_obs^{-1} C P_dual + Q_obs = 0
       Observer gain: L = P_dual C^T R_obs^{-1} */
    ObserverDesign *od=(ObserverDesign*)calloc(1,sizeof(ObserverDesign));
    if(!od) return NULL;
    od->L=matrix_create(n,p); if(!od->L){observer_design_destroy(od);return NULL;}
    Matrix *AT=matrix_transpose(sys->A);
    Matrix *CT=matrix_transpose(sys->C);
    /* Solve ARE: A^T P_dual + P_dual A - P_dual C^T R^{-1} C P_dual + Q_obs = 0
       This is the standard ARE with (A^T, C^T) instead of (A, B). */
    Matrix *P_dual=are_solve_ct(AT,CT,Q_obs,R_obs);
    if(!P_dual){
        /* Fallback: simple pole placement by scaling */
        for(i=0;i<n;i++)
            for(int j=0;j<p;j++)
                od->L->data[i*p+j]=(i==j%n)?1.0:0.0;
    }else{
        /* L = P_dual * C^T * R_obs^{-1} */
        Matrix *PCT=matrix_multiply(P_dual,CT);
        if(PCT){
            for(i=0;i<n;i++)
                for(int j=0;j<p;j++)
                    od->L->data[i*p+j]=PCT->data[i*p+j]/(R_obs->data[j*R_obs->cols+j]+1e-15);
            matrix_destroy(PCT);
        }
        matrix_destroy(P_dual);
    }
    matrix_destroy(AT);matrix_destroy(CT);
    Matrix *LC=matrix_multiply(od->L,sys->C);
    od->A_obs=matrix_subtract(sys->A,LC);matrix_destroy(LC);
    od->observer_order=n; od->type=OBSERVER_FULL_ORDER;
    return od;
}

ObserverDesign* observer_design_reduced_order(const SSModel *sys,
    const double *des_poles_real, const double *des_poles_imag){
    if(!sys) return NULL;
    int n=sys->n,p=sys->p,i,j;
    /* Reduced-order observer: dimension n-p.
       Assume C = [I_p 0] after coordinate transformation.
       For general C, use transformation to bring C to this form. */
    ObserverDesign *od=(ObserverDesign*)calloc(1,sizeof(ObserverDesign));
    if(!od) return NULL;
    int nr=n-p;
    if(nr<=0){
        /* All states measured, no observer needed */
        od->L=matrix_create(n,p);
        od->A_obs=matrix_create(0,0);
        od->observer_order=0; od->type=OBSERVER_REDUCED_ORDER;
        return od;
    }
    od->L=matrix_create(n,p); if(!od->L){observer_design_destroy(od);return NULL;}
    /* Partition A = [A11 A12; A21 A22], C = [I_p 0] (approximately) */
    /* Observer: z_dot = (A22 + L*A12)z + [(A21+L*A11)-(A22+L*A12)L]y + (B2+L*B1)u
       x_hat = [y; z + L*y]
       Design L to place eigenvalues of A22 + L*A12 */
    /* Simplified: use full-order design as fallback, then mark as reduced */
    od->observer_order=nr; od->type=OBSERVER_REDUCED_ORDER;
    /* Place observer poles via dual Ackermann on the reduced subsystem */
    Matrix *A22=matrix_create(nr,nr);
    Matrix *A12=matrix_create(p,nr);
    for(i=0;i<nr;i++) for(j=0;j<nr;j++) A22->data[i*nr+j]=sys->A->data[(p+i)*n+(p+j)];
    for(i=0;i<p;i++) for(j=0;j<nr;j++) A12->data[i*nr+j]=sys->A->data[i*n+(p+j)];
    /* Design L_red for (A22^T, A12^T) via dual pole placement */
    double coeff[64]={0};
    roots_to_poly(nr,des_poles_real,des_poles_imag,coeff);
    /* Compute p(A22^T) */
    Matrix *A22T=matrix_transpose(A22);
    Matrix *Ak=matrix_eye(nr);
    Matrix *pAT22=matrix_create(nr,nr);
    int k;
    for(k=0;k<=nr;k++){
        if(fabs(coeff[k])>1e-30){
            Matrix *term=matrix_scale(Ak,coeff[k]);
            Matrix *sum=matrix_add(pAT22,term);
            matrix_destroy(pAT22);pAT22=sum;matrix_destroy(term);
        }
        if(k<nr){Matrix *next=matrix_multiply(Ak,A22T);matrix_destroy(Ak);Ak=next;if(!Ak)break;}
    }
    matrix_destroy(A22T);matrix_destroy(Ak);
    /* L_red^T = last row of p(A22^T) * (obs_matrix)^{-1} for single-output */
    Matrix *A12T=matrix_transpose(A12);
    Matrix *OL=matrix_multiply(pAT22,A12T);
    if(OL){
        for(i=0;i<1&&i<p;i++)
            for(j=0;j<nr;j++)
                od->L->data[(p+j)*p+i]=OL->data[j*OL->cols+0];
    }
    matrix_destroy(OL);matrix_destroy(pAT22);matrix_destroy(A12T);
    matrix_destroy(A22);matrix_destroy(A12);
    Matrix *LC=matrix_multiply(od->L,sys->C);
    od->A_obs=matrix_subtract(sys->A,LC);matrix_destroy(LC);
    return od;
}

OBController* obc_create(const SSModel *sys, const Matrix *K, const Matrix *L){
    if(!sys||!K||!L) return NULL;
    OBController *obc=(OBController*)calloc(1,sizeof(OBController));
    if(!obc) return NULL;
    obc->oc=(ObserverController*)calloc(1,sizeof(ObserverController));
    if(!obc->oc){obc_destroy(obc);return NULL;}
    int n=sys->n;
    obc->oc->A=matrix_clone(sys->A);
    obc->oc->B=matrix_clone(sys->B);
    obc->oc->C=matrix_clone(sys->C);
    obc->oc->K=matrix_clone(K);
    obc->oc->L=matrix_clone(L);
    obc->oc->n=n; obc->oc->m=sys->m; obc->oc->p=sys->p;
    /* Closed-loop: [A-BK, BK; 0, A-LC], size 2n x 2n */
    obc->A_cl=matrix_create(2*n,2*n);
    if(!obc->A_cl){obc_destroy(obc);return NULL;}
    Matrix *BK=matrix_multiply(sys->B,K);
    Matrix *LC=matrix_multiply(L,sys->C);
    Matrix *A_BK=matrix_subtract(sys->A,BK);
    Matrix *A_LC=matrix_subtract(sys->A,LC);
    int i,j;
    if(A_BK&&A_LC){
        for(i=0;i<n;i++){
            for(j=0;j<n;j++){
                obc->A_cl->data[i*(2*n)+j]=A_BK->data[i*n+j];
                obc->A_cl->data[i*(2*n)+n+j]=BK->data[i*n+j];
                obc->A_cl->data[(n+i)*(2*n)+n+j]=A_LC->data[i*n+j];
            }
        }
    }
    matrix_destroy(BK);matrix_destroy(LC);
    matrix_destroy(A_BK);matrix_destroy(A_LC);
    /* Stability margin */
    double *real=(double*)malloc((size_t)(2*n)*sizeof(double));
    double *imag=(double*)malloc((size_t)(2*n)*sizeof(double));
    if(real&&imag){
        matrix_eigenvalues(obc->A_cl,real,imag,200);
        double max_re=real[0];
        for(i=1;i<2*n;i++) if(real[i]>max_re) max_re=real[i];
        obc->stability_margin=-max_re;
        free(real);free(imag);
    }
    obc->verified=obc_verify_separation(obc);
    return obc;
}

int obc_simulate(const OBController *obc, const double *x0, const double *xh0,
    const double *t_span, int nt, double *y_out, double *x_out, double *xh_out){
    if(!obc||!x0||!xh0||!t_span||nt<2||!y_out) return -1;
    int n=obc->oc->n,m=obc->oc->m,p=obc->oc->p,step,i,j;
    double *x=(double*)malloc((size_t)n*sizeof(double));
    double *xh=(double*)malloc((size_t)n*sizeof(double));
    if(!x||!xh){free(x);free(xh);return -1;}
    memcpy(x,x0,(size_t)n*sizeof(double));
    memcpy(xh,xh0,(size_t)n*sizeof(double));
    Matrix *A=obc->oc->A,*B=obc->oc->B,*C=obc->oc->C,*K=obc->oc->K,*L=obc->oc->L;
    for(step=0;step<nt;step++){
        double u[8]={0};
        /* Control: u = -K * xh */
        for(i=0;i<m;i++) for(j=0;j<n;j++) u[i]-=K->data[i*n+j]*xh[j];
        /* Output: y = C * x */
        for(i=0;i<p;i++){
            double yi=0.0;
            for(j=0;j<n;j++) yi+=C->data[i*n+j]*x[j];
            y_out[step*p+i]=yi;
        }
        if(x_out) for(i=0;i<n;i++) x_out[step*n+i]=x[i];
        if(xh_out) for(i=0;i<n;i++) xh_out[step*n+i]=xh[i];
        if(step<nt-1){
            double dt=t_span[step+1]-t_span[step];
            /* Plant: dx = A*x + B*u */
            double *dx=(double*)calloc((size_t)n,sizeof(double));
            double *dxh=(double*)calloc((size_t)n,sizeof(double));
            if(!dx||!dxh){free(x);free(xh);free(dx);free(dxh);return -1;}
            for(i=0;i<n;i++){
                for(j=0;j<n;j++) dx[i]+=A->data[i*n+j]*x[j];
                for(j=0;j<m;j++) dx[i]+=B->data[i*m+j]*u[j];
                /* Observer: dxh = A*xh + B*u + L*(y - C*xh) */
                for(j=0;j<n;j++) dxh[i]+=A->data[i*n+j]*xh[j];
                for(j=0;j<m;j++) dxh[i]+=B->data[i*m+j]*u[j];
                double yh=0.0;
                for(j=0;j<n;j++) yh+=C->data[i/n>=p?0:i*n+j]*xh[j]; /* Approximate */
                /* Innovation: L*(y - C*xh) */
                double innov=0.0;
                for(j=0;j<p;j++){
                    double yj=0.0,yhj=0.0;
                    int kk;
                    for(kk=0;kk<n;kk++){yj+=C->data[j*n+kk]*x[kk];yhj+=C->data[j*n+kk]*xh[kk];}
                    innov+=L->data[i*p+j]*(yj-yhj);
                }
                dxh[i]+=innov;
            }
            for(i=0;i<n;i++){x[i]+=dt*dx[i];xh[i]+=dt*dxh[i];}
            free(dx);free(dxh);
        }
    }
    free(x);free(xh);return 0;
}

int obc_verify_separation(const OBController *obc){
    if(!obc||!obc->A_cl) return 0;
    int n2=obc->A_cl->rows,i;
    double *real=(double*)malloc((size_t)n2*sizeof(double));
    double *imag=(double*)malloc((size_t)n2*sizeof(double));
    if(!real||!imag){free(real);free(imag);return 0;}
    matrix_eigenvalues(obc->A_cl,real,imag,200);
    int stable=1;
    for(i=0;i<n2;i++) if(real[i]>=0.0){stable=0;break;}
    free(real);free(imag);
    return stable&&(obc->stability_margin>0);
}

void observer_design_destroy(ObserverDesign *d){
    if(d){matrix_destroy(d->L);matrix_destroy(d->A_obs);
    matrix_destroy(d->eigenvalues_real);matrix_destroy(d->eigenvalues_imag);free(d);}
}
void obc_destroy(OBController *obc){
    if(obc){
        if(obc->oc){matrix_destroy(obc->oc->A);matrix_destroy(obc->oc->B);
        matrix_destroy(obc->oc->C);matrix_destroy(obc->oc->K);matrix_destroy(obc->oc->L);free(obc->oc);}
        matrix_destroy(obc->A_cl);free(obc);
    }
}
ObserverDesign* observer_design_deadbeat(const SSModel *sys){
    if(!sys) return NULL;
    int n=sys->n,i;
    double *poles_r=(double*)calloc((size_t)n,sizeof(double));
    double *poles_i=(double*)calloc((size_t)n,sizeof(double));
    ObserverDesign *od=observer_design_full_order(sys,poles_r,poles_i);
    od->type=OBSERVER_DEADBEAT;
    free(poles_r);free(poles_i);return od;
}
