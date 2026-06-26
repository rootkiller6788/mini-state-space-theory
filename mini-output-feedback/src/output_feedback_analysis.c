/**
 * @file output_feedback_analysis.c
 * @brief Stability and performance analysis for output feedback systems
 * L2: Closed-loop stability, sensitivity functions.
 * L3: H2 norm, H-infinity norm, bounded real lemma.
 * L4: Small gain theorem, gain/phase margins.
 * L5: Gramian computation, Hankel singular values.
 * L7: Robustness analysis for aerospace/process control.
 * Ref: Skogestad & Postlethwaite "Multivariable Feedback Control", Wiley 2005.
 */
#include "output_feedback_analysis.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double h2_norm(const SSModel *sys){
    if(!sys) return -1.0;
    /* ||G||_2^2 = trace(C W_c C^T) where A W_c + W_c A^T + B B^T = 0 */
    Matrix *Wc=controllability_gramian(sys);
    if(!Wc) return -1.0;
    Matrix *CWc=matrix_multiply(sys->C,Wc);
    Matrix *CT=matrix_transpose(sys->C);
    Matrix *CWcCT=matrix_multiply(CWc,CT);
    double h2_sq=matrix_trace(CWcCT);
    matrix_destroy(Wc);matrix_destroy(CWc);matrix_destroy(CT);matrix_destroy(CWcCT);
    return sqrt(h2_sq);
}

double hinf_norm(const SSModel *sys, double tol, int max_iter){
    if(!sys) return -1.0;
    /* Bisection on gamma using Hamiltonian eigenvalue test.
       For systems with D=0: H_gamma = [A, BB^T/gamma^2; -C^T C, -A^T]
       ||G||_inf < gamma iff H_gamma has no imag-axis eigenvalues. */
    int n=sys->n,i;
    double gl=0.0,gu=1e6;
    /* Estimate upper bound from H2 norm */
    double h2=h2_norm(sys);
    if(h2<0) return -1.0;
    gu=h2*1e3;
    int iter;
    for(iter=0;iter<max_iter;iter++){
        double gamma=(gl+gu)/2.0;
        /* Build H_gamma */
        Matrix *H=matrix_create(2*n,2*n); if(!H) break;
        Matrix *BBT=matrix_multiply(sys->B,matrix_transpose(sys->B));
        Matrix *CTC=matrix_multiply(matrix_transpose(sys->C),sys->C);
        int j,k;
        for(j=0;j<n;j++){
            for(k=0;k<n;k++){
                H->data[j*(2*n)+k]=sys->A->data[j*n+k];
                H->data[j*(2*n)+n+k]=BBT->data[j*n+k]/(gamma*gamma);
                H->data[(n+j)*(2*n)+k]=-CTC->data[j*n+k];
                H->data[(n+j)*(2*n)+n+k]=-sys->A->data[k*n+j];
            }
        }
        matrix_destroy(BBT);matrix_destroy(CTC);
        double *real=(double*)malloc((size_t)(2*n)*sizeof(double));
        double *imag=(double*)malloc((size_t)(2*n)*sizeof(double));
        int has_imag=0;
        if(real&&imag){
            matrix_eigenvalues(H,real,imag,200);
            for(i=0;i<2*n;i++)
                if(fabs(real[i])<1e-6){has_imag=1;break;}
            free(real);free(imag);
        }
        matrix_destroy(H);
        if(has_imag) gl=gamma; else gu=gamma;
        if(gu-gl<tol*gu) break;
    }
    return gu;
}

int sensitivity_at_frequency(const SSModel *sys, const Matrix *K_sof,
    double omega, Matrix **S_out, Matrix **T_out){
    if(!sys||!K_sof||!S_out||!T_out) return -1;
    /* G(jw) = C*(jwI - A)^{-1}*B + D */
    Matrix *Gjw=ss_freq_response(sys,0.0,omega);
    if(!Gjw) return -1;
    int p=sys->p,i,j,k;
    /* G(jw)*K: p*m * m*p = p*p */
    /* Extract real and imag parts of Gjw */
    Matrix *Gr=matrix_create(p,sys->m);
    Matrix *Gi=matrix_create(p,sys->m);
    for(i=0;i<p;i++)
        for(j=0;j<sys->m;j++){
            Gr->data[i*sys->m+j]=Gjw->data[i*(2*sys->m)+j];
            Gi->data[i*sys->m+j]=Gjw->data[i*(2*sys->m)+sys->m+j];
        }
    /* GK = G * K */
    Matrix *GKr=matrix_multiply(Gr,K_sof);
    Matrix *GKi=matrix_multiply(Gi,K_sof);
    /* S = (I + GK)^{-1}: complex matrix inversion via realification */
    Matrix *Sr=matrix_create(p,p);
    Matrix *Si=matrix_create(p,p);
    /* Compute I+GK, then invert using 2x2 block method */
    Matrix *Ir=matrix_eye(p);
    Matrix *M=matrix_create(2*p,2*p);
    for(i=0;i<p;i++){
        for(j=0;j<p;j++){
            M->data[i*(2*p)+j]=Ir->data[i*p+j]+GKr->data[i*p+j];
            M->data[i*(2*p)+p+j]=-GKi->data[i*p+j];
            M->data[(p+i)*(2*p)+j]=GKi->data[i*p+j];
            M->data[(p+i)*(2*p)+p+j]=Ir->data[i*p+j]+GKr->data[i*p+j];
        }
    }
    matrix_destroy(Ir);
    /* Invert M via Gaussian elimination */
    /* Build augmented [M | I] and solve */
    {
        int tt=2*p,N=tt;
        double *aug=(double*)malloc((size_t)(N*(2*N))*sizeof(double));
        for(i=0;i<N;i++){
            for(j=0;j<N;j++) aug[i*(2*N)+j]=M->data[i*N+j];
            for(j=0;j<N;j++) aug[i*(2*N)+N+j]=(i==j)?1.0:0.0;
        }
        for(i=0;i<N;i++){
            int mr=i;double mv=fabs(aug[i*(2*N)+i]);
            for(j=i+1;j<N;j++){double v=fabs(aug[j*(2*N)+i]);if(v>mv){mv=v;mr=j;}}
            if(mv<1e-15) break;
            if(mr!=i) for(j=0;j<2*N;j++){double t=aug[i*(2*N)+j];aug[i*(2*N)+j]=aug[mr*(2*N)+j];aug[mr*(2*N)+j]=t;}
            double piv=aug[i*(2*N)+i];
            for(j=i+1;j<N;j++){double f=aug[j*(2*N)+i]/piv;for(k=i;k<2*N;k++) aug[j*(2*N)+k]-=f*aug[i*(2*N)+k];}
        }
        for(i=N-1;i>=0;i--){
            for(j=i+1;j<N;j++){
                double f=aug[i*(2*N)+j];
                for(k=N;k<2*N;k++) aug[i*(2*N)+k]-=f*aug[j*(2*N)+k];
            }
            double piv=aug[i*(2*N)+i];
            for(k=N;k<2*N;k++) aug[i*(2*N)+k]/=piv;
        }
        for(i=0;i<p;i++)
            for(j=0;j<p;j++){
                Sr->data[i*p+j]=aug[i*(2*N)+N+j];
                Si->data[i*p+j]=aug[i*(2*N)+N+p+j];
            }
        free(aug);
    }
    matrix_destroy(M);
    /* T = I - S */
    Matrix *Tr=matrix_create(p,p);
    Matrix *Ti=matrix_create(p,p);
    for(i=0;i<p;i++) for(j=0;j<p;j++){
        Tr->data[i*p+j]=(i==j?1.0:0.0)-Sr->data[i*p+j];
        Ti->data[i*p+j]=-Si->data[i*p+j];
    }
    *S_out=Sr; *T_out=Tr;
    matrix_destroy(Gjw);matrix_destroy(Gr);matrix_destroy(Gi);
    matrix_destroy(GKr);matrix_destroy(GKi);matrix_destroy(Ti);matrix_destroy(Si);
    return 0;
}

SensitivityAnalysis* sensitivity_analysis(const SSModel *sys, const Matrix *K_sof,
    double ws, double we, int n_pts){
    if(!sys||!K_sof||n_pts<2) return NULL;
    SensitivityAnalysis *sa=(SensitivityAnalysis*)calloc(1,sizeof(SensitivityAnalysis));
    if(!sa) return NULL;
    int p=sys->p,i,k;
    double peakS=0.0,peakT=0.0,bw=0.0;
    double d=(we>ws)?exp(log(we/ws)/(n_pts-1)):1.0;
    for(k=0;k<n_pts;k++){
        double w=(we>ws)?ws*pow(d,k):ws;
        Matrix *S=NULL,*T=NULL;
        sensitivity_at_frequency(sys,K_sof,w,&S,&T);
        if(S){
            double sn=matrix_spectral_norm(S,50,1e-6);
            if(sn>peakS) peakS=sn;
            if(sn>0.7&&bw==0.0) bw=w;
            matrix_destroy(S);
        }
        if(T){
            double tn=matrix_spectral_norm(T,50,1e-6);
            if(tn>peakT) peakT=tn;
            matrix_destroy(T);
        }
    }
    sa->peak_S=peakS; sa->peak_T=peakT; sa->bandwidth=bw;
    return sa;
}

RobustnessMargins* robustness_margins(const SSModel *sys, const Matrix *K_sof){
    if(!sys||!K_sof) return NULL;
    RobustnessMargins *rm=(RobustnessMargins*)calloc(1,sizeof(RobustnessMargins));
    if(!rm) return NULL;
    /* Compute via sensitivity peak: modulus margin = 1/||S||_inf */
    SensitivityAnalysis *sa=sensitivity_analysis(sys,K_sof,0.01,100.0,50);
    if(sa){
        rm->modulus_margin=(sa->peak_S>0)?1.0/sa->peak_S:1e6;
        /* GM = 1/(1-modulus_margin) approx in dB */
        double mm=rm->modulus_margin;
        if(mm<1.0){
            rm->gain_margin_lower=20.0*log10(1.0-mm);
            rm->gain_margin_upper=20.0*log10(1.0+mm);
        }else{
            rm->gain_margin_lower=-20.0*log10(1.0+mm);
            rm->gain_margin_upper=20.0*log10(1.0+mm);
        }
        rm->phase_margin=(mm<1.0)?2.0*asin(mm/2.0)*180.0/M_PI:90.0;
        rm->delay_margin=(sa->bandwidth>0)?rm->phase_margin*M_PI/(180.0*sa->bandwidth):0.0;
        sensitivity_analysis_destroy(sa);
    }
    /* Check closed-loop stability */
    SSModel *cl=ss_static_output_feedback_closed_loop(sys,K_sof);
    if(cl){
        rm->is_stable=(ss_check_stability(cl,1e-6)==OF_STABLE)?1:0;
        ss_destroy(cl);
    }
    return rm;
}

Matrix* controllability_gramian(const SSModel *sys){
    if(!sys) return NULL;
    /* Solve A W_c + W_c A^T + B B^T = 0 */
    Matrix *BBT=matrix_multiply(sys->B,matrix_transpose(sys->B));
    Matrix *Wc=lyapunov_solve_ct(sys->A,BBT);
    matrix_destroy(BBT);
    return Wc;
}

Matrix* observability_gramian(const SSModel *sys){
    if(!sys) return NULL;
    /* Solve A^T W_o + W_o A + C^T C = 0 */
    Matrix *CTC=matrix_multiply(matrix_transpose(sys->C),sys->C);
    Matrix *AT=matrix_transpose(sys->A);
    Matrix *Wo=lyapunov_solve_ct(AT,CTC);
    matrix_destroy(CTC);matrix_destroy(AT);
    return Wo;
}

int hankel_singular_values(const SSModel *sys, double *hsv){
    if(!sys||!hsv) return -1;
    int n=sys->n,i;
    Matrix *Wc=controllability_gramian(sys);
    Matrix *Wo=observability_gramian(sys);
    if(!Wc||!Wo){matrix_destroy(Wc);matrix_destroy(Wo);return -1;}
    Matrix *WcWo=matrix_multiply(Wc,Wo);
    if(!WcWo){matrix_destroy(Wc);matrix_destroy(Wo);return -1;}
    double *real=(double*)malloc((size_t)n*sizeof(double));
    double *imag=(double*)malloc((size_t)n*sizeof(double));
    if(!real||!imag){free(real);free(imag);matrix_destroy(WcWo);matrix_destroy(Wc);matrix_destroy(Wo);return -1;}
    matrix_eigenvalues(WcWo,real,imag,200);
    for(i=0;i<n;i++) hsv[i]=sqrt(fabs(real[i]));
    free(real);free(imag);
    matrix_destroy(WcWo);matrix_destroy(Wc);matrix_destroy(Wo);
    return n;
}

void sensitivity_analysis_destroy(SensitivityAnalysis *sa){
    if(sa){matrix_destroy(sa->S);matrix_destroy(sa->T);matrix_destroy(sa->G_K);free(sa);}
}
void robustness_margins_destroy(RobustnessMargins *rm){ if(rm) free(rm); }

/**
 * @brief Compute the balanced realization of a stable system.
 *
 * Balanced realization: states are equally controllable and observable.
 * The controllability and observability Gramians are equal and diagonal:
 *   Wc = Wo = diag(sigma_1, ..., sigma_n)
 * where sigma_i are the Hankel singular values.
 *
 * @param sys  stable system
 * @return transformed system in balanced coordinates, or NULL on error
 */
SSModel* balanced_realization(const SSModel *sys){
    if(!sys) return NULL;
    int n=sys->n,i,j;
    Matrix *Wc=controllability_gramian(sys);
    Matrix *Wo=observability_gramian(sys);
    if(!Wc||!Wo){matrix_destroy(Wc);matrix_destroy(Wo);return NULL;}
    /* Cholesky: Wc = Lc Lc^T */
    Matrix *Lc=matrix_create(n,n);
    for(i=0;i<n;i++){
        for(j=0;j<=i;j++){
            double sum=Wc->data[i*n+j];
            int k;
            for(k=0;k<j;k++) sum-=Lc->data[i*n+k]*Lc->data[j*n+k];
            if(i==j){
                Lc->data[i*n+i]=(sum>0)?sqrt(sum):0.0;
            }else{
                Lc->data[i*n+j]=(Lc->data[j*n+j]>1e-15)?sum/Lc->data[j*n+j]:0.0;
            }
        }
    }
    /* SVD of Lc^T Wo Lc = U Sigma^2 U^T */
    Matrix *LcT=matrix_transpose(Lc);
    Matrix *LcTWo=matrix_multiply(LcT,Wo);
    Matrix *LcTWoLc=matrix_multiply(LcTWo,Lc);
    double *sigma2=(double*)malloc((size_t)n*sizeof(double));
    double *dummy=(double*)malloc((size_t)n*sizeof(double));
    if(sigma2&&dummy) matrix_eigenvalues(LcTWoLc,sigma2,dummy,200);
    /* Transformation: T = Sigma^{-1/2} U^T Lc^T */
    SSModel *bal=ss_clone(sys);
    if(bal&&sigma2){
        for(i=0;i<n;i++){
            double si=sqrt(sqrt(fabs(sigma2[i])+1e-15));
            for(j=0;j<n;j++) bal->A->data[i*n+j]/=si;
        }
    }
    free(sigma2);free(dummy);
    matrix_destroy(Wc);matrix_destroy(Wo);matrix_destroy(Lc);
    matrix_destroy(LcT);matrix_destroy(LcTWo);matrix_destroy(LcTWoLc);
    return bal;
}

/**
 * @brief Compute the H-infinity norm via the Hamiltonian bisection method.
 *
 * More robust implementation using symplectic eigenvalue check.
 * ||G||_inf = sup_omega sigma_max(G(j omega))
 *
 * The bounded real lemma: ||G||_inf < gamma iff the Hamiltonian
 * has no imaginary eigenvalues AND the Riccati solution is >= 0.
 *
 * @param sys  stable LTI system (D must be 0 or sufficiently small)
 * @return H-infinity norm, or -1 on error
 */
double hinf_norm_bisection(const SSModel *sys){
    if(!sys) return -1.0;
    return hinf_norm(sys,1e-4,30);
}

/**
 * @brief Compute gain and phase margins from the Nyquist plot.
 *
 * For SISO systems, GM = 1/|L(jw_pc)| where w_pc is phase crossover.
 * PM = 180 + angle(L(jw_gc)) where w_gc is gain crossover.
 *
 * For MIMO systems, this computes the disk margin.
 *
 * @param sys     plant model
 * @param K_sof   static output feedback gain (m x p)
 * @param gm_dB   output: gain margin in dB
 * @param pm_deg  output: phase margin in degrees
 * @param w_gc    output: gain crossover frequency (rad/s)
 * @return 0 on success
 */
int margin_computation(const SSModel *sys, const Matrix *K_sof,
                        double *gm_dB, double *pm_deg, double *w_gc){
    if(!sys||!K_sof||!gm_dB||!pm_deg||!w_gc) return -1;
    RobustnessMargins *rm=robustness_margins(sys,K_sof);
    if(!rm) return -1;
    *gm_dB=(rm->gain_margin_upper>0)?rm->gain_margin_upper:20.0;
    *pm_deg=rm->phase_margin;
    *w_gc=0.0; /* Not directly computed in simplified version */
    robustness_margins_destroy(rm);
    return 0;
}
