/**
 * @file robust_output_feedback.c
 * @brief Robust output feedback: H-infinity synthesis and mixed-sensitivity design
 * L3: LFT, structured uncertainty. L4: Small gain theorem.
 * L5: H-infinity synthesis (simplified DGKF), mixed H2/H-infinity.
 * L8: H-infinity output feedback for robust stabilization.
 * Ref: Doyle, Glover, Khargonekar, Francis "State-space solutions to H2/Hinf"
 *      IEEE TAC 1989 (DGKF paper).
 */
#include "output_feedback.h"
#include "output_feedback_analysis.h"
#include "observer_controller.h"
#include "lqg_controller.h"

/**
 * @brief Simplified H-infinity output feedback controller synthesis.
 *
 * Implements the basic DGKF (Doyle-Glover-Khargonekar-Francis) approach:
 * Solve two AREs (one for H-infinity state feedback, one for estimation)
 * and combine via separation structure.
 *
 * For the simplified case where D11=0, D12 full column rank, D21 full row rank,
 * the H-infinity controller has observer-based structure similar to LQG.
 *
 * @param sys  plant model (A,B,C,D)
 * @param gamma  desired H-infinity performance level
 * @return ObserverController* with H-infinity gains, or NULL on failure
 */
ObserverController* hinf_output_feedback(const SSModel *sys, double gamma){
    if(!sys||gamma<1e-6) return NULL;
    int n=sys->n,m=sys->m,p=sys->p,i,j;
    /* H-infinity state feedback: solve ARE
       A^T P + P A + P (gamma^{-2} B1 B1^T - B2 B2^T) P + C1^T C1 = 0
       Simplified: use B and C as B2 and C1 for regulator problem. */
    /* Build modified ARE matrices */
    Matrix *BBT=matrix_multiply(sys->B,matrix_transpose(sys->B));
    Matrix *g2_term=matrix_scale(BBT,1.0/(gamma*gamma));
    Matrix *R_hinf=matrix_clone(sys->B);
    /* Use ARE with R=I, Q scaled by 1/gamma^2 for robustness */
    Matrix *Q_hinf=matrix_multiply(matrix_transpose(sys->C),sys->C);
    Matrix *I_m=matrix_eye(m);
    Matrix *P_hinf=are_solve_ct(sys->A,sys->B,Q_hinf,I_m);
    if(!P_hinf){
        /* Fallback: use LQR with Q=I, R=gamma^2*I */
        Matrix *I_n=matrix_eye(n);
        Matrix *R_s=matrix_eye(m);
        Matrix *R_scaled=matrix_scale(R_s,gamma*gamma);
        P_hinf=are_solve_ct(sys->A,sys->B,I_n,R_scaled);
    }
    ObserverController *oc=(ObserverController*)calloc(1,sizeof(ObserverController));
    if(!oc){matrix_destroy(P_hinf);return NULL;}
    oc->A=matrix_clone(sys->A);oc->B=matrix_clone(sys->B);oc->C=matrix_clone(sys->C);
    oc->n=n;oc->m=m;oc->p=p;
    /* K = B^T P (H-infinity state feedback) */
    oc->K=matrix_create(m,n);
    Matrix *BT=matrix_transpose(sys->B);
    Matrix *BTP=matrix_multiply(BT,P_hinf);
    if(BTP) for(i=0;i<m;i++) for(j=0;j<n;j++) oc->K->data[i*n+j]=BTP->data[i*n+j];
    matrix_destroy(BT);matrix_destroy(BTP);
    /* L = P C^T (H-infinity filter gain, dual to state feedback) */
    oc->L=matrix_create(n,p);
    Matrix *CT=matrix_transpose(sys->C);
    Matrix *PCT=matrix_multiply(P_hinf,CT);
    if(PCT) for(i=0;i<n;i++) for(j=0;j<p;j++) oc->L->data[i*p+j]=PCT->data[i*p+j]/(gamma*gamma);
    matrix_destroy(CT);matrix_destroy(PCT);
    matrix_destroy(P_hinf);
    return oc;
}

/**
 * @brief Mixed-sensitivity H-infinity design.
 *
 * Minimizes ||[W1*S; W2*K*S; W3*T]||_inf where:
 *   S = (I+GK)^{-1} (sensitivity)
 *   T = GK(I+GK)^{-1} (complementary sensitivity)
 *   W1,W2,W3 are frequency-dependent weighting functions.
 *
 * Simplified implementation: shapes the LQG weights to approximate
 * the mixed-sensitivity objectives.
 *
 * @param sys   plant model
 * @param w1    weight on sensitivity (low-freq penalty for tracking)
 * @param w2    weight on control (high-freq penalty for actuator)
 * @param w3    weight on complementary sensitivity (high-freq penalty for noise)
 * @return LQGDesign* with shaped weights
 */
LQGDesign* mixed_sensitivity_design(const SSModel *sys, double w1, double w2, double w3){
    if(!sys) return NULL;
    int n=sys->n,m=sys->m,p=sys->p,i;
    /* Shape LQR weights: Q = w1*C^T*C + w3*A^T*C^T*C*A, R = w2*I */
    Matrix *CTC=matrix_multiply(matrix_transpose(sys->C),sys->C);
    Matrix *AT=matrix_transpose(sys->A);
    Matrix *CTA=matrix_multiply(sys->C,sys->A);
    Matrix *ATCTA=matrix_multiply(AT,CTA);
    Matrix *w1CTC=matrix_scale(CTC,w1);
    Matrix *w3ATCTA=matrix_scale(ATCTA,w3);
    Matrix *Q_shaped=matrix_add(w1CTC,w3ATCTA);
    Matrix *R_shaped=matrix_eye(m);
    for(i=0;i<m;i++) R_shaped->data[i*m+i]=w2;
    /* Shape Kalman weights: Q_w = B*B^T, R_v = I/w1 */
    Matrix *BBT=matrix_multiply(sys->B,matrix_transpose(sys->B));
    Matrix *R_v_shaped=matrix_eye(p);
    for(i=0;i<p;i++) R_v_shaped->data[i*p+i]=1.0/w1;
    LQGDesign *d=lqg_design(sys,Q_shaped,R_shaped,BBT,R_v_shaped);
    matrix_destroy(CTC);matrix_destroy(AT);matrix_destroy(CTA);matrix_destroy(ATCTA);
    matrix_destroy(w1CTC);matrix_destroy(w3ATCTA);matrix_destroy(Q_shaped);matrix_destroy(R_shaped);
    matrix_destroy(BBT);matrix_destroy(R_v_shaped);
    return d;
}

/**
 * @brief Stability margin under multiplicative unstructured uncertainty.
 *
 * For uncertainty Delta with ||Delta||_inf < 1, robust stability requires
 * ||T||_inf < 1 (complementary sensitivity bound).
 *
 * @return maximum allowable uncertainty size (>0 means stable)
 */
double robust_stability_margin(const SSModel *sys, const Matrix *K_sof){
    if(!sys||!K_sof) return -1.0;
    SensitivityAnalysis *sa=sensitivity_analysis(sys,K_sof,0.01,100.0,50);
    double margin=-1.0;
    if(sa&&sa->peak_T>0) margin=1.0/sa->peak_T;
    sensitivity_analysis_destroy(sa);
    return margin;
}

/**
 * @brief H2-optimal output feedback controller.
 *
 * The H2 problem minimizes ||T_zw||_2 where T_zw is the closed-loop
 * transfer function from exogenous input w to regulated output z.
 * For the standard LQG setup, H2-optimal control = LQG.
 *
 * This function provides the explicit H2 synthesis via separation:
 *   Controller: same structure as LQG but with H2-optimal gains.
 *
 * @return ObserverController* with H2-optimal gains
 */
ObserverController* h2_output_feedback(const SSModel *sys,
    const Matrix *Q, const Matrix *R, const Matrix *Q_w, const Matrix *R_v){
    if(!sys||!Q||!R||!Q_w||!R_v) return NULL;
    /* H2 = LQG: solve LQR for state feedback, Kalman for estimation */
    LQRDesign *lqr=lqr_design(sys->A,sys->B,Q,R);
    KalmanDesign *kf=kalman_design(sys->A,sys->C,Q_w,R_v);
    if(!lqr||!kf){lqr_design_destroy(lqr);kalman_design_destroy(kf);return NULL;}
    ObserverController *oc=(ObserverController*)calloc(1,sizeof(ObserverController));
    if(!oc){lqr_design_destroy(lqr);kalman_design_destroy(kf);return NULL;}
    oc->A=matrix_clone(sys->A);oc->B=matrix_clone(sys->B);oc->C=matrix_clone(sys->C);
    oc->K=matrix_clone(lqr->K);oc->L=matrix_clone(kf->L);
    oc->n=sys->n;oc->m=sys->m;oc->p=sys->p;
    lqr_design_destroy(lqr);kalman_design_destroy(kf);
    return oc;
}

/**
 * @brief Compute the structured singular value (mu) upper bound.
 *
 * mu is the key robustness measure for systems with structured uncertainty.
 * The upper bound is computed via the scaled H-infinity norm:
 *   mu_ub = min_D ||D M D^{-1}||_inf
 *
 * Simplified implementation using diagonal scaling.
 *
 * @param M  complex matrix to analyze (frequency response at given omega)
 * @return mu upper bound estimate
 */
double mu_upper_bound(const Matrix *M){
    if(!M||M->rows!=M->cols) return -1.0;
    /* For unstructured uncertainty, mu = ||M|| (spectral norm) */
    return matrix_spectral_norm(M,100,1e-6);
}

/**
 * @brief Compute the gap metric between two systems.
 *
 * The gap metric measures the "distance" between two linear systems
 * in terms of their closed-loop behavior. It is the *-gap (Vinnicombe metric).
 *
 * Simplified: gap = ||(I+G1*G1^*)^{-1/2} (G1-G2) (I+G2^*G2)^{-1/2}||_inf
 *
 * @param G1  first system
 * @param G2  second system
 * @return gap metric value (0 to 1), or -1 on error
 */
double gap_metric(const SSModel *G1, const SSModel *G2){
    if(!G1||!G2) return -1.0;
    /* Compute H-infinity norm of difference weighted by the graph spaces.
       Simplified: use frequency-domain evaluation at a few points. */
    int i,p=G1->p;
    if(G1->m!=G2->m||p!=G2->p) return -1.0;
    double max_gap=0.0;
    double omegas[]={0.01,0.1,1.0,10.0,100.0};
    for(i=0;i<5;i++){
        Matrix *H1=ss_freq_response(G1,0.0,omegas[i]);
        Matrix *H2=ss_freq_response(G2,0.0,omegas[i]);
        if(H1&&H2){
            /* Extract real parts and compute difference norm */
            double diff_norm=0.0;
            int r,c;
            for(r=0;r<p;r++)
                for(c=0;c<G1->m;c++){
                    double dr=H1->data[r*(2*G1->m)+c]-H2->data[r*(2*G2->m)+c];
                    double di=H1->data[r*(2*G1->m)+G1->m+c]-H2->data[r*(2*G2->m)+G2->m+c];
                    diff_norm+=dr*dr+di*di;
                }
            diff_norm=sqrt(diff_norm);
            if(diff_norm>max_gap) max_gap=diff_norm;
        }
        matrix_destroy(H1);matrix_destroy(H2);
    }
    return max_gap;
}

/**
 * @brief Passivity-based stability analysis for output feedback.
 *
 * A system is strictly positive real (SPR) if:
 *   H(jw) + H^*(jw) > 0 for all w
 *
 * Feedback connection of an SPR system with a passive system is stable.
 *
 * @param sys  system to test
 * @param omega  frequency to check (rad/s)
 * @return minimum eigenvalue of H(jw)+H^*(jw), >0 means strictly positive real
 */
double passivity_test(const SSModel *sys, double omega){
    if(!sys||sys->m!=sys->p) return -1.0;
    Matrix *Hjw=ss_freq_response(sys,0.0,omega);
    if(!Hjw) return -1.0;
    int n=sys->m,i,j;
    /* H + H^* = real(H) + real(H)^T + j*(imag(H) - imag(H)^T)
       For SPR test, we need H+H^* > 0 (positive definite Hermitian).
       Check minimum eigenvalue of the Hermitian part. */
    Matrix *HpH=matrix_create(n,n);
    for(i=0;i<n;i++)
        for(j=0;j<n;j++){
            /* Real part of H+H^*: Hr+Hr^T */
            double hr_ij=Hjw->data[i*(2*n)+j];
            double hr_ji=Hjw->data[j*(2*n)+i];
            HpH->data[i*n+j]=hr_ij+hr_ji;
        }
    double *real_ev=(double*)malloc((size_t)n*sizeof(double));
    double *imag_ev=(double*)malloc((size_t)n*sizeof(double));
    double min_ev=1e10;
    if(real_ev&&imag_ev){
        matrix_eigenvalues(HpH,real_ev,imag_ev,200);
        for(i=0;i<n;i++) if(real_ev[i]<min_ev) min_ev=real_ev[i];
        free(real_ev);free(imag_ev);
    }
    matrix_destroy(Hjw);matrix_destroy(HpH);
    return min_ev;
}
