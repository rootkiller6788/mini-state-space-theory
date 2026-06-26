/**
 * @file output_feedback.c
 * @brief Core: Matrix ops, SSModel, Lyapunov/ARE solvers
 * L1: Matrix, Vector, SSModel. L2: Stability, controllability/observability.
 * L3: Matrix algebra, QR eigenvalues. L4: Lyapunov thm. L5: Solvers.
 * Ref: Golub & Van Loan, Laub "Schur method for ARE" 1979.
 */
#include "output_feedback.h"

/* ===== Matrix Create/Destroy ===== */
Matrix* matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    Matrix *m = (Matrix*)malloc(sizeof(Matrix));
    if (!m) return NULL;
    m->data = (double*)calloc((size_t)(rows*cols), sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->rows = rows; m->cols = cols; return m;
}
Matrix* matrix_create_from_array(int rows, int cols, const double *data) {
    Matrix *m = matrix_create(rows, cols);
    if (!m) return NULL;
    memcpy(m->data, data, (size_t)(rows*cols)*sizeof(double)); return m;
}
Matrix* matrix_eye(int n) {
    Matrix *m = matrix_create(n, n); if (!m) return NULL;
    int i; for (i=0;i<n;i++) m->data[i*n+i]=1.0; return m;
}
Matrix* matrix_clone(const Matrix *m) {
    if (!m) return NULL;
    return matrix_create_from_array(m->rows, m->cols, m->data);
}
void matrix_destroy(Matrix *m) { if (m) { free(m->data); free(m); } }
double matrix_get(const Matrix *m, int i, int j) {
    if (!m||i<0||i>=m->rows||j<0||j>=m->cols) return 0.0;
    return m->data[i*m->cols+j];
}
void matrix_set(Matrix *m, int i, int j, double val) {
    if (!m||i<0||i>=m->rows||j<0||j>=m->cols) return;
    m->data[i*m->cols+j]=val;
}

/* ===== Matrix Arithmetic ===== */
Matrix* matrix_add(const Matrix *a, const Matrix *b) {
    if (!a||!b||a->rows!=b->rows||a->cols!=b->cols) return NULL;
    Matrix *c = matrix_create(a->rows, a->cols); if (!c) return NULL;
    int i, n=a->rows*a->cols;
    for(i=0;i<n;i++) c->data[i]=a->data[i]+b->data[i]; return c;
}
Matrix* matrix_subtract(const Matrix *a, const Matrix *b) {
    if (!a||!b||a->rows!=b->rows||a->cols!=b->cols) return NULL;
    Matrix *c = matrix_create(a->rows, a->cols); if (!c) return NULL;
    int i, n=a->rows*a->cols;
    for(i=0;i<n;i++) c->data[i]=a->data[i]-b->data[i]; return c;
}
Matrix* matrix_multiply(const Matrix *a, const Matrix *b) {
    if (!a||!b||a->cols!=b->rows) return NULL;
    Matrix *c = matrix_create(a->rows, b->cols); if (!c) return NULL;
    int i,j,k;
    for(i=0;i<a->rows;i++)
        for(k=0;k<a->cols;k++) {
            double aik=a->data[i*a->cols+k];
            if(fabs(aik)<1e-30) continue;
            for(j=0;j<b->cols;j++) c->data[i*c->cols+j]+=aik*b->data[k*b->cols+j];
        }
    return c;
}
Matrix* matrix_scale(const Matrix *a, double alpha) {
    if (!a) return NULL;
    Matrix *c=matrix_clone(a); if(!c) return NULL;
    int i,n=a->rows*a->cols;
    for(i=0;i<n;i++) c->data[i]*=alpha; return c;
}
Matrix* matrix_transpose(const Matrix *a) {
    if (!a) return NULL;
    Matrix *c=matrix_create(a->cols,a->rows); if(!c) return NULL;
    int i,j;
    for(i=0;i<a->rows;i++)
        for(j=0;j<a->cols;j++) c->data[j*c->cols+i]=a->data[i*a->cols+j];
    return c;
}
double matrix_trace(const Matrix *a) {
    if(!a||a->rows!=a->cols) return 0.0;
    double tr=0.0; int i;
    for(i=0;i<a->rows;i++) tr+=a->data[i*a->cols+i]; return tr;
}
double matrix_frobenius_norm(const Matrix *a) {
    if(!a) return 0.0; double sum=0.0; int i,n=a->rows*a->cols;
    for(i=0;i<n;i++) sum+=a->data[i]*a->data[i]; return sqrt(sum);
}
double matrix_spectral_norm(const Matrix *a, int max_iter, double tol) {
    if(!a) return 0.0;
    int n=a->cols,i,row,col,k,iter;
    double *v=(double*)calloc((size_t)n,sizeof(double));
    double *Av=(double*)calloc((size_t)a->rows,sizeof(double));
    double *Atv=(double*)calloc((size_t)n,sizeof(double));
    if(!v||!Av||!Atv){free(v);free(Av);free(Atv);return -1.0;}
    for(i=0;i<n;i++) v[i]=1.0;
    double sigma=0.0,sprev=0.0;
    for(iter=0;iter<max_iter;iter++){
        for(row=0;row<a->rows;row++){
            Av[row]=0.0;
            for(k=0;k<n;k++) Av[row]+=a->data[row*a->cols+k]*v[k];
        }
        for(col=0;col<n;col++){
            Atv[col]=0.0;
            for(k=0;k<a->rows;k++) Atv[col]+=a->data[k*a->cols+col]*Av[k];
        }
        double num=0.0,den=0.0;
        for(i=0;i<n;i++){num+=v[i]*Atv[i];den+=v[i]*v[i];}
        sigma=(den>1e-15)?sqrt(num/den):0.0;
        if(fabs(sigma-sprev)<tol*sigma) break;
        sprev=sigma;
        double nrm=0.0; for(i=0;i<n;i++) nrm+=Atv[i]*Atv[i];
        nrm=sqrt(nrm); if(nrm<1e-15) break;
        for(i=0;i<n;i++) v[i]=Atv[i]/nrm;
    }
    free(v);free(Av);free(Atv);return sigma;
}
void matrix_print(const Matrix *m, const char *name) {
    if(!m){printf("%s = NULL\n",name?name:"matrix");return;}
    printf("%s (%dx%d):\n",name?name:"matrix",m->rows,m->cols);
    int i,j;
    for(i=0;i<m->rows;i++){
        printf("  ");
        for(j=0;j<m->cols;j++) printf("%10.4f ",m->data[i*m->cols+j]);
        printf("\n");
    }
}

/* ===== Gaussian Elimination: Solve Ax=b ===== */
Vector* matrix_solve(const Matrix *A, const Vector *b) {
    if(!A||!b||A->rows!=A->cols||A->rows!=b->len) return NULL;
    int n=A->rows,i,j,col,k;
    double *aug=(double*)malloc((size_t)(n*(n+1))*sizeof(double));
    if(!aug) return NULL;
    for(i=0;i<n;i++){
        for(j=0;j<n;j++) aug[i*(n+1)+j]=A->data[i*A->cols+j];
        aug[i*(n+1)+n]=b->data[i];
    }
    for(col=0;col<n;col++){
        int max_row=col; double max_val=fabs(aug[col*(n+1)+col]);
        for(i=col+1;i<n;i++){
            double v=fabs(aug[i*(n+1)+col]);
            if(v>max_val){max_val=v;max_row=i;}
        }
        if(max_val<1e-15){free(aug);return NULL;}
        if(max_row!=col)
            for(j=col;j<=n;j++){
                double t=aug[col*(n+1)+j];
                aug[col*(n+1)+j]=aug[max_row*(n+1)+j];
                aug[max_row*(n+1)+j]=t;
            }
        double piv=aug[col*(n+1)+col];
        for(i=col+1;i<n;i++){
            double f=aug[i*(n+1)+col]/piv;
            for(k=col;k<=n;k++) aug[i*(n+1)+k]-=f*aug[col*(n+1)+k];
        }
    }
    Vector *x=vector_create(n); if(!x){free(aug);return NULL;}
    for(i=n-1;i>=0;i--){
        double s=aug[i*(n+1)+n];
        for(j=i+1;j<n;j++) s-=aug[i*(n+1)+j]*x->data[j];
        x->data[i]=s/aug[i*(n+1)+i];
    }
    free(aug); return x;
}

/* ===== QR Eigenvalue Algorithm (L5) ===== */
static void givens_rot(double a, double b, double *c, double *s){
    if(fabs(b)<1e-16){*c=1.0;*s=0.0;return;}
    if(fabs(b)>fabs(a)){double tau=-a/b;*s=1.0/sqrt(1.0+tau*tau);*c=*s*tau;}
    else{double tau=-b/a;*c=1.0/sqrt(1.0+tau*tau);*s=*c*tau;}
}
static void hessenberg_reduce(int n, double *H){
    int k,i,j;
    for(k=0;k<n-2;k++){
        double nx=0.0;
        for(i=k+1;i<n;i++) nx+=H[i*n+k]*H[i*n+k];
        if(nx<1e-30) continue;
        nx=sqrt(nx);
        double x1=H[(k+1)*n+k], alpha=(x1>0)?-nx:nx;
        double vs=(x1-alpha)*(x1-alpha);
        for(i=k+2;i<n;i++) vs+=H[i*n+k]*H[i*n+k];
        double beta=2.0/vs;
        for(j=k;j<n;j++){
            double vdot=(x1-alpha)*H[(k+1)*n+j];
            for(i=k+2;i<n;i++) vdot+=H[i*n+k]*H[i*n+j];
            double fac=beta*vdot;
            H[(k+1)*n+j]-=fac*(x1-alpha);
            for(i=k+2;i<n;i++) H[i*n+j]-=fac*H[i*n+k];
        }
        for(i=0;i<n;i++){
            double vdot=(x1-alpha)*H[i*n+(k+1)];
            for(j=k+2;j<n;j++) vdot+=H[j*n+k]*H[i*n+j];
            double fac=beta*vdot;
            H[i*n+(k+1)]-=fac*(x1-alpha);
            for(j=k+2;j<n;j++) H[i*n+j]-=fac*H[j*n+k];
        }
        H[(k+1)*n+k]=alpha;
        for(i=k+2;i<n;i++) H[i*n+k]=0.0;
    }
}
static void qr_iterate(int n, double *H, double *real, double *imag, int max_iter){
    int i,j,m=n,iter;
    for(i=0;i<n;i++){real[i]=0.0;imag[i]=0.0;}
    for(iter=0;iter<max_iter&&m>0;iter++){
        int l;
        for(l=m-1;l>=1;l--){
            double eps=1e-12*(fabs(H[(l-1)*n+(l-1)])+fabs(H[l*n+l]));
            if(fabs(H[l*n+(l-1)])<eps){
                if(l==m-1){real[m-1]=H[(m-1)*n+(m-1)];imag[m-1]=0.0;m--;}
                else{
                    double a=H[(m-2)*n+(m-2)],b=H[(m-2)*n+(m-1)];
                    double c2=H[(m-1)*n+(m-2)],d=H[(m-1)*n+(m-1)];
                    double tr=a+d,det=a*d-b*c2,disc=tr*tr-4.0*det;
                    if(disc>=0){double sq=sqrt(disc);real[m-2]=(tr+sq)/2.0;imag[m-2]=0.0;real[m-1]=(tr-sq)/2.0;imag[m-1]=0.0;}
                    else{real[m-2]=tr/2.0;imag[m-2]=sqrt(-disc)/2.0;real[m-1]=tr/2.0;imag[m-1]=-sqrt(-disc)/2.0;}
                    m-=2;
                }
                break;
            }
        }
        if(l<1&&m>0){
            double shift=H[(m-1)*n+(m-1)];
            for(i=0;i<m-1;i++){
                double c_g,s_g;
                givens_rot(H[i*n+i]-shift,H[(i+1)*n+i],&c_g,&s_g);
                for(j=i;j<n;j++){double t1=H[i*n+j],t2=H[(i+1)*n+j];H[i*n+j]=c_g*t1-s_g*t2;H[(i+1)*n+j]=s_g*t1+c_g*t2;}
                int lim=(i+2<n)?i+2:n;
                for(j=0;j<lim;j++){double t1=H[j*n+i],t2=H[j*n+(i+1)];H[j*n+i]=c_g*t1-s_g*t2;H[j*n+(i+1)]=s_g*t1+c_g*t2;}
            }
        }
    }
    for(i=0;i<m;i++){real[i]=H[i*n+i];imag[i]=0.0;}
}
int matrix_eigenvalues(const Matrix *A, double *real, double *imag, int max_iter){
    if(!A||A->rows!=A->cols||!real||!imag) return -1;
    int n=A->rows; if(n==0) return 0;
    if(n==1){real[0]=A->data[0];imag[0]=0.0;return 1;}
    double *H=(double*)malloc((size_t)(n*n)*sizeof(double));
    if(!H) return -1;
    memcpy(H,A->data,(size_t)(n*n)*sizeof(double));
    hessenberg_reduce(n,H); qr_iterate(n,H,real,imag,max_iter);
    free(H); return n;
}

/* ===== Vector Operations ===== */
Vector* vector_create(int len) {
    if(len<=0) return NULL;
    Vector *v=(Vector*)malloc(sizeof(Vector)); if(!v) return NULL;
    v->data=(double*)calloc((size_t)len,sizeof(double));
    if(!v->data){free(v);return NULL;}
    v->len=len; return v;
}
Vector* vector_create_from_array(int len, const double *data) {
    Vector *v=vector_create(len); if(!v) return NULL;
    memcpy(v->data,data,(size_t)len*sizeof(double)); return v;
}
void vector_destroy(Vector *v) { if(v){free(v->data);free(v);} }
Vector* vector_clone(const Vector *v) {
    if(!v) return NULL; return vector_create_from_array(v->len,v->data);
}
double vector_norm(const Vector *v) {
    if(!v) return 0.0; double sum=0.0; int i;
    for(i=0;i<v->len;i++) sum+=v->data[i]*v->data[i]; return sqrt(sum);
}
double vector_dot(const Vector *a, const Vector *b) {
    if(!a||!b||a->len!=b->len) return 0.0;
    double d=0.0; int i;
    for(i=0;i<a->len;i++) d+=a->data[i]*b->data[i]; return d;
}
void vector_print(const Vector *v, const char *name) {
    if(!v){printf("%s = NULL\n",name?name:"vector");return;}
    printf("%s (%d):\n",name?name:"vector",v->len);
    int i; for(i=0;i<v->len;i++) printf("  %10.4f\n",v->data[i]);
}

/* ===== SSModel (L1: Core State-Space) ===== */
SSModel* ss_create(int n, int m, int p) {
    SSModel *sys=(SSModel*)calloc(1,sizeof(SSModel)); if(!sys) return NULL;
    sys->A=matrix_create(n,n); sys->B=matrix_create(n,m);
    sys->C=matrix_create(p,n); sys->D=matrix_create(p,m);
    if(!sys->A||!sys->B||!sys->C||!sys->D){ss_destroy(sys);return NULL;}
    sys->n=n; sys->m=m; sys->p=p; return sys;
}
SSModel* ss_create_from_data(int n, int m, int p,
    const double *A_data, const double *B_data,
    const double *C_data, const double *D_data, int is_disc, double Ts){
    SSModel *sys=(SSModel*)calloc(1,sizeof(SSModel)); if(!sys) return NULL;
    sys->A=matrix_create_from_array(n,n,A_data);
    sys->B=matrix_create_from_array(n,m,B_data);
    sys->C=matrix_create_from_array(p,n,C_data);
    sys->D=D_data?matrix_create_from_array(p,m,D_data):matrix_create(p,m);
    if(!sys->A||!sys->B||!sys->C||!sys->D){ss_destroy(sys);return NULL;}
    sys->n=n;sys->m=m;sys->p=p;sys->is_discrete=is_disc;sys->Ts=Ts;return sys;
}
SSModel* ss_clone(const SSModel *sys){
    if(!sys) return NULL;
    SSModel *c=(SSModel*)calloc(1,sizeof(SSModel)); if(!c) return NULL;
    c->A=matrix_clone(sys->A);c->B=matrix_clone(sys->B);
    c->C=matrix_clone(sys->C);c->D=matrix_clone(sys->D);
    c->n=sys->n;c->m=sys->m;c->p=sys->p;
    c->is_discrete=sys->is_discrete;c->Ts=sys->Ts;return c;
}
void ss_destroy(SSModel *sys){
    if(sys){matrix_destroy(sys->A);matrix_destroy(sys->B);
    matrix_destroy(sys->C);matrix_destroy(sys->D);free(sys);}
}
void ss_print(const SSModel *sys, const char *name){
    if(!sys){printf("%s = NULL\n",name?name:"SSModel");return;}
    printf("%s: n=%d, m=%d, p=%d, %s\n",name?name:"SSModel",sys->n,sys->m,sys->p,
        sys->is_discrete?"discrete-time":"continuous-time");
    matrix_print(sys->A,"A");matrix_print(sys->B,"B");
    matrix_print(sys->C,"C");if(sys->D) matrix_print(sys->D,"D");
}
SSModel* ss_series(const SSModel *g1, const SSModel *g2){
    if(!g1||!g2||g1->m!=g2->p) return NULL;
    int n1=g1->n,n2=g2->n,n=n1+n2,i,j,k;
    SSModel *g=ss_create(n,g2->m,g1->p); if(!g) return NULL;
    for(i=0;i<n1;i++){
        for(j=0;j<n1;j++) g->A->data[i*n+j]=g1->A->data[i*n1+j];
        for(j=0;j<n2;j++){double s=0.0;for(k=0;k<g1->m;k++) s+=g1->B->data[i*g1->m+k]*g2->C->data[k*n2+j];g->A->data[i*n+n1+j]=s;}
    }
    for(i=0;i<n2;i++) for(j=0;j<n2;j++) g->A->data[(n1+i)*n+n1+j]=g2->A->data[i*n2+j];
    for(i=0;i<n1;i++) for(j=0;j<g2->m;j++){double s=0.0;for(k=0;k<g1->m;k++) s+=g1->B->data[i*g1->m+k]*g2->D->data[k*g2->m+j];g->B->data[i*g->m+j]=s;}
    for(i=0;i<n2;i++) for(j=0;j<g2->m;j++) g->B->data[(n1+i)*g->m+j]=g2->B->data[i*g2->m+j];
    for(i=0;i<g1->p;i++){
        for(j=0;j<n1;j++) g->C->data[i*n+j]=g1->C->data[i*n1+j];
        for(j=0;j<n2;j++){double s=0.0;for(k=0;k<g1->m;k++) s+=g1->D->data[i*g1->m+k]*g2->C->data[k*n2+j];g->C->data[i*n+n1+j]=s;}
    }
    for(i=0;i<g1->p;i++) for(j=0;j<g2->m;j++){double s=0.0;for(k=0;k<g1->m;k++) s+=g1->D->data[i*g1->m+k]*g2->D->data[k*g2->m+j];g->D->data[i*g->m+j]=s;}
    return g;
}
SSModel* ss_parallel(const SSModel *g1, const SSModel *g2){
    if(!g1||!g2||g1->m!=g2->m||g1->p!=g2->p) return NULL;
    int n=g1->n+g2->n,i,j;
    SSModel *g=ss_create(n,g1->m,g1->p); if(!g) return NULL;
    for(i=0;i<g1->n;i++) for(j=0;j<g1->n;j++) g->A->data[i*n+j]=g1->A->data[i*g1->n+j];
    for(i=0;i<g2->n;i++) for(j=0;j<g2->n;j++) g->A->data[(g1->n+i)*n+(g1->n+j)]=g2->A->data[i*g2->n+j];
    for(i=0;i<g1->n;i++) for(j=0;j<g1->m;j++) g->B->data[i*g->m+j]=g1->B->data[i*g1->m+j];
    for(i=0;i<g2->n;i++) for(j=0;j<g2->m;j++) g->B->data[(g1->n+i)*g->m+j]=g2->B->data[i*g2->m+j];
    for(i=0;i<g1->p;i++){
        for(j=0;j<g1->n;j++) g->C->data[i*n+j]=g1->C->data[i*g1->n+j];
        for(j=0;j<g2->n;j++) g->C->data[i*n+g1->n+j]=g2->C->data[i*g2->n+j];
    }
    for(i=0;i<g1->p;i++) for(j=0;j<g1->m;j++) g->D->data[i*g->m+j]=g1->D->data[i*g1->m+j]+g2->D->data[i*g2->m+j];
    return g;
}
SSModel* ss_feedback(const SSModel *G, const SSModel *H, int sign){
    if(!G||!H||G->m!=H->p||G->p!=H->m) return NULL;
    int n_G=G->n,n_H=H->n,n=n_G+n_H,i,j,k;
    double sgn=(double)sign;
    SSModel *cl=ss_create(n,G->m,G->p); if(!cl) return NULL;
    for(i=0;i<n_G;i++){
        for(j=0;j<n_G;j++) cl->A->data[i*n+j]=G->A->data[i*n_G+j];
        for(j=0;j<n_H;j++){double s=0.0;for(k=0;k<G->m;k++) s+=G->B->data[i*G->m+k]*H->C->data[k*n_H+j];cl->A->data[i*n+n_G+j]=-sgn*s;}
    }
    for(i=0;i<n_H;i++){
        for(j=0;j<n_G;j++){double s=0.0;for(k=0;k<H->m;k++) s+=H->B->data[i*H->m+k]*G->C->data[k*n_G+j];cl->A->data[(n_G+i)*n+j]=s;}
        for(j=0;j<n_H;j++) cl->A->data[(n_G+i)*n+n_H+j]=H->A->data[i*n_H+j];
    }
    for(i=0;i<n_G;i++) for(j=0;j<G->m;j++) cl->B->data[i*cl->m+j]=G->B->data[i*G->m+j];
    for(i=0;i<G->p;i++) for(j=0;j<n_G;j++) cl->C->data[i*n+j]=G->C->data[i*n_G+j];
    return cl;
}
Matrix* ss_freq_response(const SSModel *sys, double sigma, double omega){
    if(!sys) return NULL;
    int n=sys->n,i,j,k;
    Matrix *M=matrix_create(2*n,2*n); if(!M) return NULL;
    for(i=0;i<n;i++) for(j=0;j<n;j++){
        double a=sys->A->data[i*n+j];
        M->data[i*(2*n)+j]=(i==j?sigma:0.0)-a;
        M->data[i*(2*n)+n+j]=(i==j?-omega:0.0);
        M->data[(n+i)*(2*n)+j]=(i==j?omega:0.0);
        M->data[(n+i)*(2*n)+n+j]=(i==j?sigma:0.0)-a;
    }
    int tot=2*n,tt=tot+sys->m;
    double *aug=(double*)malloc((size_t)(tot*tt)*sizeof(double));
    if(!aug){matrix_destroy(M);return NULL;}
    for(i=0;i<tot;i++){
        for(j=0;j<tot;j++) aug[i*tt+j]=M->data[i*tot+j];
        for(j=0;j<sys->m;j++) aug[i*tt+tot+j]=(i<n)?sys->B->data[i*sys->m+j]:0.0;
    }
    for(i=0;i<tot;i++){
        int mr=i; double mv=fabs(aug[i*tt+i]);
        for(j=i+1;j<tot;j++){double v=fabs(aug[j*tt+i]);if(v>mv){mv=v;mr=j;}}
        if(mv<1e-15){free(aug);matrix_destroy(M);return NULL;}
        if(mr!=i) for(j=i;j<tt;j++){double t=aug[i*tt+j];aug[i*tt+j]=aug[mr*tt+j];aug[mr*tt+j]=t;}
        double piv=aug[i*tt+i];
        for(j=i+1;j<tot;j++){double f=aug[j*tt+i]/piv;for(k=i;k<tt;k++) aug[j*tt+k]-=f*aug[i*tt+k];}
    }
    double *X=(double*)calloc((size_t)(tot*sys->m),sizeof(double));
    if(!X){free(aug);matrix_destroy(M);return NULL;}
    for(j=0;j<sys->m;j++) for(i=tot-1;i>=0;i--){
        double s=aug[i*tt+tot+j];
        for(k=i+1;k<tot;k++) s-=aug[i*tt+k]*X[k*sys->m+j];
        X[i*sys->m+j]=s/aug[i*tt+i];
    }
    free(aug);matrix_destroy(M);
    Matrix *H=matrix_create(sys->p,2*sys->m);
    if(!H){free(X);return NULL;}
    for(i=0;i<sys->p;i++) for(j=0;j<sys->m;j++){
        double sr=0.0,si=0.0;
        for(k=0;k<n;k++){sr+=sys->C->data[i*n+k]*X[k*sys->m+j];si+=sys->C->data[i*n+k]*X[(n+k)*sys->m+j];}
        H->data[i*(2*sys->m)+j]=sr+sys->D->data[i*sys->m+j];
        H->data[i*(2*sys->m)+sys->m+j]=si;
    }
    free(X);return H;
}
int ss_step_response(const SSModel *sys, const double *t_span, int nt, double *y_out){
    if(!sys||!t_span||nt<2||!y_out) return -1;
    double *x=(double*)calloc((size_t)sys->n,sizeof(double)); if(!x) return -1;
    int step,i,j;
    for(step=0;step<nt;step++){
        for(i=0;i<sys->p;i++){double yi=0.0;for(j=0;j<sys->n;j++) yi+=sys->C->data[i*sys->n+j]*x[j];y_out[step*sys->p+i]=yi+sys->D->data[i*sys->m+0];}
        if(step<nt-1){
            double dt=t_span[step+1]-t_span[step];
            double *dx=(double*)calloc((size_t)sys->n,sizeof(double)); if(!dx){free(x);return -1;}
            for(i=0;i<sys->n;i++){for(j=0;j<sys->n;j++) dx[i]+=sys->A->data[i*sys->n+j]*x[j];for(j=0;j<sys->m;j++) dx[i]+=sys->B->data[i*sys->m+j];}
            for(i=0;i<sys->n;i++) x[i]+=dt*dx[i];
            free(dx);
        }
    }
    free(x);return 0;
}
int ss_initial_response(const SSModel *sys, const double *x0, const double *t_span, int nt, double *y_out){
    if(!sys||!x0||!t_span||nt<2||!y_out) return -1;
    double *x=(double*)malloc((size_t)sys->n*sizeof(double)); if(!x) return -1;
    memcpy(x,x0,(size_t)sys->n*sizeof(double));
    int step,i,j;
    for(step=0;step<nt;step++){
        for(i=0;i<sys->p;i++){double yi=0.0;for(j=0;j<sys->n;j++) yi+=sys->C->data[i*sys->n+j]*x[j];y_out[step*sys->p+i]=yi;}
        if(step<nt-1){
            double dt=t_span[step+1]-t_span[step];
            double *xn=(double*)calloc((size_t)sys->n,sizeof(double)); if(!xn){free(x);return -1;}
            for(i=0;i<sys->n;i++) for(j=0;j<sys->n;j++) xn[i]+=sys->A->data[i*sys->n+j]*x[j];
            for(i=0;i<sys->n;i++) x[i]+=dt*xn[i];
            free(xn);
        }
    }
    free(x);return 0;
}
SSModel* ss_static_output_feedback_closed_loop(const SSModel *sys, const Matrix *K){
    if(!sys||!K||K->rows!=sys->m||K->cols!=sys->p) return NULL;
    SSModel *cl=ss_clone(sys); if(!cl) return NULL;
    Matrix *BK=matrix_multiply(sys->B,K);
    Matrix *BKC=matrix_multiply(BK,sys->C);
    if(BK&&BKC){Matrix *A_cl=matrix_subtract(sys->A,BKC);if(A_cl){matrix_destroy(cl->A);cl->A=A_cl;}}
    matrix_destroy(BK);matrix_destroy(BKC);return cl;
}

/* ===== Lyapunov Solver (L5: Integral Method) ===== */
static Matrix* lyap_int_ct(const Matrix *A, const Matrix *Q){
    int n=A->rows,i,k,r,c;
    double T=100.0; int N=2000; double dt=T/N;
    Matrix *P=matrix_create(n,n); if(!P) return NULL;
    Matrix *eAdt=matrix_eye(n); Matrix *Ak=matrix_eye(n);
    double fac=1.0;
    for(k=1;k<=20;k++){
        fac*=k;
        Matrix *next=matrix_multiply(Ak,A);matrix_destroy(Ak);Ak=next;if(!Ak)break;
        double coeff=pow(dt,k)/fac;
        Matrix *term=matrix_scale(Ak,coeff);if(!term)break;
        Matrix *sum_m=matrix_add(eAdt,term);matrix_destroy(eAdt);eAdt=sum_m;matrix_destroy(term);
        if(matrix_frobenius_norm(Ak)*coeff<1e-15)break;
    }
    matrix_destroy(Ak);
    Matrix *eAt=matrix_eye(n),*eAtt=matrix_eye(n);
    for(i=0;i<N;i++){
        Matrix *t1=matrix_multiply(eAtt,Q);
        Matrix *ig=matrix_multiply(t1,eAt);
        if(t1&&ig){double w=(i==0||i==N-1)?0.5*dt:dt;for(r=0;r<n;r++)for(c=0;c<n;c++)P->data[r*n+c]+=w*ig->data[r*n+c];}
        matrix_destroy(t1);matrix_destroy(ig);
        Matrix *ne=matrix_multiply(eAdt,eAt);matrix_destroy(eAt);eAt=ne;
        Matrix *eT=matrix_transpose(eAdt);
        Matrix *neT=matrix_multiply(eT,eAtt);matrix_destroy(eT);matrix_destroy(eAtt);eAtt=neT;
        if(!eAt||!eAtt)break;
    }
    matrix_destroy(eAt);matrix_destroy(eAtt);matrix_destroy(eAdt);
    return P;
}
Matrix* lyapunov_solve_ct(const Matrix *A, const Matrix *Q){
    if(!A||!Q||A->rows!=A->cols||Q->rows!=Q->cols||A->rows!=Q->rows) return NULL;
    return lyap_int_ct(A,Q);
}
Matrix* lyapunov_solve_dt(const Matrix *A, const Matrix *Q){
    if(!A||!Q||A->rows!=A->cols||Q->rows!=Q->cols||A->rows!=Q->rows) return NULL;
    int n=A->rows,i,j,k;
    Matrix *P=matrix_create(n,n); if(!P) return NULL;
    Matrix *Ak=matrix_eye(n),*AkT=matrix_eye(n);
    for(k=0;k<500;k++){
        Matrix *t=matrix_multiply(AkT,Q),*tm=matrix_multiply(t,Ak);
        if(t&&tm) for(i=0;i<n;i++) for(j=0;j<n;j++) P->data[i*n+j]+=tm->data[i*n+j];
        matrix_destroy(t);matrix_destroy(tm);
        Matrix *na=matrix_multiply(A,Ak);matrix_destroy(Ak);Ak=na;
        Matrix *AT=matrix_transpose(A);
        Matrix *naT=matrix_multiply(AT,AkT);matrix_destroy(AT);matrix_destroy(AkT);AkT=naT;
        if(!Ak||!AkT) break;
        if(matrix_frobenius_norm(Ak)<1e-12) break;
    }
    matrix_destroy(Ak);matrix_destroy(AkT);return P;
}

/* ===== ARE Solver (L5: Kleinman Iteration) ===== */
Matrix* are_solve_ct(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R){
    if(!A||!B||!Q||!R) return NULL;
    int n=A->rows,m=B->cols,iter,i,j;
    if(A->cols!=n||B->rows!=n||Q->rows!=n||Q->cols!=n||R->rows!=m||R->cols!=m) return NULL;
    Matrix *P=matrix_clone(Q); if(!P) return NULL;
    for(iter=0;iter<50;iter++){
        Matrix *BT=matrix_transpose(B),*BTP=matrix_multiply(BT,P);
        Matrix *Kmat=matrix_create(m,n);
        if(!BTP||!Kmat){matrix_destroy(BT);matrix_destroy(BTP);matrix_destroy(Kmat);break;}
        for(i=0;i<m;i++) for(j=0;j<n;j++) Kmat->data[i*n+j]=BTP->data[i*n+j]/(R->data[i*R->cols+i]+1e-15);
        matrix_destroy(BT);matrix_destroy(BTP);
        Matrix *BK=matrix_multiply(B,Kmat),*A_cl=matrix_subtract(A,BK);matrix_destroy(BK);
        if(!A_cl){matrix_destroy(Kmat);break;}
        Matrix *KT=matrix_transpose(Kmat),*KT_R=matrix_multiply(KT,R),*KT_R_K=matrix_multiply(KT_R,Kmat);
        Matrix *Q_rhs=matrix_add(KT_R_K,Q);
        matrix_destroy(KT);matrix_destroy(KT_R);matrix_destroy(KT_R_K);
        if(!Q_rhs){matrix_destroy(Kmat);matrix_destroy(A_cl);break;}
        Matrix *P_new=lyapunov_solve_ct(A_cl,Q_rhs);
        if(!P_new){matrix_destroy(Kmat);matrix_destroy(A_cl);matrix_destroy(Q_rhs);break;}
        Matrix *diff=matrix_subtract(P_new,P);
        double err=diff?matrix_frobenius_norm(diff):1e10;
        matrix_destroy(diff);matrix_destroy(P);P=P_new;
        matrix_destroy(Kmat);matrix_destroy(A_cl);matrix_destroy(Q_rhs);
        if(err<1e-8) break;
    }
    return P;
}
Matrix* are_solve_dt(const Matrix *A, const Matrix *B, const Matrix *Q, const Matrix *R){
    if(!A||!B||!Q||!R) return NULL;
    int n=A->rows,m=B->cols,iter,i;
    if(A->cols!=n||B->rows!=n||Q->rows!=n||Q->cols!=n||R->rows!=m||R->cols!=m) return NULL;
    Matrix *P=matrix_clone(Q); if(!P) return NULL;
    for(iter=0;iter<50;iter++){
        Matrix *AT=matrix_transpose(A),*PkA=matrix_multiply(P,A),*ATPkA=matrix_multiply(AT,PkA);
        Matrix *PkB=matrix_multiply(P,B),*BT=matrix_transpose(B),*BTPkB=matrix_multiply(BT,PkB);
        Matrix *R_BTPB=matrix_add(R,BTPkB),*invT=matrix_create(m,m);
        for(i=0;i<m;i++) invT->data[i*m+i]=1.0/(R_BTPB->data[i*m+i]+1e-15);
        Matrix *PkB_inv=matrix_multiply(PkB,invT),*BTPkA=matrix_multiply(BT,PkA);
        Matrix *mid=matrix_multiply(PkB_inv,BTPkA),*ATPkAm=matrix_subtract(ATPkA,mid);
        Matrix *P_new=matrix_add(ATPkAm,Q);
        Matrix *diff=matrix_subtract(P_new,P);
        double err=diff?matrix_frobenius_norm(diff):1e10;
        matrix_destroy(P);P=P_new;
        matrix_destroy(AT);matrix_destroy(PkA);matrix_destroy(ATPkA);matrix_destroy(PkB);
        matrix_destroy(BT);matrix_destroy(BTPkB);matrix_destroy(R_BTPB);matrix_destroy(invT);
        matrix_destroy(PkB_inv);matrix_destroy(BTPkA);matrix_destroy(mid);matrix_destroy(ATPkAm);matrix_destroy(diff);
        if(err<1e-8) break;
    }
    return P;
}

/* ===== Stability Analysis (L2, L4) ===== */
of_stability_t ss_check_stability(const SSModel *sys, double margin){
    if(!sys) return OF_UNDEFINED;
    double *real=(double*)malloc((size_t)sys->n*sizeof(double));
    double *imag=(double*)malloc((size_t)sys->n*sizeof(double));
    if(!real||!imag){free(real);free(imag);return OF_UNDEFINED;}
    int n_ev=matrix_eigenvalues(sys->A,real,imag,200),i;
    int stable=1,marginal=0;
    for(i=0;i<n_ev;i++){
        if(sys->is_discrete){
            double mag=sqrt(real[i]*real[i]+imag[i]*imag[i]);
            if(mag>1.0+margin) stable=0;
            else if(mag>1.0-margin&&mag<=1.0+margin) marginal=1;
        }else{
            if(real[i]>margin) stable=0;
            else if(real[i]>-margin&&real[i]<=margin) marginal=1;
        }
    }
    free(real);free(imag);
    if(!stable) return OF_UNSTABLE;
    if(marginal) return OF_MARGINALLY_STABLE;
    return OF_STABLE;
}
int lyapunov_stability_test(const Matrix *A){
    if(!A||A->rows!=A->cols) return 0;
    int n=A->rows,i;
    Matrix *I=matrix_eye(n),*P=lyapunov_solve_ct(A,I);matrix_destroy(I);
    if(!P) return 0;
    double *real=(double*)malloc((size_t)n*sizeof(double));
    double *imag=(double*)malloc((size_t)n*sizeof(double));
    if(!real||!imag){matrix_destroy(P);free(real);free(imag);return 0;}
    matrix_eigenvalues(P,real,imag,200);
    int pd=1;
    for(i=0;i<n;i++) if(real[i]<=1e-10){pd=0;break;}
    free(real);free(imag);matrix_destroy(P);return pd;
}

/* ===== Controllability & Observability (L2) ===== */
Matrix* ss_controllability_matrix(const SSModel *sys){
    if(!sys) return NULL;
    int n=sys->n,m=sys->m,i,j,k;
    Matrix *Cmat=matrix_create(n,n*m); if(!Cmat) return NULL;
    for(i=0;i<n;i++) for(j=0;j<m;j++) Cmat->data[i*(n*m)+j]=sys->B->data[i*m+j];
    Matrix *AkB=matrix_clone(sys->B);
    for(k=1;k<n;k++){
        Matrix *na=matrix_multiply(sys->A,AkB);matrix_destroy(AkB);AkB=na;if(!AkB)break;
        for(i=0;i<n;i++) for(j=0;j<m;j++) Cmat->data[i*(n*m)+k*m+j]=AkB->data[i*m+j];
    }
    matrix_destroy(AkB);return Cmat;
}
Matrix* ss_observability_matrix(const SSModel *sys){
    if(!sys) return NULL;
    int n=sys->n,p=sys->p,i,j,k;
    Matrix *OmatT=matrix_create(n,n*p); if(!OmatT) return NULL;
    for(i=0;i<n;i++) for(j=0;j<p;j++) OmatT->data[i*(n*p)+j]=sys->C->data[j*n+i];
    Matrix *AT=matrix_transpose(sys->A),*CT=matrix_transpose(sys->C),*ATkCT=matrix_clone(CT);
    for(k=1;k<n;k++){
        Matrix *na=matrix_multiply(AT,ATkCT);matrix_destroy(ATkCT);ATkCT=na;if(!ATkCT)break;
        for(i=0;i<n;i++) for(j=0;j<p;j++) OmatT->data[i*(n*p)+k*p+j]=ATkCT->data[i*p+j];
    }
    matrix_destroy(AT);matrix_destroy(CT);matrix_destroy(ATkCT);
    Matrix *Omat=matrix_transpose(OmatT);matrix_destroy(OmatT);return Omat;
}
int matrix_rank(const Matrix *M, double tol){
    if(!M) return -1;
    int mr=M->rows,nc=M->cols,mn=(mr<nc)?mr:nc,k,i,j;
    double *A=(double*)malloc((size_t)(mr*nc)*sizeof(double));if(!A)return -1;
    memcpy(A,M->data,(size_t)(mr*nc)*sizeof(double));
    double *diag=(double*)calloc((size_t)mn,sizeof(double));if(!diag){free(A);return -1;}
    for(k=0;k<mn;k++){
        int mc=k;double mnv=0.0;
        for(j=k;j<nc;j++){double nr=0.0;for(i=k;i<mr;i++)nr+=A[i*nc+j]*A[i*nc+j];if(nr>mnv){mnv=nr;mc=j;}}
        if(mnv<tol*tol)break;
        if(mc!=k) for(i=0;i<mr;i++){double t=A[i*nc+k];A[i*nc+k]=A[i*nc+mc];A[i*nc+mc]=t;}
        double nx=0.0;for(i=k;i<mr;i++)nx+=A[i*nc+k]*A[i*nc+k];nx=sqrt(nx);diag[k]=nx;
        double x0=A[k*nc+k],alpha=(x0>0)?-nx:nx;A[k*nc+k]=alpha;
        double vs=(x0-alpha)*(x0-alpha);for(i=k+1;i<mr;i++)vs+=A[i*nc+k]*A[i*nc+k];
        if(vs>1e-30){
            double beta=2.0/vs;
            for(j=k+1;j<nc;j++){
                double vdot=(x0-alpha)*A[k*nc+j];for(i=k+1;i<mr;i++)vdot+=A[i*nc+k]*A[i*nc+j];
                double fac=beta*vdot;A[k*nc+j]-=fac*(x0-alpha);for(i=k+1;i<mr;i++)A[i*nc+j]-=fac*A[i*nc+k];
            }
        }
        for(i=k+1;i<mr;i++)A[i*nc+k]=0.0;
    }
    int rank=0;for(k=0;k<mn;k++)if(fabs(diag[k])>tol*(fabs(diag[0])+1e-10))rank++;
    free(A);free(diag);return rank;
}
