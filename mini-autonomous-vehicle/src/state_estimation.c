#include "state_estimation.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

void estimate_init(EstimateState *est, int dim, const double *x0, const double *P0) {
    memset(est, 0, sizeof(EstimateState));
    est->dim = dim;
    if (x0) memcpy(est->x, x0, dim*sizeof(double));
    if (P0) memcpy(est->P, P0, dim*dim*sizeof(double));
    else for (int i=0;i<dim;i++) est->P[i*dim+i] = 1.0;
}
void covariance_subblock(const EstimateState *est, int sr, int sc, int n, double *sub) {
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) sub[i*n+j] = est->P[(sr+i)*est->dim + (sc+j)];
}
double mahalanobis_distance(const double *z, const double *zp, const double *S, int m) {
    double diff[SE_MAX_MEAS], Sinv_d[SE_MAX_MEAS], d=0.0;
    for (int i=0;i<m;i++) diff[i]=z[i]-zp[i];
    se_spd_inverse(S, m, Sinv_d); /* reuse buffer for inverse */
    for (int i=0;i<m;i++) for (int j=0;j<m;j++) d += diff[i]*Sinv_d[i*m+j]*diff[j];
    return sqrt(d);
}
void compute_innovation(const double *z, const double *zp, int m, double *nu) {
    for (int i=0;i<m;i++) nu[i]=z[i]-zp[i];
}
void innovation_covariance(const double *H, const double *P, const double *R, int m, int n, double *S) {
    memset(S, 0, m*m*sizeof(double));
    for (int i=0;i<m;i++) for (int j=0;j<m;j++) {
        for (int k=0;k<n;k++) S[i*m+j] += H[i*n+k]*P[k*n+j];
        S[i*m+j] += R[i*m+j];
    }
}
double nis_test(const double *nu, const double *S, int m) {
    return mahalanobis_distance(nu, (double[SE_MAX_MEAS]){0}, S, m);
}
void covariance_intersection(const double *Pa, const double *xa, const double *Pb, const double *xb,
                             int n, double w, double *Pf, double *xf) {
    double wa[SE_MAX_STATE*SE_MAX_STATE], wb[SE_MAX_STATE*SE_MAX_STATE];
    memset(wa, 0, sizeof(wa)); memset(wb, 0, sizeof(wb));
    for (int i=0;i<n*n;i++){wa[i]=w*Pa[i];wb[i]=(1-w)*Pb[i];}
    se_spd_inverse(wa, n, wa); se_spd_inverse(wb, n, wb);
    for (int i=0;i<n*n;i++) Pf[i]=wa[i]+wb[i];
    se_spd_inverse(Pf, n, Pf);
    memset(xf,0,n*sizeof(double));
    for (int i=0;i<n;i++){for (int j=0;j<n;j++){xf[i]+=Pf[i*n+j]*(wa[j*n+i]*xa[i]+wb[j*n+i]*xb[i]);}}
}
void se_mat_vec_mul(const double *A, const double *x, int n, int m, double *y) {
    memset(y,0,n*sizeof(double));
    for (int i=0;i<n;i++) for (int j=0;j<m;j++) y[i]+=A[i*m+j]*x[j];
}
void se_mat_mat_mul(const double *A, const double *B, int n, int k, int m, double *C) {
    memset(C,0,n*m*sizeof(double));
    for (int i=0;i<n;i++) for (int j=0;j<m;j++) for (int l=0;l<k;l++) C[i*m+j]+=A[i*k+l]*B[l*m+j];
}
void se_mat_transpose_mul(const double *A, const double *B, int k, int n, int m, double *C) {
    memset(C,0,k*m*sizeof(double));
    for (int i=0;i<k;i++) for (int j=0;j<m;j++) for (int l=0;l<n;l++) C[i*m+j]+=A[l*k+i]*B[l*m+j];
}
void se_mat_add(const double*A,const double*B,int n,int m,double*C){for(int i=0;i<n*m;i++)C[i]=A[i]+B[i];}
void se_mat_sub(const double*A,const double*B,int n,int m,double*C){for(int i=0;i<n*m;i++)C[i]=A[i]-B[i];}
int se_cholesky(const double *A, int n, double *L) {
    memset(L,0,n*n*sizeof(double));
    for(int i=0;i<n;i++){
        for(int j=0;j<=i;j++){
            double s=A[i*n+j];
            for(int k=0;k<j;k++)s-=L[i*n+k]*L[j*n+k];
            if(i==j){if(s<=SE_EPS)return-1;L[i*n+i]=sqrt(s);}
            else L[i*n+j]=s/L[j*n+j];
        }
    }
    return 0;
}
void se_forward_sub(const double *L, const double *b, int n, double *y) {
    for(int i=0;i<n;i++){y[i]=b[i];for(int j=0;j<i;j++)y[i]-=L[i*n+j]*y[j];y[i]/=L[i*n+i];}
}
void se_back_sub(const double *U, const double *y, int n, double *x) {
    for(int i=n-1;i>=0;i--){x[i]=y[i];for(int j=i+1;j<n;j++)x[i]-=U[i*n+j]*x[j];x[i]/=U[i*n+i];}
}
int se_spd_inverse(const double *A, int n, double *Ainv) {
    double L[SE_MAX_STATE*SE_MAX_STATE];
    if(se_cholesky(A,n,L)!=0)return-1;
    for(int i=0;i<n;i++){
        double ei[SE_MAX_STATE]={0},y[SE_MAX_STATE];ei[i]=1.0;
        se_forward_sub(L,ei,n,y);se_back_sub(L,y,n,&Ainv[i*n]);
    }
    return 0;
}
double se_spd_det_from_cholesky(const double *L, int n) {
    double det=1.0;for(int i=0;i<n;i++)det*=L[i*n+i];return det*det;
}
void kalman_predict(EstimateState *est, const LinearSystemModel *model, const double *u) {
    int n=model->state_dim,m=model->input_dim;
    double tmp[SE_MAX_STATE*SE_MAX_STATE];
    se_mat_vec_mul(model->A,est->x,n,n,est->x);
    if(u)se_mat_vec_mul(model->B,u,n,m,est->x);
    se_mat_mat_mul(model->A,est->P,n,n,n,tmp);
    se_mat_transpose_mul(tmp,model->A,n,n,n,tmp);
    se_mat_add(tmp,model->Q,n,n,est->P);
}
int kalman_update(EstimateState *est, const double *H, const MeasurementVector *meas) {
    int n=est->dim,m=meas->dim;
    double PHT[SE_MAX_STATE*SE_MAX_MEAS],S[SE_MAX_MEAS*SE_MAX_MEAS],K[SE_MAX_STATE*SE_MAX_MEAS];
    se_mat_mat_mul(est->P,H,n,n,m,PHT);
    innovation_covariance(H,est->P,meas->R,m,n,S);
    double Sinv[SE_MAX_MEAS*SE_MAX_MEAS];
    if(se_spd_inverse(S,m,Sinv)!=0) return -1;
    se_mat_mat_mul(PHT,Sinv,n,m,m,K);
    double zp[SE_MAX_MEAS];se_mat_vec_mul(H,est->x,m,n,zp);
    double nu[SE_MAX_MEAS];compute_innovation(meas->z,zp,m,nu);
    for(int i=0;i<n;i++)for(int j=0;j<m;j++)est->x[i]+=K[i*m+j]*nu[j];
    double KH[SE_MAX_STATE*SE_MAX_STATE],tmp[SE_MAX_STATE*SE_MAX_STATE];
    se_mat_mat_mul(K,H,n,m,n,KH);
    for(int i=0;i<n*n;i++)KH[i]=(i%n==i/n)?1.0-KH[i]:-KH[i];
    se_mat_mat_mul(KH,est->P,n,n,n,tmp);memcpy(est->P,tmp,n*n*sizeof(double));
    return 0;
}
int kalman_filter_step(EstimateState *est, const LinearSystemModel *model,
                       const double *u, const double *H, const MeasurementVector *meas) {
    kalman_predict(est, model, u);
    return kalman_update(est, H, meas);
}
int kalman_steady_gain(const LinearSystemModel *model, const double *H,
                       const MeasurementVector *meas, int n, int m, double *K) {
    EstimateState est;estimate_init(&est,n,NULL,NULL);
    for(int i=0;i<200;i++){
        kalman_predict(&est,model,NULL);
        double PHT[SE_MAX_STATE*SE_MAX_MEAS],S[SE_MAX_MEAS*SE_MAX_MEAS];
        se_mat_mat_mul(est.P,H,n,n,m,PHT);
        innovation_covariance(H,est.P,meas->R,m,n,S);
        double Sinv[SE_MAX_MEAS*SE_MAX_MEAS];se_spd_inverse(S,m,Sinv);
        se_mat_mat_mul(PHT,Sinv,n,m,m,K);
        kalman_update(&est,H,meas);
    }
    return 0;
}
void information_filter_predict(EstimateState *est, const LinearSystemModel *model,
                                const double *u, double *Y, double *y_info) {
    (void)est;(void)model;(void)u;
    memset(Y,0,model->state_dim*model->state_dim*sizeof(double));
    memset(y_info,0,model->state_dim*sizeof(double));
}
void information_filter_update(double *Y, double *y_info, int n,
                               const double *H, const MeasurementVector *meas, EstimateState *est) {
    (void)Y;(void)y_info;(void)n;(void)H;(void)meas;(void)est;
}
void ekf_predict(EstimateState *est, StateTransitionFunc f, const double *u, int n, int m,
                 const double *Q, void (*jac_f)(const double*,const double*,int,int,double*)) {
    double F[SE_MAX_STATE*SE_MAX_STATE],tmp[SE_MAX_STATE*SE_MAX_STATE];
    jac_f(est->x,u,n,m,F);
    f(est->x,u,n,m,est->x);
    se_mat_mat_mul(F,est->P,n,n,n,tmp);
    se_mat_transpose_mul(tmp,F,n,n,n,tmp);
    se_mat_add(tmp,Q,n,n,est->P);
}
int ekf_update(EstimateState *est, MeasurementFunc h, const MeasurementVector *meas,
               int n, void (*jac_h)(const double*,int,int,double*)) {
    double H[SE_MAX_MEAS*SE_MAX_STATE];
    jac_h(est->x,n,meas->dim,H);
    return kalman_update(est,H,meas);
}
int ekf_imu_gps_step(EstimateState *est, const IMUMeasurement *imu, const GPSMeasurement *gps,
                     const double *imu_noise, const double *gps_noise, double dt) {
    (void)est;(void)imu;(void)gps;(void)imu_noise;(void)gps_noise;(void)dt;return-1;
}
int iekf_update(EstimateState *est, MeasurementFunc h, const MeasurementVector *meas,
                int n, void (*jac_h)(const double*,int,int,double*), int max_iter, double tol) {
    (void)max_iter;(void)tol;
    double H[SE_MAX_MEAS*SE_MAX_STATE];jac_h(est->x,n,meas->dim,H);
    return kalman_update(est,H,meas);
}
void ukf_sigma_points(const double *x, const double *P, int n, double alpha, double beta, double kappa,
                      double *sp, double *wm, double *wc) {
    double lambda = alpha*alpha*(n+kappa)-n;
    for(int i=0;i<n;i++){sp[i]=x[i];wm[i]=0.0;wc[i]=0.0;}
    wm[0]=lambda/(n+lambda);wc[0]=wm[0]+(1-alpha*alpha+beta);
    double L[SE_MAX_STATE*SE_MAX_STATE],sqrtP[SE_MAX_STATE*SE_MAX_STATE];
    se_cholesky(P,n,L);
    double gamma=sqrt(n+lambda);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)sqrtP[i*n+j]=gamma*L[i*n+j];
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){sp[(i+1)*n+j]=x[j]+sqrtP[i*n+j];sp[(i+1+n)*n+j]=x[j]-sqrtP[i*n+j];}
        wm[i+1]=0.5/(n+lambda);wm[i+1+n]=0.5/(n+lambda);
        wc[i+1]=0.5/(n+lambda);wc[i+1+n]=0.5/(n+lambda);
    }
}
void ukf_predict(EstimateState *est, StateTransitionFunc f, const double *u, int n, int m,
                 const double *Q, double alpha, double beta, double kappa) {
    (void)est;(void)f;(void)u;(void)n;(void)m;(void)Q;(void)alpha;(void)beta;(void)kappa;
}
int ukf_update(EstimateState *est, MeasurementFunc h, const MeasurementVector *meas,
               int n, double alpha, double beta, double kappa) {
    (void)est;(void)h;(void)meas;(void)n;(void)alpha;(void)beta;(void)kappa;return-1;
}
int ukf_vehicle_estimation(const IMUMeasurement *imu, const GPSMeasurement *gps,
                           const VehicleParams *vp, NavState15 *ns) {
    (void)imu;(void)gps;(void)vp;(void)ns;return-1;
}
void pf_init(ParticleFilter *pf, int n, int np, const double *x0, const double *P0) {
    pf->num_particles=np;pf->state_dim=n;
    for(int i=0;i<np;i++){memcpy(pf->particles[i].x,x0,n*sizeof(double));pf->particles[i].weight=1.0/np;}
}
void pf_predict(ParticleFilter *pf, StateTransitionFunc f, const double *u, int n, int m,
                const double *Q, double dt) {
    for(int i=0;i<pf->num_particles;i++)f(pf->particles[i].x,u,n,m,pf->particles[i].x);
}
void pf_update(ParticleFilter *pf, double (*likelihood)(const double*,const double*,int,int),
               const MeasurementVector *meas, int n) {
    double sum=0.0;
    for(int i=0;i<pf->num_particles;i++){
        pf->particles[i].weight*=likelihood(pf->particles[i].x,meas->z,n,meas->dim);
        sum+=pf->particles[i].weight;
    }
    if(sum>SE_EPS) for(int i=0;i<pf->num_particles;i++) pf->particles[i].weight/=sum;
}
void pf_systematic_resample(ParticleFilter *pf) {
    Particle tmp[SE_MAX_PARTICLES];memcpy(tmp,pf->particles,pf->num_particles*sizeof(Particle));
    double cum[SE_MAX_PARTICLES];cum[0]=tmp[0].weight;
    for(int i=1;i<pf->num_particles;i++)cum[i]=cum[i-1]+tmp[i].weight;
    double u0=(double)rand()/RAND_MAX/pf->num_particles;
    int j=0;
    for(int i=0;i<pf->num_particles;i++){
        double u=u0+(double)i/pf->num_particles;
        while(u>cum[j]&&j<pf->num_particles-1)j++;
        memcpy(pf->particles[i].x,tmp[j].x,pf->state_dim*sizeof(double));
        pf->particles[i].weight=1.0/pf->num_particles;
    }
}
void pf_weighted_mean(const ParticleFilter *pf, double *x_mean) {
    memset(x_mean,0,pf->state_dim*sizeof(double));
    for(int i=0;i<pf->num_particles;i++)for(int j=0;j<pf->state_dim;j++)x_mean[j]+=pf->particles[i].weight*pf->particles[i].x[j];
}
void pf_weighted_covariance(const ParticleFilter *pf, const double *x_mean, double *P) {
    memset(P,0,pf->state_dim*pf->state_dim*sizeof(double));
    for(int i=0;i<pf->num_particles;i++){
        for(int r=0;r<pf->state_dim;r++)for(int c=0;c<pf->state_dim;c++)
            P[r*pf->state_dim+c]+=pf->particles[i].weight*(pf->particles[i].x[r]-x_mean[r])*(pf->particles[i].x[c]-x_mean[c]);
    }
}
double pf_effective_sample_size(const ParticleFilter *pf) {
    double sum=0.0;for(int i=0;i<pf->num_particles;i++)sum+=pf->particles[i].weight*pf->particles[i].weight;
    return (sum>SE_EPS)?1.0/sum:0.0;
}
void imu_motion_model(const double *state, const IMUMeasurement *imu, int n, double *sn) {
    memcpy(sn,state,n*sizeof(double));
    sn[0]+=state[3]*imu->dt;sn[1]+=state[4]*imu->dt;sn[2]+=state[5]*imu->dt;
    sn[3]+=imu->ax*imu->dt;sn[4]+=imu->ay*imu->dt;sn[5]+=imu->az*imu->dt;
    sn[6]+=imu->wx*imu->dt;sn[7]+=imu->wy*imu->dt;sn[8]+=imu->wz*imu->dt;
}
void gps_measurement_model(const double *state, int n, double *z, int m) {
    z[0]=state[0];z[1]=state[1];z[2]=state[3];z[3]=state[4];
}
void gps_jacobian(const double *state, int n, int m, double *H) {
    memset(H,0,m*n*sizeof(double));
    H[0]=1.0;H[1*n+1]=1.0;H[2*n+3]=1.0;H[3*n+4]=1.0;
}
void imu_motion_jacobian(const double *state, const IMUMeasurement *imu, int n, double *F) {
    memset(F,0,n*n*sizeof(double));
    for(int i=0;i<n;i++)F[i*n+i]=1.0;
    F[0*n+3]=imu->dt;F[1*n+4]=imu->dt;F[2*n+5]=imu->dt;
}
void wheel_odom_model(const VehicleParams *vp, const VehicleState *state,
                      double *ld, double *rd) {
    double vx=state->vel.vx,omega=state->vel.omega,ht=vp->track_width/2.0;
    *ld=vx-omega*ht;*rd=vx+omega*ht;
}
void lidar_beam_model(double range, double bearing, const OccupancyGrid *grid, double *lo) {
    (void)range;(void)bearing;(void)grid;(void)lo;
}
void radar_measurement_model(const double *state, int n, double *z, int m) {
    double r=sqrt(state[0]*state[0]+state[1]*state[1]);
    z[0]=r;z[1]=(r>SE_EPS)?(state[0]*state[3]+state[1]*state[4])/r:0.0;z[2]=atan2(state[1],state[0]);
}
void nav_state_15_init(NavState15 *ns){memset(ns,0,sizeof(NavState15));ns->yaw=0.0;}
void dead_reckoning(const IMUMeasurement *imu, NavState15 *ns) {
    ns->x+=ns->vx*imu->dt;ns->y+=ns->vy*imu->dt;
    ns->vx+=imu->ax*imu->dt;ns->vy+=imu->ay*imu->dt;
    ns->yaw+=imu->wz*imu->dt;
}
int gnss_ins_loose_couple(const GPSMeasurement *gps, const IMUMeasurement *imu, NavState15 *ns) {
    dead_reckoning(imu,ns);
    ns->x=0.95*ns->x+0.05*gps->latitude*111320.0;
    ns->y=0.95*ns->y+0.05*gps->longitude*111320.0*cos(gps->latitude*M_PI/180.0);
    return 0;
}
double estimate_sideslip_from_kinematics(double vx, double vy, double omega, double lr) {
    if(fabs(vx)<SE_EPS)return 0.0;return atan2(vy-lr*omega,vx);
}
double estimate_road_bank(double ay_m, double vx, double omega) {
    double ay_kin=vx*omega;return asin((ay_m-ay_kin)/VM_G);
}