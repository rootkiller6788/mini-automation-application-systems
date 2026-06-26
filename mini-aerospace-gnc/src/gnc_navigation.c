/**
 * @file gnc_navigation.c
 * @brief Navigation: TRIAD, QUEST, INS mechanization, EKF
 */
#include "gnc_navigation.h"
#include "gnc_frames.h"
#include "gnc_attitude.h"
#include "gnc_orbital.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---- TRIAD ---- */
dcm_t triad_attitude(vec3_t v1_body, vec3_t v2_body,
                     vec3_t v1_ref, vec3_t v2_ref) {
    vec3_t t1b = vec3_normalize(v1_body);
    vec3_t t2b = vec3_normalize(vec3_cross(v1_body, v2_body));
    vec3_t t3b = vec3_cross(t1b, t2b);
    vec3_t t1r = vec3_normalize(v1_ref);
    vec3_t t2r = vec3_normalize(vec3_cross(v1_ref, v2_ref));
    vec3_t t3r = vec3_cross(t1r, t2r);
    dcm_t M_b, M_r;
    M_b.m[0][0]=t1b.x; M_b.m[1][0]=t1b.y; M_b.m[2][0]=t1b.z;
    M_b.m[0][1]=t2b.x; M_b.m[1][1]=t2b.y; M_b.m[2][1]=t2b.z;
    M_b.m[0][2]=t3b.x; M_b.m[1][2]=t3b.y; M_b.m[2][2]=t3b.z;
    M_r.m[0][0]=t1r.x; M_r.m[1][0]=t1r.y; M_r.m[2][0]=t1r.z;
    M_r.m[0][1]=t2r.x; M_r.m[1][1]=t2r.y; M_r.m[2][1]=t2r.z;
    M_r.m[0][2]=t3r.x; M_r.m[1][2]=t3r.y; M_r.m[2][2]=t3r.z;
    return dcm_multiply(M_b, dcm_transpose(M_r));
}

/* ---- QUEST ---- */
quaternion_t quest_attitude(const quest_measurement_t *measurements,
                             size_t num_measurements) {
    if (num_measurements == 0) return QUAT_IDENTITY;
    /* Compute B matrix = sum a_i*w_i_body*w_i_ref^T */
    double B[9] = {0};
    for (size_t k = 0; k < num_measurements; k++) {
        double a = measurements[k].weight;
        vec3_t wb = measurements[k].body_vec;
        vec3_t wr = measurements[k].ref_vec;
        B[0]+=a*wb.x*wr.x; B[1]+=a*wb.x*wr.y; B[2]+=a*wb.x*wr.z;
        B[3]+=a*wb.y*wr.x; B[4]+=a*wb.y*wr.y; B[5]+=a*wb.y*wr.z;
        B[6]+=a*wb.z*wr.x; B[7]+=a*wb.z*wr.y; B[8]+=a*wb.z*wr.z;
    }
    double S[9] = {B[0]+B[0], B[1]+B[3], B[2]+B[6],
                   B[3]+B[1], B[4]+B[4], B[5]+B[7],
                   B[6]+B[2], B[7]+B[5], B[8]+B[8]};
    double sigma = B[0]+B[4]+B[8];
    double z[3] = {B[5]-B[7], B[6]-B[2], B[1]-B[3]};
    /* Compute K matrix 4x4: [sigma, z^T; z, S-sigma*I] */
    double K[16];
    K[0]=sigma; K[1]=z[0]; K[2]=z[1]; K[3]=z[2];
    K[4]=z[0]; K[5]=S[0]-sigma; K[6]=S[1]; K[7]=S[2];
    K[8]=z[1]; K[9]=S[3]; K[10]=S[4]-sigma; K[11]=S[5];
    K[12]=z[2]; K[13]=S[6]; K[14]=S[7]; K[15]=S[8]-sigma;
    /* Find eigenvector for max eigenvalue via power iteration */
    double q[4] = {1.0, 0.0, 0.0, 0.0};
    for (int iter = 0; iter < 20; iter++) {
        double nq[4] = {0};
        for (int i=0;i<4;i++) for (int j=0;j<4;j++) nq[i]+=K[i*4+j]*q[j];
        double nrm = sqrt(nq[0]*nq[0]+nq[1]*nq[1]+nq[2]*nq[2]+nq[3]*nq[3]);
        if (nrm < 1e-15) break;
        q[0]=nq[0]/nrm; q[1]=nq[1]/nrm; q[2]=nq[2]/nrm; q[3]=nq[3]/nrm;
    }
    quaternion_t r = {q[0], q[1], q[2], q[3]};
    return quat_normalize(r);
}

/* ---- INS Mechanization ---- */
void ins_mechanize(nav_state_t *nav, vec3_t gyro_meas, vec3_t accel_meas,
                   double dt, double mu) {
    /* Extract state */
    vec3_t pos = {nav->state[NAV_POS_IDX], nav->state[NAV_POS_IDX+1], nav->state[NAV_POS_IDX+2]};
    vec3_t vel = {nav->state[NAV_VEL_IDX], nav->state[NAV_VEL_IDX+1], nav->state[NAV_VEL_IDX+2]};
    quaternion_t q = {nav->state[NAV_ATT_IDX], nav->state[NAV_ATT_IDX+1], nav->state[NAV_ATT_IDX+2], nav->state[NAV_ATT_IDX+3]};
    vec3_t gyro_bias = {nav->state[NAV_GYRO_BIAS_IDX], nav->state[NAV_GYRO_BIAS_IDX+1], nav->state[NAV_GYRO_BIAS_IDX+2]};
    /* Correct gyro for bias */
    vec3_t omega = vec3_sub(gyro_meas, gyro_bias);
    /* Attitude update */
    q = att_kin_quat_integrate_exact(q, omega, dt);
    /* Velocity update */
    dcm_t R_body_to_eci = dcm_from_quaternion(q);
    vec3_t accel_eci = dcm_rotate_vector(R_body_to_eci, accel_meas);
    vec3_t gravity = gravity_eci(pos, mu, J2_EARTH, R_EARTH);
    vel = vec3_add(vel, vec3_scale(vec3_add(accel_eci, gravity), dt));
    /* Position update */
    pos = vec3_add(pos, vec3_scale(vel, dt));
    /* Store back */
    nav->state[NAV_POS_IDX]=pos.x; nav->state[NAV_POS_IDX+1]=pos.y; nav->state[NAV_POS_IDX+2]=pos.z;
    nav->state[NAV_VEL_IDX]=vel.x; nav->state[NAV_VEL_IDX+1]=vel.y; nav->state[NAV_VEL_IDX+2]=vel.z;
    nav->state[NAV_ATT_IDX]=q.w; nav->state[NAV_ATT_IDX+1]=q.x; nav->state[NAV_ATT_IDX+2]=q.y; nav->state[NAV_ATT_IDX+3]=q.z;
}

vec3_t gravity_eci(vec3_t r_eci, double mu, double J2, double R_eq) {
    double r = vec3_norm(r_eci);
    if (r < 1.0) return VEC3_ZERO;
    vec3_t a_central = vec3_scale(vec3_normalize(r_eci), -mu/(r*r));
    vec3_t a_j2 = perturbation_accel_j2(r_eci, mu, J2, R_eq);
    return vec3_add(a_central, a_j2);
}

/* ---- EKF Predict ---- */
void ekf_predict_ins(nav_state_t *nav, vec3_t gyro, vec3_t accel,
                      double dt, double mu, const ekf_params_t *params) {
    /* Simplified: propagate state via INS, propagate covariance via linearized F */
    ins_mechanize(nav, gyro, accel, dt, mu);
    /* Add process noise to diagonal */
    double q_gyro = params->process_noise_gyro*params->process_noise_gyro*dt;
    double q_accel = params->process_noise_accel*params->process_noise_accel*dt;
    for (int i=0;i<NAV_STATE_DIM;i++) {
        double qi = (i>=NAV_GYRO_BIAS_IDX&&i<NAV_GYRO_BIAS_IDX+3)?q_gyro:
                     (i>=NAV_ACCEL_BIAS_IDX&&i<NAV_ACCEL_BIAS_IDX+3)?q_accel:0;
        nav->covariance[i*NAV_STATE_DIM+i] += qi;
    }
    nav->valid = 1;
}

/* ---- EKF Update (GPS Pseudorange) ---- */
void ekf_update_gps_pseudorange(nav_state_t *nav, vec3_t r_sat_eci,
                                 double pr_meas, double noise_std) {
    vec3_t r_user = {nav->state[NAV_POS_IDX], nav->state[NAV_POS_IDX+1], nav->state[NAV_POS_IDX+2]};
    vec3_t delta = vec3_sub(r_sat_eci, r_user);
    double range = vec3_norm(delta);
    if (range < 1e-6) return;
    vec3_t los = vec3_scale(delta, 1.0/range);
    double pr_pred = range + C_LIGHT*nav->state[NAV_CLK_BIAS_IDX];
    double innov = pr_meas - pr_pred;
    /* H = [los, 0,0,0, 0,0,0,0,0,0, 0,0,0, 0,0,0, 1, 0] */
    double H[NAV_STATE_DIM];
    memset(H, 0, sizeof(H));
    H[NAV_POS_IDX]=los.x; H[NAV_POS_IDX+1]=los.y; H[NAV_POS_IDX+2]=los.z;
    H[NAV_CLK_BIAS_IDX] = 1.0;
    double R = noise_std*noise_std;
    ekf_joseph_update(nav, H, &R, &innov, 1);
}
void ekf_update_attitude_quat(nav_state_t *nav, quaternion_t q_meas, double noise_std_rad) {
    quaternion_t q_pred = {nav->state[NAV_ATT_IDX], nav->state[NAV_ATT_IDX+1],
                           nav->state[NAV_ATT_IDX+2], nav->state[NAV_ATT_IDX+3]};
    quaternion_t q_err = quat_multiply(q_meas, quat_conjugate(q_pred));
    double innov[3] = {2.0*q_err.x, 2.0*q_err.y, 2.0*q_err.z};
    double H[3*NAV_STATE_DIM]; memset(H,0,sizeof(H));
    H[0*NAV_STATE_DIM+NAV_ATT_IDX+1]=1.0; H[1*NAV_STATE_DIM+NAV_ATT_IDX+2]=1.0; H[2*NAV_STATE_DIM+NAV_ATT_IDX+3]=1.0;
    double R[9] = {noise_std_rad*noise_std_rad,0,0, 0,noise_std_rad*noise_std_rad,0, 0,0,noise_std_rad*noise_std_rad};
    ekf_joseph_update(nav, H, R, innov, 3);
}

/* ---- Joseph Form Update ---- */
void ekf_joseph_update(nav_state_t *nav, const double *H, const double *R,
                        const double *innovation, int meas_dim) {
    int n = NAV_STATE_DIM;
    /* Compute S = H*P*H^T + R */
    double *PHt = (double*)calloc(n*meas_dim, sizeof(double));
    double *S = (double*)calloc(meas_dim*meas_dim, sizeof(double));
    for (int i=0;i<n;i++) for (int j=0;j<meas_dim;j++) {
        for (int k=0;k<n;k++) PHt[i*meas_dim+j] += nav->covariance[i*n+k]*H[j*n+k];
    }
    for (int i=0;i<meas_dim;i++) for (int j=0;j<meas_dim;j++) {
        for (int k=0;k<n;k++) S[i*meas_dim+j] += H[i*n+k]*PHt[k*meas_dim+j];
        S[i*meas_dim+j] += R[i*meas_dim+j];
    }
    /* K = P*H^T * S^{-1} */
    double detS = (meas_dim==1)?S[0]:S[0]*S[3]-S[1]*S[2];
    double *K = (double*)calloc(n*meas_dim, sizeof(double));
    if (meas_dim==1) { for (int i=0;i<n;i++) K[i]=PHt[i]/S[0]; }
    else {
        double invS[4];
        invS[0]=S[3]/detS; invS[1]=-S[1]/detS; invS[2]=-S[2]/detS; invS[3]=S[0]/detS;
        for (int i=0;i<n;i++) for (int j=0;j<meas_dim;j++)
            for (int k=0;k<meas_dim;k++) K[i*meas_dim+j]+=PHt[i*meas_dim+k]*invS[k*meas_dim+j];
    }
    /* State update */
    for (int i=0;i<n;i++) for (int j=0;j<meas_dim;j++) nav->state[i]+=K[i*meas_dim+j]*innovation[j];
    /* Joseph covariance update */
    double *I_KH = (double*)calloc(n*n, sizeof(double));
    for (int i=0;i<n;i++) { I_KH[i*n+i]=1.0; for (int j=0;j<meas_dim;j++) I_KH[i*n+j] -= K[i*meas_dim+j]*H[j*n+i]; }
    double *P_new = (double*)calloc(n*n, sizeof(double));
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
        for (int k=0;k<n;k++) P_new[i*n+j] += I_KH[i*n+k]*nav->covariance[k*n+j];
    }
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) for (int k=0;k<meas_dim;k++)
        P_new[i*n+j] += K[i*meas_dim+k]*R[k*meas_dim+k]*K[j*meas_dim+k];
    memcpy(nav->covariance, P_new, n*n*sizeof(double));
    free(PHt); free(S); free(K); free(I_KH); free(P_new);
}

/* ---- GPS Models ---- */
double gps_pseudorange_model(vec3_t r_user_ecef, vec3_t r_sat_ecef, double clock_bias) {
    return vec3_norm(vec3_sub(r_sat_ecef, r_user_ecef)) + C_LIGHT*clock_bias;
}
vec3_t gps_satellite_position(const gps_time_t *gpst, int prn) {
    /* Simplified GPS ephemeris - returns approximate position */
    double a = 26559700.0; /* GPS semi-major axis ~26560 km */
    double n = sqrt(MU_EARTH/(a*a*a));
    double t = (gpst->gps_week*604800.0+gpst->gps_seconds) - (prn*3600.0);
    double M = n*t;
    double i = 55.0*M_PI/180.0;
    double Omega = (prn*60.0)*M_PI/180.0 + OMEGA_EARTH*t;
    /* Simple circular orbit model */
    double x = a*(cos(M)*cos(Omega)-sin(M)*sin(Omega)*cos(i));
    double y = a*(cos(M)*sin(Omega)+sin(M)*cos(Omega)*cos(i));
    double z = a*sin(M)*sin(i);
    vec3_t r = {x,y,z};
    return r;
}

/* ---- Sensor Models ---- */
vec3_t gyro_model(vec3_t true_omega, vec3_t bias, double scale, double noise) {
    (void)noise;  /* noise added in measurement generation elsewhere */
    vec3_t m = {true_omega.x*(1.0+scale)+bias.x, true_omega.y*(1.0+scale)+bias.y, true_omega.z*(1.0+scale)+bias.z};
    return m;
}
vec3_t accel_model(vec3_t true_accel, vec3_t bias, double scale, double noise) {
    return gyro_model(true_accel, bias, scale, noise);
}
quaternion_t star_tracker_model(quaternion_t true_quat, double noise_std_rad) {
    vec3_t axis = {1.0,1.0,1.0};
    quaternion_t noise_q = quat_from_axis_angle(vec3_normalize(axis), noise_std_rad);
    return quat_multiply(noise_q, true_quat);
}

/* ---- GPS/INS Tight Coupling ---- */
void gps_ins_tight_update(nav_state_t *nav, const vec3_t *sat_positions,
                           const double *pseudoranges,
                           const double *pseudorange_rates,
                           size_t num_sats, const double *measurement_noise) {
    (void)pseudorange_rates;  /* future: Doppler-based velocity update */
    for (size_t k = 0; k < num_sats; k++)
        ekf_update_gps_pseudorange(nav, sat_positions[k], pseudoranges[k], measurement_noise[k]);
}

/* ---- Navigation Performance ---- */
double nav_position_error(const nav_state_t *nav, vec3_t true_pos) {
    vec3_t est = {nav->state[NAV_POS_IDX], nav->state[NAV_POS_IDX+1], nav->state[NAV_POS_IDX+2]};
    return vec3_norm(vec3_sub(est, true_pos));
}
double nav_velocity_error(const nav_state_t *nav, vec3_t true_vel) {
    vec3_t est = {nav->state[NAV_VEL_IDX], nav->state[NAV_VEL_IDX+1], nav->state[NAV_VEL_IDX+2]};
    return vec3_norm(vec3_sub(est, true_vel));
}
double nav_attitude_error(const nav_state_t *nav, quaternion_t true_quat) {
    quaternion_t est = {nav->state[NAV_ATT_IDX], nav->state[NAV_ATT_IDX+1], nav->state[NAV_ATT_IDX+2], nav->state[NAV_ATT_IDX+3]};
    return quat_angular_error(est, true_quat);
}
void nav_covariance_diagonal(const nav_state_t *nav, double *diag_out, int state_dim) {
    for (int i=0;i<state_dim;i++) diag_out[i]=nav->covariance[i*NAV_STATE_DIM+i];
}
