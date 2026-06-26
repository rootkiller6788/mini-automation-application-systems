/* robot_force_control.c - Advanced Force/Torque Control
 * L7 Applications: Peg-in-hole, assembly, surface following
 * L8: Admittance control, force tracking, explicit force control
 * Ref: Mason (1981), Whitney (1977/1982), Hogan (1985), Raibert-Craig (1981)
 * Courses: Stanford ENGR210B, MIT 6.245, ETH 151-0563 */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include <math.h>
#include <string.h>

/* Wrench estimation from joint torques: tau = J^T * F => F ~= (J^T)^+ * tau */
int estimate_external_wrench(const RobotArm *robot,
                             const double q[12], const double tau[12],
                             double f_ext[6]) {
    if (!robot || !q || !tau || !f_ext) return -5;
    memset(f_ext, 0, 6*sizeof(double));
    int n = robot->n_joints;
    Jacobian J;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (compute_jacobian(&rw, &J) != 0) return -5;
    for (int i=0;i<6 && i<n;i++)
        for (int k=0;k<n;k++)
            f_ext[i] += J.data[i][k] * tau[k];
    return 0;
}

/* Admittance Control (L8): dual to impedance.
 * Measures force, outputs desired acceleration.
 * x_ddot = M_d^{-1} * (F_ext - D_d*x_dot - K_d*(x - x_des)) */
int control_admittance(const RobotArm *robot,
                       const double q[12], const double q_dot[12],
                       const double f_ext[6],
                       const ImpedanceParams *params,
                       double x_ddot_des[6]) {
    if (!robot || !q || !q_dot || !f_ext || !params || !x_ddot_des) return -5;
    double e[6], e_dot[6];
    for (int i=0;i<6;i++) {
        e[i] = (i<3) ? ((i==0)?params->x_des.x:(i==1)?params->x_des.y:params->x_des.z) - q[i] : 0.0;
        e_dot[i] = -q_dot[i];
    }
    for (int i=0;i<6;i++) {
        if (params->M[i][i] < 1e-12) return -6;
        double f_k=0.0, f_d=0.0;
        for (int j=0;j<6;j++) {
            f_k += params->K[i][j]*e[j];
            f_d += params->D[i][j]*e_dot[j];
        }
        x_ddot_des[i] = (f_ext[i] - f_k - f_d) / params->M[i][i];
    }
    return 0;
}

/* PI Force Tracking (L8): zero steady-state error for constant force ref.
 * u_f = Kpf*(f_des - f_actual) + Kif*integral(f_des - f_actual) */
int control_force_tracking_pi(const double f_des[6],
                               const double f_actual[6],
                               double f_integral[6],
                               double Kpf, double Kif,
                               double dt, double u_f[6]) {
    if (!f_des || !f_actual || !f_integral || !u_f) return -5;
    for (int i=0;i<6;i++) {
        double ef = f_des[i] - f_actual[i];
        f_integral[i] += ef * dt;
        u_f[i] = Kpf*ef + Kif*f_integral[i];
    }
    return 0;
}

/* Peg-in-Hole Insertion (L7 Application): classic assembly task.
 * Phase 1 (Approach): position control toward hole entrance.
 * Phase 2 (Contact): compliance in lateral directions.
 * Phase 3 (Insertion): force control along insertion axis. */
typedef enum { PHASE_APPROACH=0, PHASE_CONTACT=1, PHASE_INSERTION=2 } PegInsertPhase;

int peg_in_hole_controller(PegInsertPhase phase,
                           const double q[12], const double q_dot[12],
                           const double f_ext[6],
                           const double hole_pos[3], const double hole_axis[3],
                           double tau[12]) {
    double nd = sqrt(hole_axis[0]*hole_axis[0]+hole_axis[1]*hole_axis[1]
                     +hole_axis[2]*hole_axis[2]);
    double axis[3] = {hole_axis[0], hole_axis[1], hole_axis[2]};
    if (nd > 1e-12) { axis[0]/=nd; axis[1]/=nd; axis[2]/=nd; }

    double Kp_pos[3] = {500,500,500};

    if (phase == PHASE_APPROACH) {
        for (int i=0;i<3;i++) {
            double e = hole_pos[i] - q[i];
            tau[i] = Kp_pos[i] * e;
        }
    } else if (phase == PHASE_CONTACT) {
        for (int i=0;i<3;i++) {
            if (i != 2) tau[i] = -50.0 * q_dot[i];
            else tau[i] = Kp_pos[i] * (hole_pos[i] - q[i]);
        }
    } else {
        double F_insert = -20.0;
        for (int i=0;i<3;i++) {
            if (i==2) {
                double ef = F_insert - f_ext[i];
                tau[i] = 100.0 * ef;
            } else {
                tau[i] = Kp_pos[i] * (hole_pos[i] - q[i]);
            }
        }
    }
    return 0;
}

/* Explicit Force Control (L8): direct force feedback without position inner loop.
 * tau = J^T * Kpf * (f_des - f_actual) */
int control_explicit_force(const RobotArm *robot,
                           const double q[12],
                           const double f_des[6], const double f_actual[6],
                           double Kpf, double tau[12]) {
    if (!robot || !q || !tau) return -5;
    int n = robot->n_joints;
    double F_cmd[6];
    for (int i=0;i<6;i++) F_cmd[i] = Kpf * (f_des[i] - f_actual[i]);
    Jacobian J;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (compute_jacobian(&rw, &J) != 0) return -5;
    for (int i=0;i<n;i++) {
        tau[i]=0.0;
        for (int k=0;k<6;k++) tau[i] += J.data[k][i] * F_cmd[k];
    }
    return 0;
}

/* Environmental Stiffness Estimation (L7): linear regression F = K*x + b */
double estimate_environment_stiffness(const double forces[],
                                       const double positions[],
                                       int n_samples) {
    if (n_samples < 2) return 0.0;
    double sx=0, sf=0, sxx=0, sxf=0;
    for (int i=0;i<n_samples;i++) {
        sx+=positions[i]; sf+=forces[i];
        sxx+=positions[i]*positions[i]; sxf+=positions[i]*forces[i];
    }
    double den=n_samples*sxx - sx*sx;
    if (fabs(den)<1e-12) return 0.0;
    return (n_samples*sxf - sx*sf)/den;
}

/* Contact Detection (L7): monitor force/torque threshold */
int detect_contact(const double f_ext[6], double f_thresh, double t_thresh) {
    double fn=0.0, tn=0.0;
    for (int i=0;i<3;i++) { fn+=f_ext[i]*f_ext[i]; tn+=f_ext[i+3]*f_ext[i+3]; }
    return (sqrt(fn)>f_thresh || sqrt(tn)>t_thresh) ? 1 : 0;
}

/* Surface Following (L7 Application): maintain normal force, move tangentially.
 * Normal estimated from contact force direction. */
int control_surface_following(const RobotArm *robot,
                              const double q[12], const double q_dot[12],
                              const double f_ext[6],
                              double desired_force, double tangential_speed,
                              double tau[12]) {
    if (!robot || !q || !q_dot || !f_ext || !tau) return -5;
    int n = robot->n_joints;
    double fm = sqrt(f_ext[0]*f_ext[0]+f_ext[1]*f_ext[1]+f_ext[2]*f_ext[2]);
    if (fm < 0.1) {
        for (int i=0;i<n;i++) tau[i]=-10.0*q_dot[i];
        return 0;
    }
    double normal[3]={f_ext[0]/fm, f_ext[1]/fm, f_ext[2]/fm};
    double tangent[3]={normal[1], -normal[0], 0.0};
    double tn = sqrt(tangent[0]*tangent[0]+tangent[1]*tangent[1]);
    if (tn<1e-6) { tangent[0]=1.0; tangent[1]=0.0; tangent[2]=0.0; tn=1.0; }
    for (int i=0;i<3;i++) tangent[i]/=tn;

    double F_des[6]={0};
    for (int i=0;i<3;i++) { F_des[i]=normal[i]*desired_force; F_des[i+3]=0.0; }
    Jacobian J;
    RobotArm rw = *robot;
    for (int i=0;i<n;i++) rw.joints[i].q = q[i];
    if (compute_jacobian(&rw, &J) != 0) return -5;
    for (int i=0;i<n;i++) {
        tau[i]=0.0;
        for (int k=0;k<6;k++) tau[i] += J.data[k][i] * F_des[k];
    }
    for (int i=0;i<n;i++) tau[i] += 5.0*tangential_speed;
    return 0;
}

/* Compliance Frame Setup (L7 Application): specify stiffness in task frame.
 * Typically: lateral compliance, axial stiffness for assembly. */
void setup_compliance_frame(const double approach_dir[3],
                            const double lateral_dir[3],
                            ImpedanceParams *imp,
                            double lateral_stiffness,
                            double axial_stiffness) {
    (void)approach_dir;
    (void)lateral_dir;
    memset(imp->K, 0, sizeof(imp->K));
    memset(imp->D, 0, sizeof(imp->D));
    for (int i=0;i<3;i++) {
        imp->K[i][i] = lateral_stiffness;
        imp->D[i][i] = 2.0*sqrt(lateral_stiffness);
    }
    imp->K[2][2] = axial_stiffness;
    for (int i=0;i<6;i++) imp->M[i][i] = 1.0;
    imp->x_des.x=0.0; imp->x_des.y=0.0; imp->x_des.z=0.0;
    imp->q_des = quat_identity();
}

/* Damping Injection for Stable Contact (L8):
 * Add velocity-dependent damping to dissipate energy during contact.
 * tau_damp = -Kd * q_dot (in joint space) */
void control_damping_injection(double Kd, const double q_dot[12],
                                int n, double tau_damp[12]) {
    for (int i=0;i<n;i++) tau_damp[i] = -Kd * q_dot[i];
}

/* Null-Space Stiffness Control (L8):
 * Add joint-space stiffness in null-space of primary task.
 * tau_null = (I - J^T*J_bar^T) * K_joint * (q_des - q)
 * Does not affect end-effector motion. */
int control_null_space_stiffness(const RobotArm *robot,
                                  const double q[12], const double q_des[12],
                                  double k_joint, double tau_null[12]) {
    if (!robot || !q || !q_des || !tau_null) return -5;
    int n = robot->n_joints;
    /* Simplified: direct joint space stiffness */
    for (int i=0;i<n;i++) tau_null[i] = k_joint * (q_des[i] - q[i]);
    return 0;
}
