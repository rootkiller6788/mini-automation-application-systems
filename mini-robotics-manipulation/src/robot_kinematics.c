/* robot_kinematics.c - FK, IK, Jacobian. L1-L5 kinematics knowledge.
 * DH convention (Craig modified), Newton-Raphson IK, DLS, manipulability.
 * Ref: Denavit-Hartenberg (1955), Siciliano Ch.2-3, Wampler (1986)
 * Courses: Stanford ENGR105, MIT 6.302, ETH 151-0591 */
#include "robot_types.h"
#include "robot_math.h"
#include <math.h>
#include <string.h>
#include <stdio.h>


/* ===== DH Transform =====
 * T = RotX(alpha) * TransX(a) * RotZ(theta) * TransZ(d) */
void dh_transform(const DHParameter *dh, Mat44 *T_out) {
    double ca=cos(dh->alpha), sa=sin(dh->alpha);
    double ct=cos(dh->theta), st=sin(dh->theta);
    T_out->m[0][0]=ct;    T_out->m[0][1]=-st;   T_out->m[0][2]=0.0;  T_out->m[0][3]=dh->a;
    T_out->m[1][0]=st*ca; T_out->m[1][1]=ct*ca; T_out->m[1][2]=-sa;  T_out->m[1][3]=-sa*dh->d;
    T_out->m[2][0]=st*sa; T_out->m[2][1]=ct*sa; T_out->m[2][2]=ca;   T_out->m[2][3]=ca*dh->d;
    T_out->m[3][0]=0.0;   T_out->m[3][1]=0.0;   T_out->m[3][2]=0.0;   T_out->m[3][3]=1.0;
}

/* ===== Forward Kinematics =====
 * T_0n = T_01 * T_12 * ... * T_{(n-1)n} * T_tool
 * O(n) complexity. Unique solution for given q. */
int forward_kinematics(const RobotArm *robot, RobotPose *pose) {
    if (!robot || !pose) return -5;
    Mat44 T_accum; mat44_identity(&T_accum);
    Mat44 T_joint;
    for (int i=0;i<robot->n_joints;i++) {
        DHParameter dh_i = robot->joints[i].dh;
        if (robot->joints[i].type == JOINT_REVOLUTE)
            dh_i.theta += robot->joints[i].q;
        else if (robot->joints[i].type == JOINT_PRISMATIC)
            dh_i.d += robot->joints[i].q;
        dh_transform(&dh_i, &T_joint);
        T_accum = mat44_multiply(T_accum, T_joint);
    }
    T_accum = mat44_multiply(T_accum, robot->T_tool);
    pose->position = mat44_get_translation(T_accum);
    pose->orientation = rotation_to_quat(mat44_get_rotation(T_accum));
    return 0;
}

int forward_kinematics_all_frames(const RobotArm *robot, Mat44 *T_frames, int n) {
    if (!robot || !T_frames) return -5;
    if (n > robot->n_joints) n = robot->n_joints;
    Mat44 T_accum; mat44_identity(&T_accum);
    Mat44 T_joint;
    for (int i=0;i<n;i++) {
        DHParameter dh_i = robot->joints[i].dh;
        if (robot->joints[i].type == JOINT_REVOLUTE)
            dh_i.theta += robot->joints[i].q;
        else if (robot->joints[i].type == JOINT_PRISMATIC)
            dh_i.d += robot->joints[i].q;
        dh_transform(&dh_i, &T_joint);
        T_accum = mat44_multiply(T_accum, T_joint);
        T_frames[i] = T_accum;
    }
    return 0;
}

/* ===== 2-DOF Planar IK (Analytical, L6 Canonical) =====
 * cos(q2) = (x^2+y^2 - L1^2 - L2^2) / (2*L1*L2)
 * q1 = atan2(y,x) - atan2(L2*sin(q2), L1+L2*cos(q2))
 * At most 2 solutions (elbow up/down). */
int inverse_kinematics_2dof_planar(double L1, double L2, double x, double y,
                                   int elbow_up, double *q1, double *q2) {
    double r2 = x*x + y*y;
    double L12 = L1*L1 + L2*L2;
    double cos_q2 = (r2 - L12) / (2.0*L1*L2);
    if (cos_q2 < -1.0 || cos_q2 > 1.0) return -3;
    double sin_q2 = sqrt(1.0 - cos_q2*cos_q2);
    if (elbow_up) sin_q2 = -sin_q2;
    *q2 = atan2(sin_q2, cos_q2);
    *q1 = atan2(y, x) - atan2(L2*sin_q2, L1+L2*cos_q2);
    return 0;
}

/* ===== 3-DOF Anthropomorphic IK (L6 Canonical) =====
 * Geometric decomposition: wrist position -> shoulder/elbow angles.
 * Up to 4 solutions (shoulder left/right x elbow up/down). */
int inverse_kinematics_3dof_anthropomorphic(double L1, double L2, double L3_unused,
                                            const Mat44 *T_des,
                                            double q_sol[4][3], int *n_sols) {
    Vec3 pw = {T_des->m[0][3], T_des->m[1][3], T_des->m[2][3]};
    double q1_1 = atan2(pw.y, pw.x);
    double q1_2 = atan2(-pw.y, -pw.x);
    *n_sols = 0;
    for (int sol=0; sol<2; sol++) {
        double q1 = (sol==0) ? q1_1 : q1_2;
        double r = sqrt(pw.x*pw.x + pw.y*pw.y);
        double z_off = pw.z;
        (void)L3_unused;
    double D = (r*r + z_off*z_off - L1*L1 - L2*L2) / (2.0*L1*L2);
        if (D < -1.0 || D > 1.0) continue;
        double q3_up = atan2(sqrt(1.0-D*D), D);
        double q3_dn = atan2(-sqrt(1.0-D*D), D);
        for (int e=0; e<2; e++) {
            double q3 = (e==0) ? q3_up : q3_dn;
            double beta = atan2(L2*sin(q3), L1+L2*cos(q3));
            double q2 = atan2(z_off, r) - beta;
            if (*n_sols < 4) {
                q_sol[*n_sols][0] = q1;
                q_sol[*n_sols][1] = q2;
                q_sol[*n_sols][2] = q3;
                (*n_sols)++;
            }
        }
    }
    return 0;
}

/* ===== Geometric Jacobian (L3, L5) =====
 * Column method: for revolute joint i,
 *   J_i = [z_{i-1}; z_{i-1} x (p_n - p_{i-1})]
 * For prismatic joint i,
 *   J_i = [0; z_{i-1}]
 * O(n) complexity. */
int compute_jacobian(const RobotArm *robot, Jacobian *J) {
    if (!robot || !J) return -5;
    int n = robot->n_joints;
    if (n > 12) return -6;
    J->rows = 6; J->cols = n;
    memset(J->data, 0, sizeof(J->data));

    /* Compute all link frames */
    Mat44 T_frames[12];
    forward_kinematics_all_frames(robot, T_frames, n);

    /* End-effector position (with tool transform) */
    Mat44 T_last = T_frames[n-1];
    Mat44 T_ee = mat44_multiply(T_last, robot->T_tool);
    Vec3 p_ee = mat44_get_translation(T_ee);

    for (int i=0;i<n;i++) {
        /* Get T_{0,i-1}: frame before joint i */
        Mat44 T_prev;
        if (i==0) mat44_identity(&T_prev);
        else T_prev = T_frames[i-1];

        /* z-axis of previous frame */
        Vec3 z_prev = {T_prev.m[0][2], T_prev.m[1][2], T_prev.m[2][2]};

        /* Origin of previous frame */
        Vec3 p_prev = mat44_get_translation(T_prev);

        if (robot->joints[i].type == JOINT_REVOLUTE) {
            /* Angular part: z_{i-1} */
            J->data[0][i] = z_prev.x;
            J->data[1][i] = z_prev.y;
            J->data[2][i] = z_prev.z;
            /* Linear part: z_{i-1} x (p_ee - p_{i-1}) */
            Vec3 diff = vec3_sub(p_ee, p_prev);
            Vec3 cross = vec3_cross(z_prev, diff);
            J->data[3][i] = cross.x;
            J->data[4][i] = cross.y;
            J->data[5][i] = cross.z;
        } else if (robot->joints[i].type == JOINT_PRISMATIC) {
            /* Angular part: zero */
            J->data[0][i] = 0.0; J->data[1][i] = 0.0; J->data[2][i] = 0.0;
            /* Linear part: z_{i-1} */
            J->data[3][i] = z_prev.x;
            J->data[4][i] = z_prev.y;
            J->data[5][i] = z_prev.z;
        }
    }
    return 0;
}

/* ===== Manipulability Measure (Yoshikawa 1985) =====
 * mu = sqrt(det(J*J^T)) for non-redundant, sqrt(det(J^T*J)) for redundant.
 * Frame-invariant measure of distance from singularity. */
double manipulability_measure(const Jacobian *J) {
    if (!J || J->rows<1 || J->cols<1) return 0.0;
    int m=J->rows, n=J->cols;
    /* Use product of singular values approximation via diagonal dominance */
    if (m <= n) {
        double JJt[6][6]={{0}};
        for (int i=0;i<m;i++) for (int j=0;j<m;j++)
            for (int k=0;k<n;k++) JJt[i][j]+=J->data[i][k]*J->data[j][k];
        /* Product of diagonal elements: rough but fast approximation */
        double prod=1.0;
        for (int i=0;i<m;i++) { if (JJt[i][i]<1e-16) return 0.0; prod*=JJt[i][i]; }
        return sqrt(prod);
    } else {
        double JtJ[12][12]={{0}};
        for (int i=0;i<n;i++) for (int j=0;j<n;j++)
            for (int k=0;k<m;k++) JtJ[i][j]+=J->data[k][i]*J->data[k][j];
        double prod=1.0;
        for (int i=0;i<n;i++) { if (JtJ[i][i]<1e-16) return 0.0; prod*=JtJ[i][i]; }
        return sqrt(prod);
    }
}

/* ===== Jacobian Condition Number =====
 * kappa = sigma_max / sigma_min, estimated via trace/det ratios.
 * kappa=1: perfectly isotropic; kappa->inf: singular. */
double jacobian_condition_number(const Jacobian *J) {
    if (!J || J->rows<1 || J->cols<1) return 1e16;
    int m=J->rows, n=J->cols;
    /* For 6xn Jacobian, estimate via norms */
    double frob2=0.0; /* squared Frobenius norm */
    for (int i=0;i<m;i++) for (int j=0;j<n;j++)
        frob2 += J->data[i][j]*J->data[i][j];
    double mu = manipulability_measure(J);
    if (mu < 1e-16) return 1e16;
    /* Approximate condition number: kappa ~ ||J||_F^min(m,n) / (mu^min(m,n)) */
    int k = (m<n)?m:n;
    return pow(sqrt(frob2/k), k) / mu;
}

/* ===== Pseudo-Inverse of Jacobian =====
 * J^+ = J^T * (J*J^T)^{-1}  (for n >= 6, right pseudo-inverse)
 * J^+ = (J^T*J)^{-1} * J^T  (for n <= 6, left pseudo-inverse)
 * Minimizes ||q_dot||_2 subject to v = J*q_dot. */
int jacobian_pseudo_inverse(const Jacobian *J, Jacobian *J_pinv) {
    if (!J || !J_pinv) return -5;
    int m=J->rows, n=J->cols;
    if (m<1 || n<1 || m>6 || n>12) return -6;

    if (m <= n) {
        /* Right pseudo-inverse: J^+ = J^T * (J*J^T)^{-1} */
        double JJt[6][6]={{0}};
        for (int i=0;i<m;i++) for (int j=0;j<m;j++)
            for (int k=0;k<n;k++) JJt[i][j]+=J->data[i][k]*J->data[j][k];

        /* Invert JJt */
        double JJt_inv[6][6];
        if (m==1) {
            if (fabs(JJt[0][0])<1e-12) return -1;
            JJt_inv[0][0]=1.0/JJt[0][0];
        } else {
            /* Use Gaussian elimination on JJt */
            double aug[6][12]={{0}};
            for (int i=0;i<m;i++) {
                for (int j=0;j<m;j++) aug[i][j]=JJt[i][j];
                aug[i][i+m]=1.0;
            }
            for (int col=0;col<m;col++) {
                if (fabs(aug[col][col])<1e-12) return -1;
                double piv=aug[col][col];
                for (int j=0;j<2*m;j++) aug[col][j]/=piv;
                for (int row=0;row<m;row++) {
                    if (row==col) continue;
                    double f=aug[row][col];
                    for (int j=0;j<2*m;j++) aug[row][j]-=f*aug[col][j];
                }
            }
            for (int i=0;i<m;i++) for (int j=0;j<m;j++)
                JJt_inv[i][j]=aug[i][j+m];
        }

        /* J_pinv = J^T * JJt_inv (n x m) */
        J_pinv->rows=n; J_pinv->cols=m;
        memset(J_pinv->data,0,sizeof(J_pinv->data));
        for (int i=0;i<n;i++) for (int j=0;j<m;j++)
            for (int k=0;k<m;k++) J_pinv->data[i][j]+=J->data[k][i]*JJt_inv[k][j];
    } else {
        /* Left pseudo-inverse: J^+ = (J^T*J)^{-1} * J^T */
        double JtJ[12][12]={{0}};
        for (int i=0;i<n;i++) for (int j=0;j<n;j++)
            for (int k=0;k<m;k++) JtJ[i][j]+=J->data[k][i]*J->data[k][j];

        /* Invert JtJ using Gaussian elimination */
        double aug[12][24]={{0}};
        for (int i=0;i<n;i++) {
            for (int j=0;j<n;j++) aug[i][j]=JtJ[i][j];
            aug[i][i+n]=1.0;
        }
        for (int col=0;col<n;col++) {
            if (fabs(aug[col][col])<1e-12) return -1;
            double piv=aug[col][col];
            for (int j=0;j<2*n;j++) aug[col][j]/=piv;
            for (int row=0;row<n;row++) {
                if (row==col) continue;
                double f=aug[row][col];
                for (int j=0;j<2*n;j++) aug[row][j]-=f*aug[col][j];
            }
        }
        double JtJ_inv[12][12]={{0}};
        for (int i=0;i<n;i++) for (int j=0;j<n;j++) JtJ_inv[i][j]=aug[i][j+n];

        /* J_pinv = JtJ_inv * J^T (n x m) */
        J_pinv->rows=n; J_pinv->cols=m;
        memset(J_pinv->data,0,sizeof(J_pinv->data));
        for (int i=0;i<n;i++) for (int j=0;j<m;j++)
            for (int k=0;k<n;k++) J_pinv->data[i][j]+=JtJ_inv[i][k]*J->data[j][k];
    }
    return 0;
}

/* ===== Near-Singularity Detection ===== */
int is_near_singularity(const Jacobian *J, double threshold) {
    double kappa = jacobian_condition_number(J);
    return (kappa > threshold) ? 1 : 0;
}

/* ===== Task-Space Pose Error =====
 * Computes error between desired and actual pose.
 * Position error: e_p = p_des - p_act
 * Orientation error via quaternion difference. */
static void compute_pose_error(const RobotPose *des, const RobotPose *act,
                               double error[6]) {
    error[3] = des->position.x - act->position.x;
    error[4] = des->position.y - act->position.y;
    error[5] = des->position.z - act->position.z;

    Quaternion q_act_conj = quat_conjugate(act->orientation);
    Quaternion q_err = quat_multiply(des->orientation, q_act_conj);

    double sin_half = sqrt(q_err.x*q_err.x + q_err.y*q_err.y + q_err.z*q_err.z);
    double cos_half = q_err.w;
    if (cos_half < 0.0) {
        sin_half = sqrt(q_err.x*q_err.x + q_err.y*q_err.y + q_err.z*q_err.z);
        cos_half = -cos_half;
        q_err.x = -q_err.x; q_err.y = -q_err.y; q_err.z = -q_err.z;
    }
    double angle = 2.0 * atan2(sin_half, fabs(cos_half));
    if (sin_half < 1e-12) {
        error[0] = 0.0; error[1] = 0.0; error[2] = 0.0;
    } else {
        double s = angle / sin_half;
        error[0] = s * q_err.x;
        error[1] = s * q_err.y;
        error[2] = s * q_err.z;
    }
}

static void __attribute__((unused)) update_robot_q(RobotArm *robot, const double q[12]) {
    for (int i=0;i<robot->n_joints;i++) robot->joints[i].q = q[i];
}

/* ===== Numerical Inverse Kinematics: Newton-Raphson with DLS =====
 * q_{k+1} = q_k + J^T * (J*J^T + lambda^2*I)^{-1} * e
 * DLS (Damped Least Squares) provides singularity robustness (Wampler 1986). */
int inverse_kinematics_nr(const RobotArm *robot, const RobotPose *target,
                          const double q_guess[12], double q_solution[12],
                          int max_iter, double tol, double lambda) {
    if (!robot || !target || !q_guess || !q_solution) return -5;
    int n = robot->n_joints;
    if (n < 1 || n > 12) return -6;

    RobotArm robot_work = *robot;
    for (int i=0;i<n;i++) {
        q_solution[i] = q_guess[i];
        robot_work.joints[i].q = q_guess[i];
    }

    for (int iter=0;iter<max_iter;iter++) {
        RobotPose pose_current;
        if (forward_kinematics(&robot_work, &pose_current) != 0) return -4;

        double error[6];
        compute_pose_error(target, &pose_current, error);

        double err_norm = 0.0;
        for (int i=0;i<6;i++) err_norm += error[i]*error[i];
        err_norm = sqrt(err_norm);
        if (err_norm < tol) return 0;

        Jacobian J;
        if (compute_jacobian(&robot_work, &J) != 0) return -4;

        /* Damped Least Squares: delta_q = J^T * (J*J^T + lambda^2*I)^{-1} * error */
        double JJt[6][6]={{0}};
        for (int i=0;i<6;i++) for (int j=0;j<6;j++) {
            for (int k=0;k<n;k++) JJt[i][j]+=J.data[i][k]*J.data[j][k];
            if (i==j) JJt[i][j] += lambda*lambda;
        }

        double y[6]={0};
        double A[6][7]={{0}};
        for (int i=0;i<6;i++) {
            for (int j=0;j<6;j++) A[i][j]=JJt[i][j];
            A[i][6]=error[i];
        }
        for (int col=0;col<6;col++) {
            int pivot=col; double mv=fabs(A[col][col]);
            for (int row=col+1;row<6;row++)
                if (fabs(A[row][col])>mv) { mv=fabs(A[row][col]); pivot=row; }
            if (mv<1e-12) continue;
            if (pivot!=col)
                for (int j=0;j<7;j++) { double t=A[col][j]; A[col][j]=A[pivot][j]; A[pivot][j]=t; }
            for (int row=col+1;row<6;row++) {
                double f=A[row][col]/A[col][col];
                for (int j=col;j<7;j++) A[row][j]-=f*A[col][j];
            }
        }
        for (int i=5;i>=0;i--) {
            if (fabs(A[i][i])<1e-12) continue;
            y[i]=A[i][6];
            for (int j=i+1;j<6;j++) y[i]-=A[i][j]*y[j];
            y[i]/=A[i][i];
        }

        double dq[12]={0};
        for (int i=0;i<n;i++)
            for (int k=0;k<6;k++) dq[i] += J.data[k][i] * y[k];

        double alpha = 1.0;
        for (int i=0;i<n;i++) {
            if (robot_work.joints[i].limits.has_limits) {
                double q_new = q_solution[i] + alpha*dq[i];
                if (q_new < robot_work.joints[i].limits.q_min ||
                    q_new > robot_work.joints[i].limits.q_max) { alpha = 0.5; break; }
            }
        }
        for (int i=0;i<n;i++) {
            q_solution[i] += alpha * dq[i];
            robot_work.joints[i].q = q_solution[i];
        }
    }
    return -4;
}

int verify_ik_solution(const RobotArm *robot, const double q[12],
                       const RobotPose *target, double tol) {
    RobotArm rw = *robot;
    for (int i=0;i<rw.n_joints;i++) rw.joints[i].q = q[i];
    RobotPose actual;
    if (forward_kinematics(&rw, &actual)!=0) return -5;
    double dp = vec3_distance(target->position, actual.position);
    double dot = target->orientation.w*actual.orientation.w
               + target->orientation.x*actual.orientation.x
               + target->orientation.y*actual.orientation.y
               + target->orientation.z*actual.orientation.z;
    if (dot>1.0) dot=1.0;
    if (dot<-1.0) dot=-1.0;
    double angle_err = 2.0*acos(fabs(dot));
    return (dp<tol && angle_err<tol) ? 0 : -4;
}

int check_joint_limits(const double q[12], int n, const JointLimits *limits) {
    for (int i=0;i<n;i++)
        if (limits[i].has_limits)
            if (q[i] < limits[i].q_min || q[i] > limits[i].q_max) return -2;
    return 0;
}

/* Setup 2-DOF planar arm */
void setup_2dof_planar_robot(RobotArm *robot, double L1, double L2) {
    memset(robot,0,sizeof(RobotArm));
    robot->n_joints=2; robot->n_links=2;
    strcpy(robot->name,"2-DOF Planar Arm");
    mat44_identity(&robot->T_base); mat44_identity(&robot->T_tool);
    robot->T_tool.m[0][3]=L2;
    robot->joints[0].id=0; robot->joints[0].type=JOINT_REVOLUTE;
    robot->joints[0].dh.theta=0.0;
    strcpy(robot->joints[0].name,"Shoulder");
    robot->joints[1].id=1; robot->joints[1].type=JOINT_REVOLUTE;
    robot->joints[1].dh.a=L1; robot->joints[1].dh.theta=0.0;
    strcpy(robot->joints[1].name,"Elbow");
    for (int i=0;i<2;i++) {
        robot->links[i].id=i; robot->links[i].parent_joint=&robot->joints[i];
        robot->links[i].inertia.mass=1.0;
    }
}

/* Setup 3-DOF anthropomorphic arm */
void setup_3dof_anthropomorphic_robot(RobotArm *robot, double L1, double L2, double L3) {
    memset(robot,0,sizeof(RobotArm));
    robot->n_joints=3; robot->n_links=3;
    strcpy(robot->name,"3-DOF Anthropomorphic");
    mat44_identity(&robot->T_base);
    robot->joints[0].id=0; robot->joints[0].type=JOINT_REVOLUTE;
    robot->joints[0].dh.alpha=-M_PI/2.0; robot->joints[0].dh.d=L1;
    strcpy(robot->joints[0].name,"Base");
    robot->joints[1].id=1; robot->joints[1].type=JOINT_REVOLUTE;
    robot->joints[1].dh.a=L2; strcpy(robot->joints[1].name,"Shoulder");
    robot->joints[2].id=2; robot->joints[2].type=JOINT_REVOLUTE;
    robot->joints[2].dh.a=L3; strcpy(robot->joints[2].name,"Elbow");
    for (int i=0;i<3;i++) {
        robot->links[i].id=i; robot->links[i].parent_joint=&robot->joints[i];
        robot->links[i].inertia.mass=1.0;
    }
    mat44_identity(&robot->T_tool); robot->T_tool.m[0][3]=0.1;
}

/* Setup 6-DOF industrial robot (PUMA 560-like) */
void setup_6dof_industrial_robot(RobotArm *robot) {
    memset(robot,0,sizeof(RobotArm));
    robot->n_joints=6; robot->n_links=6;
    strcpy(robot->name,"6-DOF Industrial");
    mat44_identity(&robot->T_base);
    double a[6]={0,0.432,0.02,0,0,0};
    double d[6]={0,0.149,0,0.433,0,0.056};
    double alpha[6]={-M_PI/2,0,M_PI/2,-M_PI/2,M_PI/2,0};
    for (int i=0;i<6;i++) {
        robot->joints[i].id=i; robot->joints[i].type=JOINT_REVOLUTE;
        robot->joints[i].dh.alpha=alpha[i]; robot->joints[i].dh.a=a[i];
        robot->joints[i].dh.d=d[i]; robot->joints[i].dh.theta=0.0;
        robot->links[i].id=i; robot->links[i].parent_joint=&robot->joints[i];
        robot->links[i].inertia.mass=0.5;
        sprintf(robot->joints[i].name,"Joint%d",i+1);
    }
    mat44_identity(&robot->T_tool); robot->T_tool.m[2][3]=0.1;
}
