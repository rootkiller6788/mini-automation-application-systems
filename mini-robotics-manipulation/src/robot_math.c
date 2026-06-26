/* robot_math.c - Linear Algebra for Robotics. L3: SO(3)/SE(3)/so(3). L5: Cholesky, solvers. */
#include "robot_types.h"
#include <math.h>
#include <string.h>
#include <stdio.h>


Vec3 vec3_add(Vec3 a, Vec3 b) { Vec3 r={a.x+b.x,a.y+b.y,a.z+b.z}; return r; }
Vec3 vec3_sub(Vec3 a, Vec3 b) { Vec3 r={a.x-b.x,a.y-b.y,a.z-b.z}; return r; }
Vec3 vec3_scale(Vec3 v, double s) { Vec3 r={v.x*s,v.y*s,v.z*s}; return r; }
double vec3_dot(Vec3 a, Vec3 b) { return a.x*b.x+a.y*b.y+a.z*b.z; }

Vec3 vec3_cross(Vec3 a, Vec3 b) {
    Vec3 r; r.x=a.y*b.z-a.z*b.y; r.y=a.z*b.x-a.x*b.z; r.z=a.x*b.y-a.y*b.x; return r;
}

double vec3_norm(Vec3 v) { return sqrt(v.x*v.x+v.y*v.y+v.z*v.z); }

Vec3 vec3_normalize(Vec3 v) {
    double n=vec3_norm(v);
    if (n<1e-12) { Vec3 z={0,0,0}; return z; }
    Vec3 r={v.x/n,v.y/n,v.z/n}; return r;
}

Vec3 vec3_lerp(Vec3 a, Vec3 b, double t) {
    Vec3 r={a.x+t*(b.x-a.x),a.y+t*(b.y-a.y),a.z+t*(b.z-a.z)}; return r;
}

double vec3_distance(Vec3 a, Vec3 b) {
    double dx=a.x-b.x,dy=a.y-b.y,dz=a.z-b.z;
    return sqrt(dx*dx+dy*dy+dz*dz);
}

/* ---- Mat33 ---- */
void mat33_zero(Mat33 *M) { memset(M->m,0,sizeof(M->m)); }

void mat33_identity(Mat33 *M) {
    mat33_zero(M); M->m[0][0]=1.0; M->m[1][1]=1.0; M->m[2][2]=1.0;
}

Mat33 mat33_multiply(Mat33 A, Mat33 B) {
    Mat33 C;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
        C.m[i][j]=0.0;
        for (int k=0;k<3;k++) C.m[i][j]+=A.m[i][k]*B.m[k][j];
    }
    return C;
}

Vec3 mat33_vec3_multiply(Mat33 M, Vec3 v) {
    Vec3 r;
    r.x=M.m[0][0]*v.x+M.m[0][1]*v.y+M.m[0][2]*v.z;
    r.y=M.m[1][0]*v.x+M.m[1][1]*v.y+M.m[1][2]*v.z;
    r.z=M.m[2][0]*v.x+M.m[2][1]*v.y+M.m[2][2]*v.z;
    return r;
}

Mat33 mat33_transpose(Mat33 A) {
    Mat33 B;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) B.m[i][j]=A.m[j][i];
    return B;
}

double mat33_determinant(Mat33 M) {
    return M.m[0][0]*(M.m[1][1]*M.m[2][2]-M.m[1][2]*M.m[2][1])
          -M.m[0][1]*(M.m[1][0]*M.m[2][2]-M.m[1][2]*M.m[2][0])
          +M.m[0][2]*(M.m[1][0]*M.m[2][1]-M.m[1][1]*M.m[2][0]);
}

int mat33_inverse(Mat33 A, Mat33 *Ai) {
    double det=mat33_determinant(A);
    if (fabs(det)<1e-12) return -7;
    double id=1.0/det;
    Ai->m[0][0]=(A.m[1][1]*A.m[2][2]-A.m[1][2]*A.m[2][1])*id;
    Ai->m[0][1]=(A.m[0][2]*A.m[2][1]-A.m[0][1]*A.m[2][2])*id;
    Ai->m[0][2]=(A.m[0][1]*A.m[1][2]-A.m[0][2]*A.m[1][1])*id;
    Ai->m[1][0]=(A.m[1][2]*A.m[2][0]-A.m[1][0]*A.m[2][2])*id;
    Ai->m[1][1]=(A.m[0][0]*A.m[2][2]-A.m[0][2]*A.m[2][0])*id;
    Ai->m[1][2]=(A.m[0][2]*A.m[1][0]-A.m[0][0]*A.m[1][2])*id;
    Ai->m[2][0]=(A.m[1][0]*A.m[2][1]-A.m[1][1]*A.m[2][0])*id;
    Ai->m[2][1]=(A.m[0][1]*A.m[2][0]-A.m[0][0]*A.m[2][1])*id;
    Ai->m[2][2]=(A.m[0][0]*A.m[1][1]-A.m[0][1]*A.m[1][0])*id;
    return 0;
}

Mat33 mat33_skew(Vec3 v) {
    Mat33 S; mat33_zero(&S);
    S.m[0][1]=-v.z; S.m[0][2]=v.y;
    S.m[1][0]=v.z;  S.m[1][2]=-v.x;
    S.m[2][0]=-v.y; S.m[2][1]=v.x;
    return S;
}

Mat33 mat33_add(Mat33 A, Mat33 B) {
    Mat33 C;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) C.m[i][j]=A.m[i][j]+B.m[i][j];
    return C;
}

Mat33 mat33_scale(Mat33 A, double s) {
    Mat33 C;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) C.m[i][j]=A.m[i][j]*s;
    return C;
}

/* ---- Mat44 SE(3) ---- */
void mat44_identity(Mat44 *T) {
    memset(T->m,0,sizeof(T->m));
    T->m[0][0]=1.0; T->m[1][1]=1.0; T->m[2][2]=1.0; T->m[3][3]=1.0;
}

Mat44 mat44_multiply(Mat44 A, Mat44 B) {
    Mat44 C; memset(&C,0,sizeof(C));
    for (int i=0;i<4;i++) for (int j=0;j<4;j++)
        for (int k=0;k<4;k++) C.m[i][j]+=A.m[i][k]*B.m[k][j];
    return C;
}

Vec3 mat44_transform_point(Mat44 T, Vec3 p) {
    double x=T.m[0][0]*p.x+T.m[0][1]*p.y+T.m[0][2]*p.z+T.m[0][3];
    double y=T.m[1][0]*p.x+T.m[1][1]*p.y+T.m[1][2]*p.z+T.m[1][3];
    double z=T.m[2][0]*p.x+T.m[2][1]*p.y+T.m[2][2]*p.z+T.m[2][3];
    double w=T.m[3][0]*p.x+T.m[3][1]*p.y+T.m[3][2]*p.z+T.m[3][3];
    Vec3 r={x/w,y/w,z/w}; return r;
}

int mat44_inverse(Mat44 T, Mat44 *Ti) {
    Mat33 R;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) R.m[i][j]=T.m[i][j];
    Mat33 Rt=mat33_transpose(R);
    Vec3 p={T.m[0][3],T.m[1][3],T.m[2][3]};
    Vec3 nRp=mat33_vec3_multiply(Rt,p);
    nRp.x=-nRp.x; nRp.y=-nRp.y; nRp.z=-nRp.z;
    mat44_identity(Ti);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) Ti->m[i][j]=Rt.m[i][j];
    Ti->m[0][3]=nRp.x; Ti->m[1][3]=nRp.y; Ti->m[2][3]=nRp.z;
    return 0;
}

Mat33 mat44_get_rotation(Mat44 T) {
    Mat33 R;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) R.m[i][j]=T.m[i][j];
    return R;
}

Vec3 mat44_get_translation(Mat44 T) {
    Vec3 p={T.m[0][3],T.m[1][3],T.m[2][3]}; return p;
}

Mat44 mat44_from_rt(Mat33 R, Vec3 p) {
    Mat44 T; mat44_identity(&T);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) T.m[i][j]=R.m[i][j];
    T.m[0][3]=p.x; T.m[1][3]=p.y; T.m[2][3]=p.z;
    return T;
}

/* ---- Rotation Conversions (L3 Math Structures) ---- */
Mat33 rotation_from_axis_angle(AxisAngle aa) {
    Mat33 K=mat33_skew(aa.axis);
    Mat33 K2=mat33_multiply(K,K);
    double st=sin(aa.angle), vt=1.0-cos(aa.angle);
    Mat33 R;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++)
        R.m[i][j]=(i==j?1.0:0.0)+st*K.m[i][j]+vt*K2.m[i][j];
    return R;
}

AxisAngle rotation_to_axis_angle(Mat33 R) {
    AxisAngle aa;
    double tr=R.m[0][0]+R.m[1][1]+R.m[2][2];
    double ct=(tr-1.0)/2.0;
    if (ct>1.0) ct=1.0;
    if (ct<-1.0) ct=-1.0;
    aa.angle=acos(ct);
    if (aa.angle<1e-10) {
        aa.axis.x=1.0; aa.axis.y=0.0; aa.axis.z=0.0;
    } else if (fabs(aa.angle-M_PI)<1e-10) {
        aa.axis.x=sqrt((R.m[0][0]+1.0)/2.0);
        aa.axis.y=sqrt((R.m[1][1]+1.0)/2.0);
        aa.axis.z=sqrt((R.m[2][2]+1.0)/2.0);
    } else {
        double s=0.5/sin(aa.angle);
        aa.axis.x=s*(R.m[2][1]-R.m[1][2]);
        aa.axis.y=s*(R.m[0][2]-R.m[2][0]);
        aa.axis.z=s*(R.m[1][0]-R.m[0][1]);
        double n=sqrt(aa.axis.x*aa.axis.x+aa.axis.y*aa.axis.y+aa.axis.z*aa.axis.z);
        aa.axis.x/=n; aa.axis.y/=n; aa.axis.z/=n;
    }
    return aa;
}

Mat33 rotation_from_euler(EulerAngles ea) {
    double cr=cos(ea.roll),sr=sin(ea.roll);
    double cp=cos(ea.pitch),sp=sin(ea.pitch);
    double cy=cos(ea.yaw),sy=sin(ea.yaw);
    Mat33 R;
    R.m[0][0]=cy*cp; R.m[0][1]=cy*sp*sr-sy*cr; R.m[0][2]=cy*sp*cr+sy*sr;
    R.m[1][0]=sy*cp; R.m[1][1]=sy*sp*sr+cy*cr; R.m[1][2]=sy*sp*cr-cy*sr;
    R.m[2][0]=-sp;   R.m[2][1]=cp*sr;           R.m[2][2]=cp*cr;
    return R;
}

int rotation_to_euler(Mat33 R, EulerAngles *ea) {
    double sp=-R.m[2][0];
    if (sp>1.0) sp=1.0;
    if (sp<-1.0) sp=-1.0;
    ea->pitch=asin(sp);
    if (fabs(fabs(ea->pitch)-M_PI/2.0)<1e-6) {
        ea->roll=0.0; ea->yaw=atan2(R.m[0][1],R.m[0][2]);
        return -1;
    }
    double cp=cos(ea->pitch);
    ea->roll=atan2(R.m[2][1]/cp,R.m[2][2]/cp);
    ea->yaw=atan2(R.m[1][0]/cp,R.m[0][0]/cp);
    return 0;
}

/* ---- Quaternion Operations ---- */
Quaternion quat_identity(void) {
    Quaternion q={1.0,0.0,0.0,0.0}; return q;
}

Quaternion quat_from_axis_angle(AxisAngle aa) {
    double h=aa.angle*0.5,s=sin(h);
    Quaternion q={cos(h),aa.axis.x*s,aa.axis.y*s,aa.axis.z*s};
    return q;
}

Quaternion quat_multiply(Quaternion q1, Quaternion q2) {
    Quaternion r;
    r.w=q1.w*q2.w-q1.x*q2.x-q1.y*q2.y-q1.z*q2.z;
    r.x=q1.w*q2.x+q1.x*q2.w+q1.y*q2.z-q1.z*q2.y;
    r.y=q1.w*q2.y-q1.x*q2.z+q1.y*q2.w+q1.z*q2.x;
    r.z=q1.w*q2.z+q1.x*q2.y-q1.y*q2.x+q1.z*q2.w;
    return r;
}

Quaternion quat_conjugate(Quaternion q) {
    Quaternion r={q.w,-q.x,-q.y,-q.z}; return r;
}

double quat_norm(Quaternion q) {
    return sqrt(q.w*q.w+q.x*q.x+q.y*q.y+q.z*q.z);
}

Quaternion quat_normalize(Quaternion q) {
    double n=quat_norm(q);
    if (n<1e-12) return quat_identity();
    Quaternion r={q.w/n,q.x/n,q.y/n,q.z/n}; return r;
}

Mat33 quat_to_rotation_matrix(Quaternion q) {
    Mat33 R;
    double xx=q.x*q.x,yy=q.y*q.y,zz=q.z*q.z;
    double xy=q.x*q.y,xz=q.x*q.z,yz=q.y*q.z;
    double wx=q.w*q.x,wy=q.w*q.y,wz=q.w*q.z;
    R.m[0][0]=1.0-2.0*(yy+zz); R.m[0][1]=2.0*(xy-wz);     R.m[0][2]=2.0*(xz+wy);
    R.m[1][0]=2.0*(xy+wz);     R.m[1][1]=1.0-2.0*(xx+zz); R.m[1][2]=2.0*(yz-wx);
    R.m[2][0]=2.0*(xz-wy);     R.m[2][1]=2.0*(yz+wx);     R.m[2][2]=1.0-2.0*(xx+yy);
    return R;
}

Quaternion rotation_to_quat(Mat33 R) {
    Quaternion q;
    double tr=R.m[0][0]+R.m[1][1]+R.m[2][2];
    if (tr>0.0) {
        double s=sqrt(tr+1.0)*2.0;
        q.w=0.25*s; q.x=(R.m[2][1]-R.m[1][2])/s;
        q.y=(R.m[0][2]-R.m[2][0])/s; q.z=(R.m[1][0]-R.m[0][1])/s;
    } else if (R.m[0][0]>R.m[1][1]&&R.m[0][0]>R.m[2][2]) {
        double s=sqrt(1.0+R.m[0][0]-R.m[1][1]-R.m[2][2])*2.0;
        q.w=(R.m[2][1]-R.m[1][2])/s; q.x=0.25*s;
        q.y=(R.m[0][1]+R.m[1][0])/s; q.z=(R.m[0][2]+R.m[2][0])/s;
    } else if (R.m[1][1]>R.m[2][2]) {
        double s=sqrt(1.0+R.m[1][1]-R.m[0][0]-R.m[2][2])*2.0;
        q.w=(R.m[0][2]-R.m[2][0])/s; q.x=(R.m[0][1]+R.m[1][0])/s;
        q.y=0.25*s; q.z=(R.m[1][2]+R.m[2][1])/s;
    } else {
        double s=sqrt(1.0+R.m[2][2]-R.m[0][0]-R.m[1][1])*2.0;
        q.w=(R.m[1][0]-R.m[0][1])/s; q.x=(R.m[0][2]+R.m[2][0])/s;
        q.y=(R.m[1][2]+R.m[2][1])/s; q.z=0.25*s;
    }
    return quat_normalize(q);
}

Vec3 quat_rotate_vector(Quaternion q, Vec3 v) {
    Quaternion qv={0.0,v.x,v.y,v.z};
    Quaternion r=quat_multiply(quat_multiply(q,qv),quat_conjugate(q));
    Vec3 out={r.x,r.y,r.z}; return out;
}

/* SLERP: constant-speed interpolation on S^3 */
Quaternion quat_slerp(Quaternion q0, Quaternion q1, double t) {
    double co=q0.w*q1.w+q0.x*q1.x+q0.y*q1.y+q0.z*q1.z;
    Quaternion q1m=q1;
    if (co<0.0) { q1m.w=-q1.w; q1m.x=-q1.x; q1m.y=-q1.y; q1m.z=-q1.z; co=-co; }
    if (co>1.0) co=1.0;
    double om=acos(co), so=sin(om);
    if (so<1e-6) {
        double t1=1.0-t;
        Quaternion q={t1*q0.w+t*q1m.w,t1*q0.x+t*q1m.x,t1*q0.y+t*q1m.y,t1*q0.z+t*q1m.z};
        return quat_normalize(q);
    }
    double s0=sin((1.0-t)*om)/so, s1=sin(t*om)/so;
    Quaternion q={s0*q0.w+s1*q1m.w,s0*q0.x+s1*q1m.x,s0*q0.y+s1*q1m.y,s0*q0.z+s1*q1m.z};
    return quat_normalize(q);
}

/* ---- Linear System Solvers (L5 Computational Methods) ---- */

int cholesky_decompose(const double A[12][12], int n, double L[12][12]) {
    memset(L,0,12*12*sizeof(double));
    for (int j=0;j<n;j++) {
        double sum=0.0;
        for (int k=0;k<j;k++) sum+=L[j][k]*L[j][k];
        double diag=A[j][j]-sum;
        if (diag<=1e-12) return -7;
        L[j][j]=sqrt(diag);
        for (int i=j+1;i<n;i++) {
            sum=0.0;
            for (int k=0;k<j;k++) sum+=L[i][k]*L[j][k];
            L[i][j]=(A[i][j]-sum)/L[j][j];
        }
    }
    return 0;
}

void forward_substitution(const double L[12][12], int n,
                          const double b[12], double y[12]) {
    for (int i=0;i<n;i++) {
        double sum=0.0;
        for (int j=0;j<i;j++) sum+=L[i][j]*y[j];
        y[i]=(b[i]-sum)/L[i][i];
    }
}

void back_substitution(const double U[12][12], int n,
                       const double y[12], double x[12]) {
    for (int i=n-1;i>=0;i--) {
        double sum=0.0;
        for (int j=i+1;j<n;j++) sum+=U[i][j]*x[j];
        x[i]=(y[i]-sum)/U[i][i];
    }
}

int solve_cholesky(const double A[12][12], int n,
                   const double b[12], double x[12]) {
    double L[12][12], Lt[12][12], y[12];
    if (cholesky_decompose(A,n,L)!=0) return -7;
    forward_substitution((const double(*)[12])L,n,b,y);
    for (int i=0;i<n;i++) for (int j=0;j<n;j++) Lt[i][j]=L[j][i];
    back_substitution((const double(*)[12])Lt,n,y,x);
    return 0;
}

int solve_linear_system(const double A[12][12], int n,
                        const double b[12], double x[12]) {
    double aug[12][13];
    for (int i=0;i<n;i++) {
        for (int j=0;j<n;j++) aug[i][j]=A[i][j];
        aug[i][n]=b[i];
    }
    for (int col=0;col<n;col++) {
        int pivot=col; double mv=fabs(aug[col][col]);
        for (int row=col+1;row<n;row++)
            if (fabs(aug[row][col])>mv) { mv=fabs(aug[row][col]); pivot=row; }
        if (mv<1e-12) return -7;
        if (pivot!=col)
            for (int j=0;j<=n;j++) {
                double t=aug[col][j]; aug[col][j]=aug[pivot][j]; aug[pivot][j]=t;
            }
        for (int row=col+1;row<n;row++) {
            double f=aug[row][col]/aug[col][col];
            for (int j=col;j<=n;j++) aug[row][j]-=f*aug[col][j];
        }
    }
    for (int i=n-1;i>=0;i--) {
        x[i]=aug[i][n];
        for (int j=i+1;j<n;j++) x[i]-=aug[i][j]*x[j];
        x[i]/=aug[i][i];
    }
    return 0;
}

void symmetric_eigenvalues_3x3(const double M[3][3], double e[3]) {
    double m11=M[0][0],m12=M[0][1],m13=M[0][2];
    double m22=M[1][1],m23=M[1][2],m33=M[2][2];
    double p=m11+m22+m33;
    double q=m12*m12+m13*m13+m23*m23-m11*m22-m11*m33-m22*m33;
    double r=m11*m22*m33+2.0*m12*m13*m23-m11*m23*m23-m22*m13*m13-m33*m12*m12;
    double p3=p/3.0,pp=q-3.0*p3*p3,qq=r-p3*q+2.0*p3*p3*p3;
    double disc=qq*qq/4.0+pp*pp*pp/27.0;
    double t1,t2,t3;
    if (disc>=0.0) {
        double A=cbrt(-qq/2.0+sqrt(disc)),B=cbrt(-qq/2.0-sqrt(disc));
        t1=A+B; t2=A+B; t3=A+B;
    } else {
        double phi=acos(-qq/(2.0*sqrt(-pp*pp*pp/27.0)));
        double rm=2.0*sqrt(-pp/3.0);
        t1=rm*cos(phi/3.0); t2=rm*cos((phi+2.0*M_PI)/3.0);
        t3=rm*cos((phi+4.0*M_PI)/3.0);
    }
    e[0]=t1+p3; e[1]=t2+p3; e[2]=t3+p3;
    for (int i=0;i<2;i++)
        for (int j=i+1;j<3;j++)
            if (e[i]>e[j]) { double t=e[i]; e[i]=e[j]; e[j]=t; }
}

/* ---- Numerical Utilities ---- */
double sign_func(double x) { return (x>=0.0)?1.0:-1.0; }
double clamp_func(double x, double mn, double mx) {
    if (x<mn) return mn;
    if (x>mx) return mx;
    return x;
}
double wrap_angle(double angle) {
    while (angle>M_PI) angle-=2.0*M_PI;
    while (angle<-M_PI) angle+=2.0*M_PI;
    return angle;
}
void mat44_print(const char *label, Mat44 T) {
    printf("%s:\n",label);
    for (int i=0;i<4;i++)
        printf("  [% 8.4f % 8.4f % 8.4f % 8.4f]\n",
               T.m[i][0],T.m[i][1],T.m[i][2],T.m[i][3]);
}
void vec3_print(const char *label, Vec3 v) {
    printf("%s: [% 8.4f, % 8.4f, % 8.4f]\n",label,v.x,v.y,v.z);
}
