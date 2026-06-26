#ifndef ROBOT_TYPES_H
#define ROBOT_TYPES_H

#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * mini-robotics-manipulation �� Core Data Types
 * L1 Definitions: DH, pose, joint, link, Jacobian, dynamics, friction
 * L3 Math Structures: SO(3), SE(3), so(3), se(3)
 * ========================================================================= */

#define ROBOT_MAX_JOINTS 12
#define ROBOT_MAX_NAME   64

typedef struct { double x, y, z; } Vec3;

typedef struct { double w[3]; double v[3]; } Vec6;

typedef struct { double m[3][3]; } Mat33;

typedef struct { double m[4][4]; } Mat44;

typedef struct { double roll, pitch, yaw; } EulerAngles;

typedef struct { double w, x, y, z; } Quaternion;

typedef struct { Vec3 axis; double angle; } AxisAngle;

typedef struct { double alpha, a, d, theta; } DHParameter;

typedef enum { JOINT_REVOLUTE=0, JOINT_PRISMATIC=1, JOINT_FIXED=2 } JointType;

typedef struct { double q_min, q_max, v_max, tau_max; int has_limits; } JointLimits;

typedef struct {
    int id; JointType type; DHParameter dh; JointLimits limits;
    double q, q_dot, tau; char name[64];
} RobotJoint;

typedef struct { double mass; Vec3 com; double inertia[3][3]; } LinkInertia;

typedef struct {
    int id; RobotJoint* parent_joint; LinkInertia inertia;
    Mat44 T_link; char name[64];
} RobotLink;

typedef struct {
    int n_joints, n_links;
    RobotJoint joints[12]; RobotLink links[12];
    Mat44 T_base, T_tool; char name[64];
} RobotArm;

typedef struct { Vec3 position; Quaternion orientation; } RobotPose;

typedef struct { Vec3 position, lin_vel, ang_vel; Quaternion orient; } RobotFrame;

typedef struct { double data[6][12]; int rows, cols; } Jacobian;

typedef struct { double data[12][12]; int n; } MassMatrix;

typedef struct { double data[12]; int n; } CoriolisVector;

typedef struct { double data[12]; int n; } GravityVector;

typedef struct { double Fv[12], Fs[12]; int n; } FrictionModel;

typedef struct { double kp, ki, kd; double integral, error_prev; double output_max, output_min; } PIDState;

typedef struct {
    MassMatrix M; CoriolisVector c; GravityVector g;
    double kp[12], kd[12]; int n;
} ComputedTorqueParams;

typedef struct { double K[6][6], D[6][6], M[6][6]; Vec3 x_des; Quaternion q_des; } ImpedanceParams;

typedef struct { double S[6], f_des[6]; ImpedanceParams imp; } HybridControlParams;

typedef struct {
    double time; double q[12], q_dot[12], q_ddot[12]; int n;
} TrajectoryWaypoint;

typedef struct { double a[6]; double t_start, t_end; } PolySegment;

typedef struct { PolySegment* segments; int n_segments, n_joints; double total_time; } PolynomialTrajectory;

typedef struct { Vec3 min, max; } WorkspaceBounds;

typedef enum {
    ROBOT_OK=0, ROBOT_ERR_SINGULARITY=-1, ROBOT_ERR_JOINT_LIMIT=-2,
    ROBOT_ERR_OUT_OF_WORKSPACE=-3, ROBOT_ERR_IK_NO_CONVERGENCE=-4,
    ROBOT_ERR_NULL_POINTER=-5, ROBOT_ERR_DIMENSION_MISMATCH=-6,
    ROBOT_ERR_MATRIX_NOT_INVERTIBLE=-7, ROBOT_ERR_NOT_IMPLEMENTED=-100
} RobotError;

#endif
