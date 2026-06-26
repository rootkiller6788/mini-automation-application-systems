/* test_core.c - Core functionality tests for mini-robotics-manipulation
 * Tests: Vec3, Mat33, Mat44, quaternion, rotation conversions, DH, FK */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-6

static int test_count = 0, pass_count = 0;
#define TEST(name) printf("  Testing %s... ", name); test_count++
#define PASS() printf("PASS\n"); pass_count++
#define FAIL(msg) printf("FAIL: %s\n", msg)

int main(void) {
    printf("=== mini-robotics-manipulation Core Tests ===\n");

    /* Test Vec3 operations */
    TEST("vec3_add");
    { Vec3 a={1,2,3}, b={4,5,6}, c=vec3_add(a,b);
      assert(fabs(c.x-5)<TOL && fabs(c.y-7)<TOL && fabs(c.z-9)<TOL); PASS(); }

    TEST("vec3_cross");
    { Vec3 a={1,0,0}, b={0,1,0}, c=vec3_cross(a,b);
      assert(fabs(c.x)<TOL && fabs(c.y)<TOL && fabs(c.z-1)<TOL); PASS(); }

    TEST("vec3_dot");
    { Vec3 a={1,2,3}, b={4,5,6};
      assert(fabs(vec3_dot(a,b)-32.0)<TOL); PASS(); }

    TEST("vec3_norm");
    { Vec3 v={3,4,0}; assert(fabs(vec3_norm(v)-5.0)<TOL); PASS(); }

    TEST("vec3_normalize");
    { Vec3 v={3,0,0}, n=vec3_normalize(v);
      assert(fabs(n.x-1)<TOL && fabs(n.y)<TOL && fabs(n.z)<TOL); PASS(); }

    /* Test Mat33 operations */
    TEST("mat33_identity");
    { Mat33 I; mat33_identity(&I);
      assert(fabs(I.m[0][0]-1)<TOL && fabs(I.m[1][1]-1)<TOL && fabs(I.m[2][2]-1)<TOL); PASS(); }

    TEST("mat33_multiply");
    { Mat33 A={{{1,2,3},{4,5,6},{7,8,9}}}, B={{{9,8,7},{6,5,4},{3,2,1}}};
      Mat33 C=mat33_multiply(A,B);
      assert(fabs(C.m[0][0]-30)<TOL && fabs(C.m[1][1]-69)<TOL && fabs(C.m[2][2]-90)<TOL); PASS(); }

    TEST("mat33_determinant");
    { Mat33 I; mat33_identity(&I);
      assert(fabs(mat33_determinant(I)-1.0)<TOL); PASS(); }

    TEST("mat33_inverse");
    { Mat33 A={{{2,0,0},{0,3,0},{0,0,4}}}, Ai;
      mat33_inverse(A,&Ai);
      assert(fabs(Ai.m[0][0]-0.5)<TOL && fabs(Ai.m[1][1]-1.0/3.0)<TOL); PASS(); }

    /* Test Mat44 operations */
    TEST("mat44_identity");
    { Mat44 I; mat44_identity(&I);
      assert(fabs(I.m[0][0]-1)<TOL && fabs(I.m[3][3]-1)<TOL); PASS(); }

    TEST("mat44_transform_point");
    { Mat44 T; mat44_identity(&T); T.m[0][3]=5; T.m[1][3]=3;
      Vec3 p={0,0,0}, tp=mat44_transform_point(T,p);
      assert(fabs(tp.x-5)<TOL && fabs(tp.y-3)<TOL); PASS(); }

    /* Test rotation conversions */
    TEST("axis_angle_to_rotation");
    { AxisAngle aa={{0,0,1}, M_PI/2};
      Mat33 R=rotation_from_axis_angle(aa);
      assert(fabs(R.m[0][0])<TOL && fabs(R.m[0][1]+1)<TOL && fabs(R.m[1][0]-1)<TOL); PASS(); }

    TEST("euler_to_rotation");
    { EulerAngles ea={0,0,M_PI/2};
      Mat33 R=rotation_from_euler(ea);
      assert(fabs(R.m[0][1]+1)<TOL); PASS(); }

    /* Test quaternion operations */
    TEST("quat_identity");
    { Quaternion q=quat_identity();
      assert(fabs(q.w-1)<TOL && fabs(q.x)<TOL && fabs(q.y)<TOL && fabs(q.z)<TOL); PASS(); }

    TEST("quat_multiply");
    { Quaternion q1={1,0,0,0}, q2={0,1,0,0}, q=quat_multiply(q1,q2);
      assert(fabs(q.x-1)<TOL); PASS(); }

    TEST("quat_norm");
    { Quaternion q={1,0,0,0}; assert(fabs(quat_norm(q)-1)<TOL); PASS(); }

    TEST("quat_to_rotation_matrix");
    { Quaternion q=quat_identity(); Mat33 R=quat_to_rotation_matrix(q);
      assert(fabs(R.m[0][0]-1)<TOL && fabs(R.m[1][1]-1)<TOL && fabs(R.m[2][2]-1)<TOL); PASS(); }

    TEST("quat_slerp");
    { Quaternion q0={1,0,0,0}, q1={0,1,0,0};
      Quaternion q=quat_slerp(q0,q1,0.5);
      assert(fabs(q.w-0.7071)<0.01); PASS(); }

    /* Test DH and FK */
    TEST("dh_transform");
    { DHParameter dh={M_PI/2, 1.0, 0.5, M_PI/4};
      Mat44 T; dh_transform(&dh,&T);
      assert(fabs(T.m[0][3]-1.0)<TOL); PASS(); }

    TEST("2dof_planar_fk");
    { RobotArm robot; setup_2dof_planar_robot(&robot, 1.0, 1.0);
      robot.joints[0].q=0.0; robot.joints[1].q=0.0;
      RobotPose pose; forward_kinematics(&robot,&pose);
      assert(fabs(pose.position.x-2.0)<TOL && fabs(pose.position.y)<TOL); PASS(); }

    TEST("2dof_planar_ik");
    { double q1,q2;
      inverse_kinematics_2dof_planar(1.0,1.0,1.0,1.0,0,&q1,&q2);
      /* FK with these angles should give back (1,1) */
      RobotArm robot; setup_2dof_planar_robot(&robot, 1.0, 1.0);
      robot.joints[0].q=q1; robot.joints[1].q=q2;
      RobotPose pose; forward_kinematics(&robot,&pose);
      assert(fabs(pose.position.x-1.0)<0.01 && fabs(pose.position.y-1.0)<0.01); PASS(); }

    /* Test Jacobian */
    TEST("compute_jacobian_2dof");
    { RobotArm robot; setup_2dof_planar_robot(&robot, 1.0, 1.0);
      robot.joints[0].q=0.0; robot.joints[1].q=M_PI/2;
      Jacobian J; compute_jacobian(&robot,&J);
      assert(J.rows==6 && J.cols==2);
      double mu=manipulability_measure(&J);
      assert(mu>0.0); PASS(); }

    /* Test singularity detection */
    TEST("is_near_singularity");
    { RobotArm robot; setup_2dof_planar_robot(&robot,1.0,1.0);
      robot.joints[0].q=0.0; robot.joints[1].q=0.0;
      Jacobian J; compute_jacobian(&robot,&J);
      int sing=is_near_singularity(&J,1000.0);
      assert(sing==0); PASS(); }

    /* Test linear solvers */
    TEST("cholesky_solve");
    { double A[12][12]={{0}}; A[0][0]=4; A[1][1]=9; A[2][2]=16;
      double b[12]={2,3,4}, x[12]={0};
      solve_cholesky((const double(*)[12])A,3,b,x);
      assert(fabs(x[0]-0.5)<TOL && fabs(x[1]-1.0/3.0)<TOL); PASS(); }

    TEST("gaussian_elimination");
    { double A[12][12]={{0}}; A[0][0]=2; A[0][1]=1; A[1][0]=1; A[1][1]=3;
      double b[12]={5,10}, x[12]={0};
      solve_linear_system((const double(*)[12])A,2,b,x);
      assert(fabs(x[0]-1.0)<TOL && fabs(x[1]-3.0)<TOL); PASS(); }

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count==test_count) ? 0 : 1;
}
