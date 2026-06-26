/* example_2dof_arm.c - 2-DOF Planar Arm Kinematics Demo
 * Demonstrates FK, IK, and Jacobian for a simple 2-link arm.
 * L6 Canonical System: Planar 2-DOF robot arm. */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== 2-DOF Planar Arm Kinematics Demo ===\n\n");

    /* Create 2-DOF arm with 1m links */
    RobotArm arm;
    setup_2dof_planar_robot(&arm, 1.0, 1.0);

    /* Forward kinematics at several configurations */
    double configs[][2] = {{0.0, 0.0}, {M_PI/4, 0.0}, {M_PI/2, -M_PI/4}, {M_PI/3, M_PI/6}};
    for (int i=0;i<4;i++) {
        arm.joints[0].q = configs[i][0];
        arm.joints[1].q = configs[i][1];
        RobotPose pose;
        forward_kinematics(&arm, &pose);
        printf("Config (%.2f, %.2f) -> EE position: (%.3f, %.3f, %.3f)\n",
               configs[i][0], configs[i][1],
               pose.position.x, pose.position.y, pose.position.z);
    }

    /* Inverse kinematics */
    printf("\n--- Inverse Kinematics ---\n");
    double x=1.5, y=0.5;
    double q1, q2;
    if (inverse_kinematics_2dof_planar(1.0, 1.0, x, y, 0, &q1, &q2) == 0) {
        printf("IK solution for (%.2f, %.2f): q1=%.3f, q2=%.3f\n", x, y, q1, q2);
        /* Verify by FK */
        arm.joints[0].q=q1; arm.joints[1].q=q2;
        RobotPose pose;
        forward_kinematics(&arm, &pose);
        printf("  FK verification: (%.4f, %.4f)\n", pose.position.x, pose.position.y);
    }

    /* Jacobian at a configuration */
    printf("\n--- Jacobian at (pi/4, pi/6) ---\n");
    arm.joints[0].q = M_PI/4; arm.joints[1].q = M_PI/6;
    Jacobian J;
    compute_jacobian(&arm, &J);
    printf("Jacobian (%dx%d):\n", J.rows, J.cols);
    for (int i=0;i<3;i++) {
        printf("  [% 7.4f % 7.4f]\n", J.data[i][0], J.data[i][1]);
    }
    printf("Manipulability: %.4f\n", manipulability_measure(&J));
    printf("Condition number: %.2f\n", jacobian_condition_number(&J));

    return 0;
}
