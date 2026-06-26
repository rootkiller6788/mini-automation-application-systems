/* example_control.c - Robot Control Demo
 * Demonstrates PID, PD+gravity, and computed torque control.
 * L7 Application: Joint-space trajectory tracking. */
#include "robot_types.h"
#include "robot_math.h"
#include "robot_kinematics.h"
#include "robot_dynamics.h"
#include "robot_control.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Robot Control Demo ===\n\n");

    /* Setup a 2-DOF arm */
    RobotArm arm;
    setup_2dof_planar_robot(&arm, 1.0, 0.8);
    /* Add joint limits */
    arm.joints[0].limits.has_limits=1; arm.joints[0].limits.q_min=-M_PI; arm.joints[0].limits.q_max=M_PI;
    arm.joints[1].limits.has_limits=1; arm.joints[1].limits.q_min=-3*M_PI/4; arm.joints[1].limits.q_max=3*M_PI/4;

    /* PID Controller */
    printf("--- Independent Joint PID ---\n");
    PIDState pid[2];
    pid_init(&pid[0], 100.0, 1.0, 10.0, -50.0, 50.0);
    pid_init(&pid[1], 100.0, 1.0, 10.0, -50.0, 50.0);

    double q_actual[2]={0.0, 0.0};
    double q_des[2]={0.5, 0.3};
    double dt=0.001;
    printf("Simulating PID from (0,0) to (0.5,0.3):\n");
    for (int step=0;step<5;step++) {
        double tau0=pid_update(&pid[0], q_des[0], q_actual[0], dt);
        double tau1=pid_update(&pid[1], q_des[1], q_actual[1], dt);
        /* Simple integration */
        q_actual[0] += 0.5*tau0*dt;
        q_actual[1] += 0.5*tau1*dt;
        printf("  step %d: tau=(%.2f,%.2f) -> q=(%.4f,%.4f)\n",
               step, tau0, tau1, q_actual[0], q_actual[1]);
    }

    /* PD + Gravity Compensation */
    printf("\n--- PD + Gravity Compensation ---\n");
    double q[2]={0.2, 0.3}, q_dot[2]={0,0};
    double q_des2[2]={0.5, 0.5}, q_dot_des[2]={0,0};
    double kp[2]={200,200}, kd[2]={40,40};
    double tau[2];
    arm.joints[0].q=q[0]; arm.joints[1].q=q[1];
    if (control_pd_gravity(&arm, q, q_dot, q_des2, q_dot_des, kp, kd, tau) == 0) {
        printf("PD+Gravity torques: (%.3f, %.3f) Nm\n", tau[0], tau[1]);
    }

    /* Computed Torque */
    printf("\n--- Computed Torque Control ---\n");
    ComputedTorqueParams ctp;
    ctp.n=2; ctp.kp[0]=400; ctp.kp[1]=400; ctp.kd[0]=80; ctp.kd[1]=80;
    double q_ddot_des[2]={0,0};
    if (control_computed_torque(&arm, q, q_dot, q_des2, q_dot_des,
                                 q_ddot_des, &ctp, tau) == 0) {
        printf("Computed torque: (%.3f, %.3f) Nm\n", tau[0], tau[1]);
    }

    /* Gravity compensation only (zero-G mode) */
    printf("\n--- Gravity Compensation (Zero-G) ---\n");
    double g_only[2];
    if (control_gravity_compensation(&arm, q, g_only) == 0) {
        printf("Gravity torques: (%.3f, %.3f) Nm\n", g_only[0], g_only[1]);
    }

    return 0;
}
