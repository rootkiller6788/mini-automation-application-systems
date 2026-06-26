/**
 * ex3_esc_stability.c ? Electronic Stability Control on a curve.
 * Demonstrates ESC intervention when vehicle understeers on a tight turn.
 * SUV (2100 kg) entering a curve at 25 m/s with low front tire stiffness.
 */
#include <stdio.h>
#include <math.h>
#include "../include/automotive_control.h"
#include "../include/brake_steer_control.h"
#include "../include/vehicle_dynamics.h"

int main(void) {
    printf("=== Example 3: ESC on Highway Curve ===\n\n");
    printf("Vehicle: SUV (2100 kg), Speed: 25 m/s, Curve radius: 150 m\n");
    printf("Front tire grip reduced (Cf=60kN/rad) simulating worn tires.\n\n");

    VehicleParams vp;
    vehicle_params_init(&vp, VEHICLE_TYPE_SUV);
    ESCController esc;
    esc_init(&esc, &vp);
    esc.Cf = 60000.0; /* worn front tires */
    esc.Cr = 90000.0; /* good rear tires */

    /* Desired path: constant radius turn at R=150m */
    double R_target = 150.0;
    double Vx = 25.0;
    double mu = 0.70;

    /* Steady-state steer angle for desired path */
    double Kus = understeer_gradient(vp.mass, vp.cg_front_dist, vp.cg_rear_dist,
                                     esc.Cf, esc.Cr);
    double L = vp.cg_front_dist + vp.cg_rear_dist;
    double steer_needed = L / R_target + Kus * Vx * Vx / R_target;

    printf("Understeer gradient Kus = %.6f rad/(m/s^2)\n", Kus);
    printf("Steer angle needed for R=%.0fm: %.4f rad (%.1f deg)\n",
           R_target, steer_needed, steer_needed * 180.0 / 3.14159);
    printf("Kus > 0 => UNDERSTEER (vehicle wants to go wide)\n\n");

    /* Simulate driver applying the needed steer */
    double wz_des = esc_desired_yaw_rate(&esc, steer_needed, Vx, mu);
    printf("Desired yaw rate: %.4f rad/s\n", wz_des);

    /* Without ESC: actual yaw rate reduced due to understeer */
    double wz_actual = Vx * steer_needed / (L) * 0.7; /* 30% less due to understeer */
    printf("Actual yaw rate (no ESC): %.4f rad/s\n", wz_actual);
    printf("Yaw rate error: %.4f rad/s (UNDERSTEER detected)\n\n", wz_des - wz_actual);

    /* ESC intervention */
    esc_update(&esc, steer_needed, wz_actual, Vx, mu, 0.01);
    printf("ESC Active: %s\n", esc.esc_active ? "YES" : "NO");
    if (esc.esc_active) {
        printf("Corrective yaw moment: %.1f Nm\n", esc.corrective_yaw_moment);
        printf("Brake pressure applied:\n");
        const char* wnames[] = {"FL","FR","RL","RR"};
        int i;
        for (i = 0; i < 4; i++) {
            printf("  Wheel %s: %.1f bar\n", wnames[i], esc.brake_delta[i]);
        }
        printf("\nESC brakes inner-rear wheel to create yaw moment INTO turn.\n");
        printf("This helps the vehicle rotate and follow the driver-intended path.\n");
    }

    printf("\nKey insight: ESC detects understeer by comparing desired vs actual\n");
    printf("yaw rate, then applies differential braking to restore stability.\n");
    printf("Ref: van Zanten et al., SAE 950759 (Bosch VDC system)\n");
    return 0;
}
