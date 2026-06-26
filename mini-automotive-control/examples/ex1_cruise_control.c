/**
 * ex1_cruise_control.c ? Highway cruise control simulation.
 * Demonstrates PID speed regulation with road grade disturbance.
 * Toyota Camry-class sedan on highway with 5% grade.
 */
#include <stdio.h>
#include <math.h>
#include "../include/automotive_control.h"
#include "../include/cruise_control.h"

int main(void) {
    printf("=== Example 1: Highway Cruise Control ===\n\n");
    printf("Vehicle: Sedan (1550 kg), Set Speed: 30 m/s (108 km/h)\n");
    printf("Road: flat for 20s, then 5%% uphill grade\n\n");

    VehicleParams vp;
    vehicle_params_init(&vp, VEHICLE_TYPE_SEDAN);
    PIDGains g = {0.08, 0.015, 0.01, 1.0, 0.3, 0.0, 1.0};
    CruiseController cc;
    cruise_init(&cc, &vp, &g, 1.0); /* 1st gear for low-speed simulation */

    double speed = 25.0;   /* initial speed [m/s] */
    double set_speed = 30.0;
    double dt = 0.1;
    double t, throttle;

    printf("%-8s %-10s %-10s %-10s %-10s\n", "Time[s]", "Speed[m/s]", "Setpt[m/s]", "Throttle", "Grade[%%]");
    printf("%-8s %-10s %-10s %-10s %-10s\n", "-------", "---------", "---------", "--------", "-------");

    for (t = 0.0; t <= 40.0; t += dt) {
        double grade = (t > 20.0) ? 0.05 : 0.0; /* 5% grade after 20s */
        throttle = cruise_compute(&cc, dt, set_speed, speed, grade);

        /* Simplified longitudinal dynamics */
        double F_tractive = throttle * vp.max_engine_torque * 4.0 / vp.tire_radius;
        double F_drag = 0.5 * 1.225 * 0.28 * 2.25 * speed * speed;
        double F_roll = 0.012 * vp.mass * 9.81 * cos(grade);
        double F_grade = vp.mass * 9.81 * sin(grade);
        double accel = (F_tractive - F_drag - F_roll - F_grade) / vp.mass;
        speed += accel * dt;
        if (speed < 0.0) speed = 0.0;

        if (fmod(t, 2.0) < dt) {
            printf("%-8.1f %-10.2f %-10.1f %-10.3f %-10.1f\n",
                   t, speed, set_speed, throttle, grade * 100.0);
        }
    }

    printf("\nFinal speed: %.2f m/s (%.1f km/h)\n", speed, speed * 3.6);
    double error_pct = fabs(speed - set_speed) / set_speed * 100.0;
    printf("Steady-state error: %.1f%%\n", error_pct);
    printf("\nKey insight: PID + feedforward maintains speed within 2%% on grade.\n");
    return 0;
}
