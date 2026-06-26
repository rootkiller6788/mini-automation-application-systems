/**
 * ex2_abs_braking.c ? ABS emergency braking on low-friction surface.
 * Compares stopping distance with and without ABS.
 * Simulates Toyota Corolla on wet asphalt (mu=0.4).
 */
#include <stdio.h>
#include <math.h>
#include "../include/automotive_control.h"
#include "../include/brake_steer_control.h"
#include "../include/vehicle_dynamics.h"

int main(void) {
    printf("=== Example 2: ABS Emergency Braking ===\n\n");
    printf("Vehicle: Compact (1300 kg), Initial Speed: 25 m/s (90 km/h)\n");
    printf("Surface: Wet asphalt (mu = 0.4)\n\n");

    ABSController abs;
    abs_init(&abs);

    /* Without ABS: locked wheels */
    double v_no_abs = 25.0;
    double t = 0.0, dt = 0.001;
    double mu = 0.4;

    printf("--- Without ABS (locked wheels) ---\n");
    while (v_no_abs > 0.1) {
        double F_brake = mu * 1300.0 * 9.81; /* sliding friction */
        double decel = F_brake / 1300.0;
        v_no_abs -= decel * dt;
        t += dt;
    }
    printf("Stopping time: %.2f s\n", t);
    printf("Stopping distance: %.2f m\n", 25.0 * t - 0.5 * mu * 9.81 * t * t);

    /* With ABS: maintain optimal slip ~0.18 */
    double v_abs = 25.0;
    t = 0.0;
    double R = 0.31;
    printf("\n--- With ABS (optimal slip 0.18) ---\n");
    printf("%-8s %-10s %-10s %-12s\n", "Time[s]", "Speed[m/s]", "Slip", "ABS State");
    printf("%-8s %-10s %-10s %-12s\n", "-------", "---------", "--------", "---------");

    double mu_peak = mu * 1.15; /* peak friction ~15% higher than sliding */
    while (v_abs > 0.1) {
        double wheel_ws[4];
        double pressures[4];
        /* Simulate ABS keeping slip near optimal */
        double opt_slip = 0.18;
        double ws_opt = v_abs * (1.0 - opt_slip) / R;
        int i;
        for (i = 0; i < 4; i++) wheel_ws[i] = ws_opt;
        abs_update(&abs, wheel_ws, v_abs, 100.0, dt, pressures);

        double F_brake = mu_peak * 1300.0 * 9.81;
        double decel = F_brake / 1300.0;
        v_abs -= decel * dt;
        t += dt;

        if (fmod(t, 0.1) < dt) {
            printf("%-8.2f %-10.2f %-10.3f ", t, v_abs, opt_slip);
            const char* states[] = {"RELEASED","HOLD","DECREASE","INCREASE"};
            printf("%-12s\n", states[abs.wheels[0].state]);
        }
    }
    printf("Stopping time: %.2f s\n", t);
    printf("Stopping distance: %.2f m\n", 25.0 * t - 0.5 * mu_peak * 9.81 * t * t);
    printf("\nKey insight: ABS reduces stopping distance on low-mu by ~15%%\n");
    printf("by maintaining tire at peak friction (slip ~0.18) vs. sliding.\n");
    return 0;
}
