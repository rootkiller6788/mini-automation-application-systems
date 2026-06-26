/**
 * @example ex_pid_hvac_control.c
 * @brief PID temperature control for single-zone HVAC system
 *
 * Demonstrates: PID controller tuning, setpoint tracking, anti-windup,
 * zone temperature response under HVAC control.
 */
#include "building_model.h"
#include "hvac_control.h"
#include <stdio.h>

int main(void)
{
    printf("=== PID HVAC Temperature Control ===\n\n");

    /* PID controller tuned for thermal zone */
    PIDController pid;
    double Kp, Ki, Kd;
    ziegler_nichols_tuning(2.5, 1.5, &Kp, &Ki, &Kd);
    printf("ZN Tuning: Kp=%.3f, Ki=%.3f, Kd=%.3f\n", Kp, Ki, Kd);
    pid_init(&pid, Kp, Ki, Kd, 60.0, 0.0, 15.0); /* 15 kW max HVAC */
    pid_setpoint(&pid, 22.0);

    /* Simulate zone with step disturbance */
    double T_zone = 25.0;  /* initial temp above setpoint */
    double T_out = 30.0;
    double C_zone = 500.0;  /* kJ/K */
    double R_zone = 0.002;  /* K/W (UA = 500 W/K) */
    double dt = 60.0;  /* 1 minute steps */

    printf("\nTime(min)  T_zone(C)  HVAC(kW)  SP(C)\n");
    printf("---------  ---------  --------  -----\n");

    int t;
    for (t = 0; t < 120; t++) {
        double u = pid_update(&pid, T_zone);
        /* Zone dynamics: C*dT/dt = u*1000 - (T-Tout)/R */
        double Q_hvac = u * 1000.0;
        double Q_loss = (T_zone - T_out) / R_zone;
        double dTdt = (Q_hvac - Q_loss) / (C_zone * 1000.0);
        T_zone += dTdt * dt;

        if (t % 10 == 0) {
            printf("  %4d      %7.2f     %5.2f     %5.1f\n",
                   t, T_zone, u, pid.setpoint);
        }

        /* Step change in setpoint halfway through */
        if (t == 60) {
            pid_setpoint(&pid, 20.0);
            printf("  >>> Setpoint changed to 20.0 C <<<\n");
        }
    }

    printf("\nFinal temperature: %.2f C (setpoint: %.1f C)\n",
           T_zone, pid.setpoint);
    return 0;
}
