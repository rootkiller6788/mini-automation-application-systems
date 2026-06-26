/**
 * @example ex_reentry_guidance.c
 * @brief Atmospheric reentry guidance (Apollo-style)
 *
 * Demonstrates Apollo entry guidance with bank-angle modulation
 * for lifting-body reentry from LEO. Uses drag profile reference
 * and bank reversal logic for crossrange control.
 *
 * Build: gcc -std=c11 -Iinclude examples/ex_reentry_guidance.c src/*.c -lm -o ex_entry
 */
#include "gnc_types.h"
#include "gnc_guidance.h"
#include "gnc_frames.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Atmospheric Reentry Guidance ===\n\n");

    entry_state_t state;
    state.altitude = 120000.0;
    state.velocity = 7800.0;
    state.flight_path_angle = -1.5 * M_PI/180.0;
    state.range_to_go = 5000000.0;
    state.crossrange = 50000.0;

    aero_data_t aero = {
        .reference_area = 12.0, .reference_length = 3.9,
        .cd0 = 1.3, .cl_alpha = 0.3,
        .cm_alpha = 0.0, .clq = 0.0, .cmq = 0.0,
        .cldelta = 0.0, .cmdelt_a = 0.0
    };

    printf("Vehicle: L/D = %.2f\n", aero.cl_alpha / aero.cd0);
    printf("Entry: %.0f km, %.1f km/s, FPA=%.1f deg\n",
           state.altitude/1000.0, state.velocity/1000.0,
           state.flight_path_angle*180.0/M_PI);
    printf("Range to target: %.0f km\n\n", state.range_to_go/1000.0);

    double dt = 1.0, t = 0.0;
    printf("--- Entry Profile ---\n");
    printf("%-8s %-10s %-8s %-8s %-10s\n",
           "Time(s)", "Alt(km)", "Vel(km/s)", "D(m/s2)", "Bank(deg)");

    for (int step = 0; step < 20 && state.altitude > 0; step++) {
        double rho = atmosphere_density_exponential(state.altitude);
        double qbar = 0.5 * rho * state.velocity * state.velocity;
        state.drag_accel = qbar * aero.reference_area * aero.cd0 / 5500.0;
        state.lift_accel = state.drag_accel * aero.cl_alpha / aero.cd0;

        double bank_cmd = guidance_apollo_entry(&state, &aero);
        double D_ref = apollo_drag_profile(state.velocity);

        if (step % 3 == 0) {
            printf("%-8.0f %-10.1f %-8.2f %-8.1f %-10.1f\n",
                   t, state.altitude/1000.0, state.velocity/1000.0,
                   state.drag_accel, bank_cmd*180.0/M_PI);
        }

        double gamma = state.flight_path_angle;
        state.altitude += state.velocity*sin(gamma)*dt;
        state.velocity -= state.drag_accel*dt;
        if (state.velocity > 0) {
            state.flight_path_angle += (state.lift_accel*cos(bank_cmd)
                / state.velocity - (1.0/state.velocity)*9.81*cos(gamma))*dt;
        }
        state.range_to_go -= state.velocity*cos(gamma)*dt;
        t += dt;
        if (state.altitude < 30000 && state.velocity < 500) break;
    }

    printf("\nFinal altitude: %.1f km\n", state.altitude/1000.0);
    printf("Final velocity: %.1f m/s\n", state.velocity);
    printf("Remaining range: %.1f km\n", state.range_to_go/1000.0);
    printf("\n=== Reentry Guidance Complete ===\n");
    return 0;
}
