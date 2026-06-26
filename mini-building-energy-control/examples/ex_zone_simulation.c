/**
 * @example ex_zone_simulation.c
 * @brief Single-zone building thermal simulation with weather data
 *
 * Demonstrates: BuildingEnvelope creation, thermal dynamics simulation,
 * weather-driven temperature response, comfort analysis.
 */
#include "building_model.h"
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    printf("=== Single-Zone Building Thermal Simulation ===\n\n");
    BuildingEnvelope env = ashrae140_case600();
    WeatherData weather = weather_default(15.0, 500.0);
    BuildingState state;
    int i;

    state.n_states = env.n_zones;
    state.T_zone = (double *)calloc((size_t)env.n_zones, sizeof(double));
    state.T_wall_inner = (double *)calloc((size_t)env.n_zones, sizeof(double));
    state.T_wall_outer = (double *)calloc((size_t)env.n_zones, sizeof(double));
    state.T_zone[0] = 20.0;

    double UA = zone_UA_value(env.walls, env.n_wall_elements,
                               env.windows, env.n_window_elements,
                               env.infiltration_ACH,
                               env.zones[0].volume_m3);
    printf("Zone UA = %.2f W/K\n", UA);
    printf("Zone thermal capacitance = %.2f kJ/K\n", env.zones[0].thermal_capacity);
    printf("\nTime(h)  T_zone(C)  T_out(C)\n");
    printf("--------  ---------  --------\n");

    for (i = 0; i < 24; i++) {
        double hour = (double)i;
        weather.outdoor_temp_C = 15.0 + 10.0 * sin((hour - 6.0) * 3.14159 / 12.0);
        weather.global_horizontal_Wm2 = (hour > 6 && hour < 18)
            ? 800.0 * sin((hour - 6.0) * 3.14159 / 12.0) : 0.0;

        thermal_euler_step(&state, &env, &weather, 1.0, 0.0);
        printf("  %4.1f     %7.2f     %7.2f\n",
               hour, state.T_zone[0], weather.outdoor_temp_C);
    }

    printf("\nComfort check: PMV=%.2f, PPD=%.1f%%\n",
           fanger_pmv(state.T_zone[0], state.T_zone[0], 0.1, 0.5, 1.2, 0.5),
           fanger_ppd(fanger_pmv(state.T_zone[0], state.T_zone[0], 0.1, 0.5, 1.2, 0.5)));

    free(state.T_zone); free(state.T_wall_inner); free(state.T_wall_outer);
    building_envelope_free(&env);
    printf("\nSimulation complete.\n");
    return 0;
}
