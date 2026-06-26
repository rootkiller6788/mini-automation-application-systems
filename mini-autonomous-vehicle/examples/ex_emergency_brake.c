#include <stdio.h>
#include <string.h>
#include <math.h>
#include "vehicle_model.h"
#include "trajectory_optimization.h"
#include "collision_avoidance.h"
int main(void) {
    puts("=== Emergency Brake Demo ===");
    VehicleParams vp = vehicle_params_compact_car();
    VehicleState ego; memset(&ego, 0, sizeof(ego)); ego.vel.vx = 25.0;
    printf("Initial speed: %.1f m/s (%.0f km/h)\n", ego.vel.vx, ego.vel.vx*3.6);
    Trajectory traj;
    emergency_stop_trajectory(&ego, &vp, 0.75, &traj);
    printf("Emergency stop trajectory:\n");
    printf("  Total time: %.2f s\n", trajectory_duration(&traj));
    printf("  Stopping distance: %.1f m\n", trajectory_path_length(&traj));
    double safe_d = safe_braking_distance(ego.vel.vx, 0.75, vp.max_decel);
    printf("  Safe braking distance (RSS): %.1f m\n", safe_d);
    printf("  Max deceleration: %.1f m/s^2 (%.1f g)\n", vp.max_decel, vp.max_decel/9.81);
    puts("=== Done ===");
    return 0;
}
