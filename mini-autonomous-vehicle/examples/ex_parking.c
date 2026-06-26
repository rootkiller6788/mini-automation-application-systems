#include <stdio.h>
#include <string.h>
#include <math.h>
#include "vehicle_model.h"
#include "path_planning.h"
#include "path_tracking.h"
int main(void) {
    puts("=== Parallel Parking Demo ===");
    VehicleParams vp = vehicle_params_compact_car();
    Path2D park_path;
    plan_parallel_parking(7.0, 3.0, &vp, &park_path);
    printf("Parking path: %d waypoints, length=%.1f m\n",
           park_path.num_waypoints, pp_path_length(&park_path));
    VehicleState car; memset(&car, 0, sizeof(car));
    puts("Simulating parking maneuver...");
    for (int t = 0; t < 50; t++) {
        double steer = pure_pursuit_steer(&vp, &car, &park_path, 1.5);
        car.delta = steer; car.vel.vx = 1.5;
        car.pose.x += 1.5 * 0.1 * cos(car.pose.theta);
        car.pose.y += 1.5 * 0.1 * sin(car.pose.theta);
        car.pose.theta += 1.5 * 0.1 * tan(car.delta) / vp.wheelbase;
        if (t % 10 == 0)
            printf("  t=%.1f: pos=(%.2f,%.2f) heading=%.1f deg\n",
                   t*0.1, car.pose.x, car.pose.y, car.pose.theta*180/M_PI);
    }
    printf("Final position: (%.2f, %.2f)\n", car.pose.x, car.pose.y);
    puts("=== Done ===");
    return 0;
}
