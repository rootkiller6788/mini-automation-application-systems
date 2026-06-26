#include <stdio.h>
#include <string.h>
#include <math.h>
#include "vehicle_model.h"
#include "path_tracking.h"
int main(void) {
    puts("=== Lane Keeping Demo ===");
    VehicleParams vp = vehicle_params_compact_car();
    printf("Vehicle: mass=%.0f kg, wheelbase=%.1f m\n", vp.mass, vp.wheelbase);
    Path2D lane; path2d_init(&lane);
    for (int i = 0; i < 50; i++) path2d_add_waypoint(&lane, i*2.0, 0.0, 0.0, 0.0);
    VehicleState car; memset(&car, 0, sizeof(car)); car.vel.vx = 15.0;
    double steer_prev = 0.0, speed_int = 0.0;
    TrackingControllerParams params; tracking_params_default(&params);
    puts("Simulating 100 steps of lane keeping...");
    for (int t = 0; t < 100; t++) {
        VehicleControl cmd = pt_combined_controller(&vp, &car, &lane, &params, 15.0, &speed_int, &steer_prev);
        car.vel.vx = 15.0; car.delta = cmd.steer_angle;
        car.pose.x += car.vel.vx * 0.05 * cos(car.pose.theta);
        car.pose.y += car.vel.vx * 0.05 * sin(car.pose.theta);
        car.pose.theta += car.vel.vx * 0.05 * tan(car.delta) / vp.wheelbase;
        if (t % 20 == 0)
            printf("  t=%.1f: pos=(%.1f,%.2f) steer=%.2f deg\n",
                   t*0.05, car.pose.x, car.pose.y, car.delta*180/M_PI);
    }
    printf("Final: x=%.1f, y=%.2f, heading=%.1f deg\n",
           car.pose.x, car.pose.y, car.pose.theta*180/M_PI);
    puts("=== Done ===");
    return 0;
}
