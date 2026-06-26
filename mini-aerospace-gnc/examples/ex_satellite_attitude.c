/**
 * @example ex_satellite_attitude.c
 * @brief Satellite attitude control: detumble, acquisition, pointing
 *
 * Demonstrates quaternion feedback attitude control for a LEO satellite.
 * Simulates detumbling after separation, sun acquisition, and Earth-pointing.
 *
 * Build: gcc -std=c11 -Iinclude examples/ex_satellite_attitude.c src/*.c -lm -o ex_att
 */
#include "gnc_types.h"
#include "gnc_attitude.h"
#include "gnc_control.h"
#include "gnc_frames.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Satellite Attitude Control Demo ===\n\n");

    inertia_tensor_t I = {120.0, 100.0, 80.0, 0.0, 0.0, 5.0};
    rigid_body_state_t state = rigid_body_state_zero();
    state.mass = 500.0; state.inertia = I;
    state.attitude = quat_from_axis_angle((vec3_t){0.6,0.8,0.0}, 0.5236);
    state.omega = (vec3_t){0.05, -0.07, 0.03};
    state.position = (vec3_t){R_EARTH+400000.0, 0.0, 0.0};
    state.velocity = (vec3_t){0.0, sqrt(MU_EARTH/(R_EARTH+400000.0)), 0.0};

    quaternion_t q_ref = QUAT_IDENTITY;
    double omega_n = 0.1, zeta = 0.8, dt = 0.5;
    printf("Satellite: %.0f kg, I=[%.0f,%.0f,%.0f] kg*m^2\n",
           state.mass, I.Ixx, I.Iyy, I.Izz);
    printf("Initial |omega|: %.3f deg/s, att err: %.2f deg\n",
           vec3_norm(state.omega)*180.0/M_PI,
           quat_angular_error(state.attitude, q_ref)*180.0/M_PI);

    printf("\n--- Detumbling (B-dot) ---\n");
    vec3_t b_body = {1e-5, 0, 3e-5}, b_prev = b_body;
    for (int s = 0; s < 20; s++) {
        b_body = vec3_add(b_body, vec3_cross((vec3_t){0,0,-0.001}, b_body));
        vec3_t m = control_bdot(b_body, b_prev, dt, 1e8);
        b_prev = b_body;
        att_dyn_step(&state, vec3_cross(m, b_body), dt);
    }
    printf("After detumble: |omega| = %.3f deg/s\n",
           vec3_norm(state.omega)*180.0/M_PI);

    printf("\n--- Earth-Pointing Acquisition ---\n");
    double t_total = 0.0;
    for (int s = 0; s < 60; s++) {
        q_ref = earth_pointing_attitude(state.position, state.velocity, q_ref);
        control_cmd_t cmd = control_quat_feedback(
            state.attitude, q_ref, state.omega, &I, omega_n, zeta);
        att_dyn_step(&state, cmd.torque_body, dt);
        t_total += dt;
        if (s % 15 == 0) {
            printf("t=%.1fs err=%.2f deg |w|=(%.2f,%.2f,%.2f) deg/s\n",
                   t_total, quat_angular_error(state.attitude,q_ref)*180.0/M_PI,
                   state.omega.x*180.0/M_PI, state.omega.y*180.0/M_PI,
                   state.omega.z*180.0/M_PI);
        }
    }
    printf("Final attitude error: %.3f deg\n",
           quat_angular_error(state.attitude, q_ref)*180.0/M_PI);

    printf("\n=== Demo Complete ===\n");
    return 0;
}
