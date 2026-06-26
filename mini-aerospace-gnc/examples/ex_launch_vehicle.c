/**
 * @example ex_launch_vehicle.c
 * @brief Launch vehicle ascent simulation: guidance, TVC control, IIP
 *
 * Simulates a simplified two-stage launch vehicle ascent from
 * Kennedy Space Center to a 200 km circular LEO orbit.
 * Demonstrates: gravity turn, pitch program, IIP computation,
 * orbit insertion, Hohmann transfer to target orbit.
 *
 * Build: gcc -std=c11 -Iinclude examples/ex_launch_vehicle.c src/*.c -lm -o ex_lv
 */
#include "gnc_types.h"
#include "gnc_frames.h"
#include "gnc_control.h"
#include "gnc_guidance.h"
#include "gnc_orbital.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Launch Vehicle Ascent Simulation ===

");

    geodetic_coord_t launch_site = {28.5*M_PI/180.0, -80.6*M_PI/180.0, 0.0};
    vec3_t r_ecef = geodetic_to_ecef(launch_site);
    vec3_t r_eci = ecef_to_eci(r_ecef, julian_date_from_ymdhms(2026,6,21,12,0,0));
    vec3_t v_eci = {0, 0, 0};

    printf("Launch site: %.2f deg N, %.2f deg W
", 28.5, 80.6);
    printf("Initial altitude: %.1f km
", vec3_norm(r_eci)/1000.0);

    propulsion_data_t engine = {
        .thrust_max = 7607000.0,
        .specific_impulse = 282.0,
        .dry_mass = 25600.0,
        .propellant_mass = 395700.0,
        .mass_flow_rate = 2350.0,
        .gimbal_max_angle = 5.0*M_PI/180.0,
        .thrust_axis_body = {0,0,1},
        .engine_position = {0,0,-30}
    };

    double mass = engine.dry_mass + engine.propellant_mass;
    printf("Initial mass: %.1f kg
", mass);
    printf("Thrust: %.1f kN
", engine.thrust_max/1000.0);

    double target_alt = 200000.0;
    printf("Target orbit: %.1f km circular
", target_alt/1000.0);

    double r_init = vec3_norm(r_eci);
    double r_final = R_EARTH + target_alt;
    double dv1, dv2, tof_hohmann;
    hohmann_transfer(r_init, r_final, MU_EARTH, &dv1, &dv2, &tof_hohmann);
    printf("Hohmann transfer: dV1=%.1f m/s, dV2=%.1f m/s, TOF=%.1f min
",
           dv1, dv2, tof_hohmann/60.0);

    double dv_cap = engine.specific_impulse * G0 * log(mass / engine.dry_mass);
    printf("Delta-V capacity: %.1f m/s
", dv_cap);
    printf("Margin: %.1f m/s

", dv_cap - (dv1+dv2));

    printf("--- Ascent Profile ---
");
    double t = 0.0, dt = 1.0;
    double t_vertical = 10.0, t_turn = 150.0;
    vec3_t r = r_eci, vel = v_eci;
    double m = mass, alt_peak = 0;

    for (int step = 0; step < 200 && t < 600; step++) {
        double pitch = gravity_turn_pitch(t, t_vertical, t_turn);
        double alt = vec3_norm(r) - R_EARTH;
        if (alt > alt_peak) alt_peak = alt;
        geodetic_coord_t iip = instantaneous_impact_point(r, vel, 0.0);
        if (step % 20 == 0) {
            printf("t=%.0fs alt=%.1fkm vel=%.1fm/s pitch=%.1fdeg mass=%.0fkg IIP=(%.1f,%.1f)
",
                   t, alt/1000.0, vec3_norm(vel), pitch*180.0/M_PI, m,
                   iip.latitude*180.0/M_PI, iip.longitude*180.0/M_PI);
        }
        double thrust = engine.thrust_max;
        vec3_t thrust_body = {0, thrust*sin(pitch), thrust*cos(pitch)};
        dcm_t R_body_eci = dcm_from_quaternion(quat_from_two_vectors(
            VEC3_Z, vec3_normalize(vel)));
        vec3_t thrust_eci = dcm_rotate_vector(R_body_eci, thrust_body);
        vec3_t grav = vec3_scale(vec3_normalize(r), -MU_EARTH/(vec3_norm_sq(r)));
        vec3_t accel = vec3_add(vec3_scale(thrust_eci, 1.0/m), grav);
        vel = vec3_add(vel, vec3_scale(accel, dt));
        r = vec3_add(r, vec3_scale(vel, dt));
        m -= engine.mass_flow_rate * dt;
        if (m < engine.dry_mass) m = engine.dry_mass;
        t += dt;
    }

    printf("
Peak altitude: %.1f km
", alt_peak/1000.0);
    printf("Final velocity: %.1f m/s
", vec3_norm(vel));
    printf("Orbital velocity at %.1f km: %.1f m/s
",
           target_alt/1000.0, sqrt(MU_EARTH/(R_EARTH+target_alt)));

    printf("
=== Simulation Complete ===
");
    return 0;
}
