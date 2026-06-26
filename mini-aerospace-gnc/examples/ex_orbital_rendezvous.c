/**
 * @example ex_orbital_rendezvous.c
 * @brief Orbital rendezvous simulation using HCW equations and glideslope
 *
 * Chaser spacecraft performs approach to target in LEO.
 * Uses LVLH relative motion, HCW propagation, terminal glideslope guidance.
 *
 * Build: gcc -std=c11 -Iinclude examples/ex_orbital_rendezvous.c src/*.c -lm -o ex_rv
 */
#include "gnc_types.h"
#include "gnc_frames.h"
#include "gnc_orbital.h"
#include "gnc_guidance.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Orbital Rendezvous Simulation ===\n\n");

    double a_target = R_EARTH + 400000.0;
    double n = sqrt(MU_EARTH/(a_target*a_target*a_target));
    double T = 2.0*M_PI/n;
    printf("Target: 400 km LEO, n=%.6f rad/s, T=%.1f min\n\n", n, T/60.0);

    vec3_t rel_pos0 = {2000.0, -10000.0, 500.0};
    vec3_t rel_vel0 = {0.0, 0.0, 0.0};
    printf("Initial LVLH: radial=%.0fm along-track=%.0fm cross-track=%.0fm\n\n",
           rel_pos0.x, rel_pos0.y, rel_pos0.z);

    printf("--- HCW Propagation (%.0f sec) ---\n", T*0.25);
    printf("%-8s %-12s %-12s %-12s\n", "Time(s)", "Radial(m)", "AlongTr(m)", "CrossTr(m)");
    vec3_t rp, rv;
    for (int i = 0; i <= 5; i++) {
        hcw_propagate(rel_pos0, rel_vel0, n, i*T*0.05, &rp, &rv);
        printf("%-8.0f %-12.1f %-12.1f %-12.1f\n",
               i*T*0.05, rp.x, rp.y, rp.z);
    }

    printf("\n--- Terminal Glideslope Guidance ---\n");
    vec3_t rp_term = {100.0, -500.0, -50.0};
    vec3_t rv_term = {0.0, 0.0, 0.0};
    vec3_t rp_ref = {0.0, -200.0, 0.0};
    for (int i = 0; i < 5; i++) {
        vec3_t a_cmd = guidance_glideslope(rp_term, rv_term, rp_ref, 0.001, 0.05, n);
        rv_term = vec3_add(rv_term, vec3_scale(a_cmd, 60.0));
        rp_term = vec3_add(rp_term, vec3_scale(rv_term, 60.0));
        printf("Step %d: range=%.1f m, speed=%.2f m/s\n",
               i, vec3_norm(rp_term), vec3_norm(rv_term));
    }
    printf("\n=== Rendezvous Demo Complete ===\n");
    return 0;
}
