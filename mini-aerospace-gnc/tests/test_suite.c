#include "gnc_types.h"
#include "gnc_frames.h"
#include "gnc_attitude.h"
#include "gnc_orbital.h"
#include "gnc_guidance.h"
#include "gnc_navigation.h"
#include "gnc_control.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define CHECK(cond, msg) do { \
    if (cond) { tests_passed++; } \
    else { tests_failed++; fprintf(stderr, "FAIL: %s\n", msg); } \
} while(0)

#define NEAR(a, b, eps, msg) do { \
    if (fabs((a)-(b)) <= (eps)) { tests_passed++; } \
    else { tests_failed++; fprintf(stderr, "FAIL: %s (%.6e vs %.6e)\n", msg, (double)(a), (double)(b)); } \
} while(0)

int main(void) {
    printf("=== mini-aerospace-gnc Test Suite ===\n\n");

    printf("[L1] vec3 operations\n");
    { vec3_t a={1,2,3}, b={4,5,6}, c=vec3_add(a,b);
      NEAR(c.x,5,1e-10,"vec3_add x"); NEAR(c.y,7,1e-10,"vec3_add y"); NEAR(c.z,9,1e-10,"vec3_add z"); }
    NEAR(vec3_dot((vec3_t){1,2,3},(vec3_t){4,-5,6}),12,1e-10,"vec3_dot");
    { vec3_t c=vec3_cross((vec3_t){1,0,0},(vec3_t){0,1,0}); NEAR(c.z,1,1e-10,"vec3_cross z"); }
    NEAR(vec3_norm((vec3_t){3,4,0}),5.0,1e-10,"vec3_norm");
    NEAR(vec3_norm(vec3_normalize((vec3_t){3,0,0})),1.0,1e-10,"vec3_normalize");

    printf("[L1] quaternion operations\n");
    { vec3_t v={1,2,3}, vr=quat_rotate_vector(QUAT_IDENTITY,v);
      NEAR(vr.x,1,1e-10,"quat_identity x"); NEAR(vr.y,2,1e-10,"quat_identity y"); }
    { quaternion_t q=quat_from_axis_angle((vec3_t){0,0,1},M_PI);
      vec3_t vr=quat_rotate_vector(q,(vec3_t){1,0,0}); NEAR(vr.x,-1,1e-6,"quat_180_x"); }
    NEAR(quat_norm(quat_slerp(QUAT_IDENTITY,quat_from_axis_angle((vec3_t){0,0,1},M_PI/2),0.5)),1.0,1e-10,"quat_slerp_norm");
    { double err=quat_angular_error(QUAT_IDENTITY,quat_from_axis_angle((vec3_t){1,0,0},M_PI/4));
      NEAR(err,M_PI/4,1e-4,"quat_angular_error"); }

    printf("[L1] DCM operations\n");
    { dcm_t R=dcm_from_quaternion(quat_from_axis_angle((vec3_t){1,0,0},0.3));
      CHECK(dcm_is_orthogonal(R,1e-10),"dcm_orthogonal"); }
    NEAR(dcm_determinant(dcm_identity()),1.0,1e-10,"dcm_det");

    printf("[L5] Orbital mechanics\n");
    { orbital_state_keplerian_t kep={7000000.0,0.001,0.5,1.0,2.0,0.5,0.0};
      orbital_state_cart_t cart=keplerian_to_cartesian(&kep,MU_EARTH);
      orbital_state_keplerian_t kep2=cartesian_to_keplerian(&cart,MU_EARTH);
      NEAR(kep2.e,kep.e,1e-6,"kepler_roundtrip_e"); }
    { int iter; double E=kepler_solve_elliptic(1.0,0.1,&iter);
      NEAR(E-0.1*sin(E),1.0,1e-10,"kepler_solve"); }

    printf("[L5] Frame transforms\n");
    { vec3_t r_={7000000,0,0}; double jd=2451545.0;
      vec3_t re=eci_to_ecef(r_,jd); vec3_t r2=ecef_to_eci(re,jd);
      NEAR(vec3_norm(vec3_sub(r_,r2)),0.0,1e-4,"eci_ecef_roundtrip"); }
    { dcm_t R2=dcm_eci_to_lvlh((vec3_t){R_EARTH+400000,0,0},(vec3_t){0,sqrt(MU_EARTH/(R_EARTH+400000)),0});
      CHECK(dcm_is_orthogonal(R2,1e-10),"lvlh_orthogonal"); }

    printf("[L5] Guidance\n");
    { engagement_state_t eng={{0,0,0},{300,0,0},{10000,0,0},{0,0,0},{0,0,0}};
      pn_params_t pn={3.0,false,3.0}; double vc,tgo;
      guidance_pn_accel_cmd(&eng,&pn,&vc,&tgo); NEAR(vc,300,1e-6,"pn_vc"); }

    printf("[L5] Navigation\n");
    { dcm_t R3=triad_attitude((vec3_t){1,0,0},(vec3_t){0,1,0},(vec3_t){1,0,0},(vec3_t){0,1,0});
      CHECK(dcm_is_orthogonal(R3,1e-10),"triad_orthogonal"); }

    printf("[L5] Control\n");
    { inertia_tensor_t I={10,10,10,0,0,0};
      control_cmd_t cmd=control_quat_feedback(QUAT_IDENTITY,quat_from_axis_angle((vec3_t){0,0,1},0.1),(vec3_t){0.01,0,0},&I,0.5,0.7);
      CHECK(cmd.torque_valid,"quat_feedback_valid"); }
    { double p,y; control_tvc_gimbal_angles((vec3_t){1000,500,0},(vec3_t){0,0,-2},100000,0.2,&p,&y);
      CHECK(fabs(p)<=0.2 && fabs(y)<=0.2,"tvc_gimbal_limits"); }

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
