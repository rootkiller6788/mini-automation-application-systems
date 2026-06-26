#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "vehicle_model.h"
#include "path_planning.h"
#include "path_tracking.h"
#include "state_estimation.h"
#include "trajectory_optimization.h"
#include "collision_avoidance.h"

static int tests = 0, passed = 0;
#define T(s) do { tests++; printf("  TEST: %s ... ", s); } while(0)
#define PASS() do { passed++; puts("PASS"); } while(0)
#define FAIL(m) do { printf("FAIL: %s\n", m); } while(0)
#define CHECK(c) do { if (c) PASS(); else FAIL(#c); } while(0)

int main(void) {
    puts("=== mini-autonomous-vehicle test suite ===");
    VehicleParams vp = vehicle_params_compact_car();

    T("Vehicle valid"); CHECK(vehicle_params_validate(&vp));
    T("Understeer>0"); CHECK(vehicle_understeer_gradient(&vp) > 0.0);
    T("Yaw rate gain"); CHECK(vehicle_yaw_rate_gain(&vp, 15.0) > 0.0);
    T("Ackermann inner>outer"); 
    { double di,do2; ackermann_steering(2.7,1.55,10.0,&di,&do2); CHECK(di > do2); }

    T("SE(2) body-to-inertial");
    { VehiclePose2D p={10,20,0}; double ix,iy; body_to_inertial(&p,5,3,&ix,&iy); CHECK(fabs(ix-15)<1e-10); }

    T("Normalize angle"); CHECK(fabs(normalize_angle(3.5*M_PI)+0.5*M_PI)<1e-10);

    T("Pose compose+inverse");
    { VehiclePose2D a={1,2,0.5},inv=pose_inverse(&a),id=pose_compose(&a,&inv); CHECK(fabs(id.x)<1e-10); }

    T("Kinematic bicycle deriv");
    { VehicleState s; memset(&s,0,sizeof(s)); s.vel.vx=10;
      VehicleControl u; memset(&u,0,sizeof(u)); u.steer_angle=0.1;
      VehicleState dsdt; kinematic_bicycle_deriv(&s,&u,&dsdt); CHECK(dsdt.pose.x>0); }

    T("Dynamic bicycle 2DOF");
    { double dvy,dom; dynamic_bicycle_2dof_deriv(&vp,15,0.1,0.05,0.02,&dvy,&dom); CHECK(fabs(dvy)<100); }

    T("Euler integration");
    { VehicleState s; memset(&s,0,sizeof(s)); VehicleState d; memset(&d,0,sizeof(d)); d.pose.x=10;
      vehicle_integrate_euler(&s,&d,0.1); CHECK(fabs(s.pose.x-1.0)<1e-10); }

    T("Jacobian state");
    { VehicleState s; memset(&s,0,sizeof(s)); s.vel.vx=10; VehicleControl u; memset(&u,0,sizeof(u));
      double A[9]; kinematic_bicycle_jacobian_state(&s,&u,0.1,A); CHECK(A[0]==1&&A[4]==1); }

    T("A* search");
    { OccupancyGrid g; occupancy_grid_init(&g,10,10,1,0,0); SearchGraph sg;
      search_graph_from_grid_8conn(&g,&sg); int path[100],plen;
      int r=a_star_search(&sg,0,99,pp_heuristic_euclidean,path,&plen,100);
      CHECK(r>0); occupancy_grid_free(&g); }

    T("RRT planning");
    { OccupancyGrid g; occupancy_grid_init(&g,50,50,2,0,0); Path2D rp;
      int r=rrt_plan(&g,10,10,90,90,5,1000,&rp); CHECK(r>0); occupancy_grid_free(&g); }

    T("Pure pursuit");
    { Path2D tp; path2d_init(&tp); for(int i=0;i<20;i++) path2d_add_waypoint(&tp,i*2,0,0,0);
      VehicleState vs; memset(&vs,0,sizeof(vs)); vs.vel.vx=10;
      CHECK(fabs(pure_pursuit_steer(&vp,&vs,&tp,10))<vp.max_steer); }

    T("Stanley controller");
    { Path2D tp; path2d_init(&tp); for(int i=0;i<20;i++) path2d_add_waypoint(&tp,i*2,0,0,0);
      VehicleState vs; memset(&vs,0,sizeof(vs)); vs.vel.vx=10;
      CHECK(fabs(stanley_steer(&vp,&vs,&tp,0.5))<vp.max_steer); }

    T("LQR gain"); { double K[4]; CHECK(pt_lqr_gain(&vp,10,0.05,10,1,5,1,0.1,K)==0); }

    T("Kalman filter");
    { LinearSystemModel m; memset(&m,0,sizeof(m)); m.state_dim=4; m.input_dim=1;
      for(int i=0;i<4;i++){m.A[i*4+i]=1;m.Q[i*4+i]=0.01;} m.B[0]=0.1;m.B[1]=0.2;
      EstimateState es; estimate_init(&es,4,0,0);
      double Hd[16]={1,0,0,0, 0,1,0,0, 0,0,0,0, 0,0,0,0};
      MeasurementVector mv; mv.dim=2; mv.z[0]=10; mv.z[1]=5;
      for(int i=0;i<4;i++)mv.R[i*4+i]=0.1; double ui[1]={1};
      kalman_predict(&es,&m,ui); CHECK(kalman_update(&es,Hd,&mv)==0); }

    T("Cholesky");
    { double A[9]={4,2,1,2,5,3,1,3,6},L[9]; CHECK(se_cholesky(A,3,L)==0); }

    T("AABB intersect"); { AABB b1={0,5,0,5},b2={3,8,2,7}; CHECK(aabb_aabb_intersect(&b1,&b2)); }
    T("Circle intersect"); { Circle c1={0,0,3},c2={4,0,2}; CHECK(circle_circle_intersect(&c1,&c2)); }

    T("SAT OBB");
    { VehicleState v1,v2; memset(&v1,0,sizeof(v1)); memset(&v2,0,sizeof(v2));
      v2.pose.x=2;v2.pose.theta=0.3;
      OBB o1,o2; vehicle_to_obb(&v1,4,2,&o1); vehicle_to_obb(&v2,4,2,&o2);
      CHECK(sat_obb_intersect(&o1,&o2)); }

    T("GJK intersect");
    { Polygon2D pa,pb; pa.num_vertices=4;pb.num_vertices=4;
      pa.vertices[0].x=0;pa.vertices[0].y=0;pa.vertices[1].x=4;pa.vertices[1].y=0;
      pa.vertices[2].x=4;pa.vertices[2].y=2;pa.vertices[3].x=0;pa.vertices[3].y=2;
      pb.vertices[0].x=3;pb.vertices[0].y=1;pb.vertices[1].x=7;pb.vertices[1].y=1;
      pb.vertices[2].x=7;pb.vertices[2].y=3;pb.vertices[3].x=3;pb.vertices[3].y=3;
      CHECK(gjk_intersect(&pa,&pb)); }

    T("RSS distance"); CHECK(rss_longitudinal_distance(20,15,1,3,5,8) >= 0);
    T("Safe braking"); CHECK(safe_braking_distance(20,1,8) > 20);

    T("Quintic trajectory");
    { double t_[50],x_[50],v_[50],a_[50];
      CHECK(quintic_trajectory_1d(0,10,0,100,10,0,10,50,t_,x_,v_,a_)==50); }

    T("Trapezoidal profile");
    { SpeedProfile sp; CHECK(trapezoidal_speed_profile(100,20,3,0,0,50,&sp)==50); speed_profile_free(&sp); }

    T("Lane change"); { Path2D lc; lane_change_path(0,0,0,3.5,50,1,&lc); CHECK(lc.num_waypoints==31); }

    T("Emergency stop");
    { VehicleState eg; memset(&eg,0,sizeof(eg)); eg.vel.vx=20; Trajectory es2;
      emergency_stop_trajectory(&eg,&vp,0.5,&es2); CHECK(es2.num_points>0); }

    T("Tire friction circle");
    { double fx=5000,fy=5000; tire_friction_circle(&fx,&fy,5000,0.85); CHECK(sqrt(fx*fx+fy*fy)<=4251); }

    T("Pacejka"); { PacejkaParams pp=pacejka_passenger_tire(); CHECK(fabs(pacejka_magic_formula(&pp,0.05))>0); }
    T("Linear tire force"); CHECK(linear_tire_force(80000,0.05) < 0);

    printf("\n=== %d/%d tests passed ===\n", passed, tests);
    return (passed == tests) ? 0 : 1;
}
