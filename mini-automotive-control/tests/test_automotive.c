/** @file test_automotive.c - Comprehensive unit tests (49 tests) */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "automotive_control.h"
#include "vehicle_dynamics.h"
#include "powertrain_control.h"
#include "brake_steer_control.h"
#include "suspension_control.h"
#include "cruise_control.h"

#define EPS 1e-6
static int tests_run=0, tests_passed=0;
#define TEST(n) do{tests_run++;printf("  TEST %d: %s ... ",tests_run,n);}while(0)
#define PASS() do{tests_passed++;printf("PASS\n");}while(0)
#define FAIL(m) do{printf("FAIL: %s\n",m);return;}while(0)
#define CHECK(c,m) do{if(!(c)){FAIL(m);return;}}while(0)
#define CFEQ(a,b,eps,m) do{if(fabs((a)-(b))>(eps)){printf("FAIL: %s got %g exp %g\n",m,a,b);return;}}while(0)

static void t1(void){TEST("vehicle_params_init");VehicleParams p;int i;for(i=0;i<6;i++){vehicle_params_init(&p,(vehicle_type_t)i);CHECK(p.mass>500,"mass");CHECK(p.wheelbase>1,"wb");CHECK(p.max_engine_torque>50,"torque");CHECK(p.num_gears>=5,"gears");}PASS();}

static void t2(void){TEST("vehicle_state_init");VehicleState s;s.px=999;vehicle_state_init(&s);CFEQ(s.px,0,EPS,"px");CFEQ(s.vx,0,EPS,"vx");CHECK(s.road_friction>0,"mu");PASS();}

static void t3(void){TEST("PID proportional");PIDGains g={2,0,0,1,100,-100,100};PIDState p;pid_state_init(&p,&g);CFEQ(pid_compute(&p,0.01,10,5),10,0.1,"P");PASS();}

static void t4(void){TEST("PID integral");PIDGains g={0,1,0,1,10,-10,10};PIDState p;pid_state_init(&p,&g);int i;double o;for(i=0;i<10;i++)o=pid_compute(&p,0.01,1,0);CFEQ(o,0.1,0.02,"I");PASS();}

static void t5(void){TEST("PID anti-windup");PIDGains g={0,1,0,1,2,-5,5};PIDState p;pid_state_init(&p,&g);int i;double o;for(i=0;i<200;i++)o=pid_compute(&p,0.01,1000,0);CHECK(o<=5,"AW");PASS();}

static void t6(void){TEST("PID derivative filtered");PIDGains g={0,0,1,10,100,-100,100};PIDState p;pid_state_init(&p,&g);pid_compute(&p,0.01,0,0);double o=pid_compute(&p,0.01,0,10);CHECK(!isnan(o)&&!isinf(o),"Dfilt");PASS();}

static void t7(void){TEST("clamp_val");CFEQ(clamp_val(5,0,10),5,EPS,"mid");CFEQ(clamp_val(-1,0,10),0,EPS,"lo");CFEQ(clamp_val(15,0,10),10,EPS,"hi");PASS();}

static void t8(void){TEST("table_interp_1d");double x[]={0,1,2,3,4},y[]={0,2,4,6,8};CFEQ(table_interp_1d(x,y,5,1.5),3,EPS,"1.5");CFEQ(table_interp_1d(x,y,5,0),0,EPS,"0");CFEQ(table_interp_1d(x,y,5,4),8,EPS,"4");CFEQ(table_interp_1d(x,y,5,-1),0,EPS,"ext-lo");CFEQ(table_interp_1d(x,y,5,5),8,EPS,"ext-hi");PASS();}

static void t9(void){TEST("bicycle_model_init");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);BicycleModel b;bicycle_model_init(&b,&vp,80000,80000,20);CHECK(b.Cf>0,"Cf");if(b.ss.A.data){CHECK(b.ss.A.data[0]<0,"A00");CHECK(b.ss.A.data[3]<0,"A11");}PASS();}

static void t10(void){TEST("bicycle_model_dx");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);BicycleModel b;bicycle_model_init(&b,&vp,80000,80000,20);double x[]={0,0},dx[2];bicycle_model_dx(&b,x,0.05,dx);CHECK(fabs(dx[0])>0,"dvy");CHECK(dx[1]>0,"dwz");PASS();}

static void t11(void){TEST("Pacejka Fx");PacejkaCoeffs pc={10,1.9,1,0.97,0,0,1,4000};double f=pacejka_fx(0.02,4000,0.85,&pc);CHECK(f>0&&f<3400,"Fx");CFEQ(pacejka_fx(0,4000,0.85,&pc),0,10,"Fx0");PASS();}

static void t12(void){TEST("Pacejka Fy");PacejkaCoeffs pc={10,1.9,1,0.97,0,0,1,4000};double f=pacejka_fy(0.05,4000,0.85,&pc);CHECK(f>100&&f<3400,"Fy");PASS();}

static void t13(void){TEST("Pacejka combined");PacejkaCoeffs pc={10,1.9,1,0.97,0,0,1,4000};double fx,fy;pacejka_combined(0.3,0.3,4000,0.85,&pc,&fx,&fy);double fr=sqrt(fx*fx+fy*fy);CHECK(fr<=0.85*4000*1.01,"fric");PASS();}

static void t14(void){TEST("slip_angle");CFEQ(compute_slip_angle(20,0,0,1,0),0,0.001,"straight");double a=compute_slip_angle(20,1,0.3,1.15,0.05);CHECK(fabs(a)<0.5,"range");PASS();}

static void t15(void){TEST("slip_ratio");CFEQ(compute_slip_ratio(60,0.33,19.8),0,0.01,"roll");CFEQ(compute_slip_ratio(0,0.33,20),-1,0.05,"lock");CHECK(compute_slip_ratio(100,0.33,0.1)>0.9,"spin");PASS();}

static void t16(void){TEST("aero_drag");double f=aero_drag_force(1.225,0.3,2.2,30);double e=0.5*1.225*0.3*2.2*900;CFEQ(f,e,1,"drag");CHECK(f>0,"pos");PASS();}

static void t17(void){TEST("rolling_resist");double f=rolling_resist_force(0.012,1500,9.81,0);CFEQ(f,0.012*1500*9.81,1,"flat");PASS();}

static void t18(void){TEST("global_to_body_velocity");double vxb,vyb;global_to_body_velocity(10,0,0,&vxb,&vyb);CFEQ(vxb,10,EPS,"vxb");CFEQ(vyb,0,EPS,"vyb");PASS();}

static void t19(void){TEST("understeer_gradient");double k=understeer_gradient(1500,1.15,1.67,60000,80000);CHECK(k>0,"US");k=understeer_gradient(1500,1.15,1.67,90000,50000);CHECK(k<0,"OS");PASS();}

static void t20(void){TEST("engine_model_init");EngineModel e;engine_model_init(&e,VEHICLE_TYPE_SEDAN);CHECK(e.J_e>0,"Je");CHECK(e.map.n_rpm==5,"n_rpm");PASS();}

static void t21(void){TEST("engine_torque_lookup");EngineModel e;engine_model_init(&e,VEHICLE_TYPE_SEDAN);CFEQ(engine_torque_lookup(&e,3000,0),0,0.01,"T0");CHECK(engine_torque_lookup(&e,4000,1)>50,"WOT");PASS();}

static void t22(void){TEST("engine_state_dx");EngineModel e;engine_model_init(&e,VEHICLE_TYPE_SEDAN);double s[]={83.78,50},ds[2];engine_state_dx(&e,s,0.1,20,ds);CHECK(fabs(ds[0])<200,"domega");PASS();}

static void t23(void){TEST("idle_control");IdleSpeedController isc;PIDGains g={0.05,0.02,0.0,1,0.5,0,1};idle_controller_init(&isc,750,&g);double t=idle_control_compute(&isc,0.01,600);CHECK(t>0,"+thr");t=idle_control_compute(&isc,0.01,750);CHECK(t>=0&&t<=1,"range");PASS();}

static void t24(void){TEST("transmission_shift");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);TransmissionModel t;transmission_init(&t,&vp);CHECK(transmission_shift_decision(&t,2000,0.3,0.01)==1,"stay");CHECK(transmission_shift_decision(&t,4500,0.5,0.01)==2,"up");PASS();}

static void t25(void){TEST("abs_init");ABSController a;abs_init(&a);int i;for(i=0;i<4;i++)CHECK(a.wheels[i].state==ABS_STATE_RELEASED,"rel");CHECK(a.max_pressure>0,"Pmax");PASS();}

static void t26(void){TEST("abs normal braking");ABSController a;abs_init(&a);double ws[]={60,60,60,60},p[4];abs_update(&a,ws,20,50,0.01,p);CHECK(!a.is_active,"noABS");PASS();}

static void t27(void){TEST("abs lock detection");ABSController a;abs_init(&a);double ws[]={0,0,0,0},p[4];a.wheels[0].slip_threshold=0.10;abs_update(&a,ws,20,100,0.01,p);CHECK(a.wheels[0].state!=ABS_STATE_RELEASED,"ABS");PASS();}

static void t28(void){TEST("esc desired yaw");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);ESCController e;esc_init(&e,&vp);double wz=esc_desired_yaw_rate(&e,0.05,25,0.85);CHECK(wz>0&&wz<0.85*9.81/25+0.01,"wz");PASS();}

static void t29(void){TEST("eps assist");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);SteeringModel s;steering_init(&s,&vp);double al=eps_assist_torque(&s,10,0);double ah=eps_assist_torque(&s,10,30);CHECK(al>ah,"low>high");CHECK(al<=s.max_assist_torque,"sat");PASS();}

static void t30(void){TEST("brake distribution");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);BrakeDistribution bd;brake_distribution_init(&bd,&vp);double pf,pr;brake_distribution_apply(&bd,50,2,&pf,&pr);CHECK(pf>pr,"front");CHECK(pf+pr>=40,"total");brake_distribution_apply(&bd,0,0,&pf,&pr);CFEQ(pf,0,EPS,"pf0");CFEQ(pr,0,EPS,"pr0");PASS();}

static void t31(void){TEST("ideal_brake_balance");double b0=ideal_brake_balance(1.15,1.67,0.55,0,9.81);CFEQ(b0,1.67/2.82,EPS,"static");double be=ideal_brake_balance(1.15,1.67,0.55,7.848,9.81);CHECK(be>b0,"emergency");CHECK(be<1,"<1");PASS();}

static void t32(void){TEST("quarter_car");QuarterCarModel q;quarter_car_init(&q,VEHICLE_TYPE_SEDAN);CHECK(q.ms>0,"ms");CHECK(q.kt>q.ks,"kt");double x[]={0,0,0,0},dx[4];quarter_car_dx(&q,x,0,0,dx);CFEQ(dx[0],0,EPS,"dzs");CFEQ(dx[2],0,EPS,"dzu");PASS();}

static void t33(void){TEST("quarter_car road");QuarterCarModel q;quarter_car_init(&q,VEHICLE_TYPE_SEDAN);double x[]={0,0,0,0},dx[4];quarter_car_dx(&q,x,0.05,0,dx);CHECK(dx[3]>0,"zu");PASS();}

static void t34(void){TEST("skyhook damping");SkyhookController s;skyhook_init(&s,3000,500,5000);double c1=skyhook_damping_coeff(&s,1,1);CHECK(c1>s.c_min,"hi");double c2=skyhook_damping_coeff(&s,1,-1);CFEQ(c2,s.c_min,0.1,"lo");PASS();}

static void t35(void){TEST("active suspension LQR");QuarterCarModel q;quarter_car_init(&q,VEHICLE_TYPE_SEDAN);ActiveSuspensionLQR a;active_suspension_lqr_init(&a,&q,10,1,2,0.01);CHECK(a.K[1]>0,"K1");double x[]={0,1,0,0};CHECK(active_suspension_force(&a,x)<0,"skyhook");PASS();}

static void t36(void){TEST("fullcar mode decomposition");double zh[]={0.1,0.1,0.1,0.1};FullCarModes m1=fullcar_mode_decomposition(zh,1.6,1.6,2.8);CFEQ(m1.heave,0.1,EPS,"heave");CFEQ(m1.pitch,0,EPS,"pitch");CFEQ(m1.roll,0,EPS,"roll");double zp[]={-0.05,-0.05,0.05,0.05};FullCarModes m2=fullcar_mode_decomposition(zp,1.6,1.6,2.8);CHECK(m2.pitch>0,"pitch+");CFEQ(m2.heave,0,EPS,"hev0");PASS();}

static void t37(void){TEST("cruise control");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);PIDGains g={0.05,0.01,0.005,1,0.3,0,1};CruiseController c;cruise_init(&c,&vp,&g,1);double t=cruise_compute(&c,0.1,30,25,0);CHECK(t>0,"+thr");t=cruise_compute(&c,0.1,30,30,0);CHECK(t>=0&&t<=1,"range");PASS();}

static void t38(void){TEST("cruise uphill grade");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);PIDGains g={0.05,0.01,0.005,1,0.3,0,1};CruiseController c;cruise_init(&c,&vp,&g,1);double tf=cruise_compute(&c,0.1,30,25,0);double ts=cruise_compute(&c,0.1,30,25,0.1);CHECK(ts>tf,"grade");PASS();}

static void t39(void){TEST("headway distance");HeadwayPolicy hp={1.5,3,120,5};CFEQ(headway_distance(&hp,30),48,0.1,"d48");CFEQ(headway_distance(&hp,0),3,0.1,"d3");PASS();}

static void t40(void){TEST("string stability");CHECK(acc_string_stable(2,0.5)==1,"stable");CHECK(acc_string_stable(0.5,0.5)==0,"unstable");PASS();}

static void t41(void){TEST("acc init and compute");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);PIDGains sg={0.05,0.01,0.005,1,0.3,0,1},hg={0.1,0.02,0.01,1,0.5,0,1};ACCController a;acc_init(&a,&vp,&sg,&hg,1.5);acc_update_lead(&a,200,0);double thr,brk;acc_compute(&a,0.1,25,&thr,&brk);CHECK(a.mode==ACC_MODE_SPEED,"speed");CHECK(thr>=0&&thr<=1,"thr");PASS();}

static void t42(void){TEST("speed limiter");SpeedLimiter s;speed_limiter_init(&s,30);CFEQ(speed_limiter_throttle(&s,25,0.8),0.8,EPS,"pass");CHECK(speed_limiter_throttle(&s,31,0.8)<0.8,"reduce");PASS();}

static void t43(void){TEST("stop-and-go");StopAndGo s;stopgo_init(&s);stopgo_compute(&s,0.05,0,4,0.1);CHECK(s.state==SG_STOPPED,"stopped");s.state=SG_STOPPED;s.hold_time=0.5;stopgo_compute(&s,0,1,5,0.1);CHECK(s.state==SG_HOLDING,"holding");PASS();}

static void t44(void){TEST("fourwheel_init");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);FourWheelModel fw;fourwheel_init(&fw,&vp);CHECK(fw.tire_model==TIRE_MODEL_PACEJKA_96,"pacejka");CHECK(fw.wheels[0].Fz>0,"Fz");PASS();}

static void t45(void){TEST("vehicle_rk4_step");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);FourWheelModel fw;fourwheel_init(&fw,&vp);double x[12]={0};x[3]=20;x[9]=200;int i;for(i=0;i<4;i++)x[10+i]=60;ActuatorCmd cmd={0.2,0,0,1,1,0.5,0,0};vehicle_rk4_step(&fw,x,&cmd,0.001);CHECK(x[0]>=0,"px");PASS();}

static void t46(void){TEST("long_dynamics");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);LongDynamics ld;long_dynamics_init(&ld,&vp,1);double a=long_acceleration(&ld,0.5,20,0);CHECK(a>0,"accel");PASS();}

static void t47(void){TEST("equilibrium_throttle");VehicleParams vp;vehicle_params_init(&vp,VEHICLE_TYPE_SEDAN);LongDynamics ld;long_dynamics_init(&ld,&vp,1);double t=equilibrium_throttle(&ld,25,250);CHECK(t>=0&&t<=1,"range");PASS();}

static void t48(void){TEST("steady_state_yaw_rate");double wz=steady_state_yaw_rate(25,0.04,1.15,1.67,0.001);CHECK(wz>0&&wz<1,"wz");PASS();}

static void t49(void){TEST("hybrid_damping");SkyhookController sk;skyhook_init(&sk,3000,500,5000);GroundhookController gh;groundhook_init(&gh,2000,300,4000,0.7);double c=hybrid_damping_coeff(&sk,&gh,1,1,1);CHECK(c>=500&&c<=5000,"c");PASS();}

int main(void){
    printf("=== mini-automotive-control Test Suite ===\n\n");
    t1();t2();t3();t4();t5();t6();t7();t8();t9();t10();t11();t12();t13();t14();t15();t16();t17();t18();t19();t20();t21();t22();t23();t24();t25();t26();t27();t28();t29();t30();t31();t32();t33();t34();t35();t36();t37();t38();t39();t40();t41();t42();t43();t44();t45();t46();t47();t48();t49();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}