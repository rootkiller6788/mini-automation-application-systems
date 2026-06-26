#include "building_model.h"
#include "hvac_control.h"
#include "energy_optimization.h"
#include "building_mpc.h"
#include "smartgrid_integration.h"
#include "renewable_integration.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

static int passed = 0, failed = 0;
#define T(n) printf("  TEST %s ... ", n)
#define P() do{printf("PASS\n");passed++;}while(0)
#define F(m) do{printf("FAIL: %s\n",m);failed++;}while(0)
#define C(c,m) do{if(c)P();else F(m);}while(0)
#define CL(a,b,tol,m) C(fabs((a)-(b))<(tol),m)

int main(void) {
  printf("\n=== mini-building-energy-control Test Suite ===\n\n");
  T("zone_thermal_capacitance");
  { double c=zone_thermal_capacitance(100.0); double e=1.225*1005.0*100.0/1000.0; CL(c,e,1.0,"cap"); }
  T("energy_balance");
  { C(energy_balance_self_test(1e-6)==0,"bal"); }
  T("PMV/PPD");
  { double pmv=fanger_pmv(24.0,24.0,0.1,0.5,1.2,0.5); C(fabs(pmv)<0.5,"pmv"); }
  T("PID basic");
  { PIDController p; pid_init(&p,2.0,0.1,0.0,1.0,0.0,100.0); pid_setpoint(&p,22.0); double u=pid_update(&p,20.0); C(u>0.0,"resp"); C(u<100.0,"bound"); }
  T("PID anti-windup");
  { PIDController p; pid_init(&p,1.0,0.5,0.0,1.0,0.0,10.0); pid_setpoint(&p,22.0); for(int i=0;i<100;i++) pid_update(&p,30.0); double u=pid_update(&p,30.0); C(u<=10.0,"aw"); }
  T("Ziegler-Nichols");
  { double Kp,Ki,Kd; ziegler_nichols_tuning(2.0,10.0,&Kp,&Ki,&Kd); CL(Kp,1.2,0.02,"Kp"); CL(Ki,0.24,0.02,"Ki"); CL(Kd,1.5,0.02,"Kd"); }
  T("Deadband");
  { DeadbandController db; deadband_init(&db,22.0,2.0,0.5); C(deadband_update(&db,20.4)==1,"on"); C(deadband_update(&db,23.6)==0,"off"); }
  T("battery dispatch");
  { double ld[4]={10,50,80,20},pr[4]={0.05,0.10,0.20,0.08}; BatteryStorage b; memset(&b,0,sizeof(b)); b.capacity_kWh=100;b.power_rating_kW=25; b.soc=0.5;b.soc_min=0.1;b.soc_max=0.9;b.charge_efficiency=0.95;b.discharge_efficiency=0.95; DispatchSchedule s=greedy_battery_schedule(ld,pr,&b,4,1.0); C(s.feasible==1,"feasible"); dispatch_schedule_free(&s); }
  T("PV power");
  { double P=pv_dc_power(300.0,800.0,45.0,-0.4); CL(P,220.8,5.0,"pv"); }
  T("solar declination");
  { C(solar_declination(1)<0.0,"winter"); C(solar_declination(180)>0.0,"summer"); }
  printf("\n========================\n");
  printf("Results: %d passed, %d failed\n",passed,failed);
  printf("========================\n");
  return failed>0?1:0;
}