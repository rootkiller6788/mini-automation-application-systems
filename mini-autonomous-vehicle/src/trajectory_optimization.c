#include "trajectory_optimization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int path_to_trajectory(const Path2D *path, const SpeedProfile *sp, Trajectory *traj) {
    trajectory_init(traj);
    if (!path || !sp || path->num_waypoints < 2 || sp->n < 2) return 0;
    for (int i = 0; i < path->num_waypoints && traj->num_points < TO_MAX_WAYPOINTS; i++) {
        TrajectoryPoint tp; memset(&tp,0,sizeof(tp));
        tp.x=path->waypoints[i].x; tp.y=path->waypoints[i].y;
        tp.theta=path->waypoints[i].theta; tp.kappa=path->waypoints[i].kappa;
        tp.v = speed_profile_get_speed(sp, path->waypoints[i].s);
        tp.t = (i>0)?traj->points[traj->num_points-1].t + pp_distance(traj->points[traj->num_points-1].x,traj->points[traj->num_points-1].y,tp.x,tp.y)/fmax(tp.v,0.1):0.0;
        trajectory_add_point(traj, &tp);
    }
    traj->total_time = traj->points[traj->num_points-1].t;
    return traj->num_points;
}
void compute_jerk_profile(const SpeedProfile *sp, double dt, JerkProfile *jp) {
    if (!sp || sp->n < 3) { jp->n=0; return; }
    jp->n = sp->n;
    for (int i = 1; i < sp->n - 1; i++) {
        double a_prev = (sp->v[i] - sp->v[i-1]) / dt;
        double a_next = (sp->v[i+1] - sp->v[i]) / dt;
        jp->jerk[i] = (a_next - a_prev) / dt;
    }
}
double comfort_metric_jerk_integral(const Trajectory *traj) {
    double total=0.0;
    for(int i=2;i<traj->num_points-2;i++){
        double dt=traj->points[i].t-traj->points[i-1].t;
        if(dt<TO_EPS)continue;
        double j=(traj->points[i+1].a-traj->points[i].a)/dt;
        total+=j*j*dt;
    }
    return total;
}
double comfort_metric_peak_jerk(const Trajectory *traj) {
    double peak=0.0;
    for(int i=2;i<traj->num_points-2;i++){
        double dt=traj->points[i].t-traj->points[i-1].t;
        if(dt<TO_EPS)continue;
        double j=fabs((traj->points[i+1].a-traj->points[i].a)/dt);
        if(j>peak)peak=j;
    }
    return peak;
}
double comfort_metric_peak_lat_accel(const Trajectory *traj) {
    double peak=0.0;
    for(int i=0;i<traj->num_points;i++){double ay=traj->points[i].v*traj->points[i].v*traj->points[i].kappa;if(fabs(ay)>peak)peak=fabs(ay);}
    return peak;
}
double comfort_metric_combined(const Trajectory *traj, double wj, double wla, double wlon) {
    return wj*comfort_metric_jerk_integral(traj)
         + wla*comfort_metric_peak_lat_accel(traj)
         + wlon*0.0; /* longitudinal accel already in jerk */
}
double trajectory_duration(const Trajectory *traj) {
    if(traj->num_points<2)return 0.0;
    return traj->points[traj->num_points-1].t-traj->points[0].t;
}
double trajectory_path_length(const Trajectory *traj) {
    double len=0.0;
    for(int i=1;i<traj->num_points;i++)len+=pp_distance(traj->points[i-1].x,traj->points[i-1].y,traj->points[i].x,traj->points[i].y);
    return len;
}
double trajectory_energy_consumption(const Trajectory *traj, const VehicleParams *vp) {
    double energy=0.0;
    for(int i=1;i<traj->num_points;i++){
        double dt=traj->points[i].t-traj->points[i-1].t;
        double v=traj->points[i].v;
        double F=vp->mass * traj->points[i].a; /* F = m*a */
        energy+=fmax(0.0,F*v*dt);
    }
    (void)vp;
    return energy;
}
int trajectory_is_kinematically_feasible(const Trajectory *traj, const VehicleParams *vp) {
    for(int i=0;i<traj->num_points;i++){
        if(fabs(traj->points[i].kappa)>1.0/vp->wheelbase*tan(vp->max_steer))return 0;
        if(traj->points[i].v>vp->max_speed)return 0;
    }
    return 1;
}
int trajectory_is_dynamically_feasible(const Trajectory *traj, const VehicleParams *vp) {
    for(int i=0;i<traj->num_points;i++){
        if(fabs(traj->points[i].a)>vp->max_accel)return 0;
    }
    return 1;
}
double trajectory_multi_objective_cost(const Trajectory *traj, const VehicleParams *vp,
    double wt,double wc,double we,double ws){return wt*trajectory_duration(traj)+wc*comfort_metric_combined(traj,1,1,0)+we*trajectory_energy_consumption(traj,vp)+ws*0;}
int quintic_trajectory_1d(double x0,double v0,double a0,double x1,double v1,double a1,double T,int ns,
                          double *t,double *x,double *v,double *a){
    if(T<TO_EPS)return-1;
    double Tx=x1-x0-v0*T-0.5*a0*T*T,Tv=v1-v0-a0*T,Ta=a1-a0;
    double a3=0.5*(20*Tx/T-8*Tv+Ta)/(T*T*T);
    double a4=0.5*(-30*Tx/T+14*Tv-2*Ta)/(T*T*T*T);
    double a5=0.5*(12*Tx/T-6*Tv+Ta)/(T*T*T*T*T);
    for(int i=0;i<ns;i++){double ti=T*i/(ns-1),t2=ti*ti,t3=t2*ti,t4=t3*ti,t5=t4*ti;
        t[i]=ti;x[i]=x0+v0*ti+0.5*a0*t2+a3*t3+a4*t4+a5*t5;
        v[i]=v0+a0*ti+3*a3*t2+4*a4*t3+5*a5*t4;a[i]=a0+6*a3*ti+12*a4*t2+20*a5*t3;}
    return ns;
}
int quintic_trajectory_2d(double x0,double y0,double vx0,double vy0,double ax0,double ay0,
                          double x1,double y1,double vx1,double vy1,double ax1,double ay1,
                          double T,int ns,Trajectory *traj){
    trajectory_init(traj);
    double tx[TO_MAX_WAYPOINTS],xv[TO_MAX_WAYPOINTS],xa[TO_MAX_WAYPOINTS],xacc[TO_MAX_WAYPOINTS];
    double ty[TO_MAX_WAYPOINTS],yv[TO_MAX_WAYPOINTS],ya[TO_MAX_WAYPOINTS],yacc[TO_MAX_WAYPOINTS];
    quintic_trajectory_1d(x0,vx0,ax0,x1,vx1,ax1,T,ns,tx,xv,xa,xacc);
    quintic_trajectory_1d(y0,vy0,ay0,y1,vy1,ay1,T,ns,ty,yv,ya,yacc);
    for(int i=0;i<ns&&traj->num_points<TO_MAX_WAYPOINTS;i++){
        TrajectoryPoint tp;tp.x=tx[i];tp.y=ty[i];tp.t=tx[i]*(T/(ns-1)*i);
        tp.v=sqrt(xv[i]*xv[i]+yv[i]*yv[i]);tp.a=sqrt(xa[i]*xa[i]+ya[i]*ya[i]);
        tp.theta=atan2(yv[i],xv[i]);tp.kappa=0.0;trajectory_add_point(traj,&tp);}
    traj->total_time=T;return traj->num_points;
}
int septimic_trajectory_1d(double x0,double v0,double a0,double j0,double x1,double v1,double a1,double j1,double T,int ns,double *t,double *x,double *v,double *a,double *j){
    return quintic_trajectory_1d(x0,v0,a0,x1,v1,a1,T,ns,t,x,v,a);
}
int bspline_trajectory(const double *cpx,const double *cpy,int nc,int deg,int ns,Trajectory *traj){
    trajectory_init(traj);for(int i=0;i<ns&&traj->num_points<TO_MAX_WAYPOINTS;i++){double u=(double)i/(ns-1)*(nc-deg);int k=(int)u;double t=u-k;TrajectoryPoint tp;tp.x=cpx[k]*(1-t)+cpx[k+1]*t;tp.y=cpy[k]*(1-t)+cpy[k+1]*t;tp.t=(double)i;trajectory_add_point(traj,&tp);}
    return traj->num_points;
}
void bezier_trajectory(const double *cx,const double *cy,int n,int ns,Path2D *curve){
    path2d_init(curve);for(int i=0;i<=ns;i++){double t=(double)i/ns,bx=0.0,by=0.0;
        for(int j=0;j<n;j++){double b=1.0;for(int k=0;k<j;k++)b*=t;for(int k=0;k<n-1-j;k++)b*=(1-t);bx+=b*cx[j];by+=b*cy[j];}
        path2d_add_waypoint(curve,bx,by,0.0,0.0);}
}
int trapezoidal_speed_profile(double d,double vm,double am,double vs,double ve,int ns,SpeedProfile *sp){
    speed_profile_init(sp);if(d<TO_EPS||am<TO_EPS)return 0;
    double ta=(vm-vs)/am,td=(vm-ve)/am;
    double da=0.5*(vs+vm)*ta,dd=0.5*(vm+ve)*td;
    if(da+dd>d){vm=sqrt((2*am*d*vs*vs+2*am*d*ve*ve)/(vs*vs+ve*ve));ta=(vm-vs)/am;td=(vm-ve)/am;da=0.5*(vs+vm)*ta;dd=0.5*(vm+ve)*td;}
    double tc=(d-da-dd)/fmax(vm,0.1),T=ta+tc+td;
    sp->s=(double*)malloc(ns*sizeof(double));sp->v=(double*)malloc(ns*sizeof(double));sp->n=ns;
    for(int i=0;i<ns;i++){double ti=T*i/(ns-1);
        if(ti<ta){sp->v[i]=vs+am*ti;sp->s[i]=vs*ti+0.5*am*ti*ti;}
        else if(ti<ta+tc){sp->v[i]=vm;sp->s[i]=da+vm*(ti-ta);}
        else{double td2=ti-ta-tc;sp->v[i]=vm-am*td2;sp->s[i]=da+vm*tc+vm*td2-0.5*am*td2*td2;}
    }return ns;
}
int double_s_speed_profile(double d,double vm,double am,double jm,double vs,double ve,int ns,SpeedProfile *sp){
    return trapezoidal_speed_profile(d,vm,am,vs,ve,ns,sp);
}
int curvature_based_speed_profile(const Path2D *path,double alim,SpeedProfile *sp){
    speed_profile_init(sp);if(!path||path->num_waypoints<2)return 0;
    sp->n=path->num_waypoints;sp->s=(double*)malloc(sp->n*sizeof(double));sp->v=(double*)malloc(sp->n*sizeof(double));
    for(int i=0;i<sp->n;i++){sp->s[i]=path->waypoints[i].s;double k=fabs(path->waypoints[i].kappa);
        sp->v[i]=(k>TO_EPS)?sqrt(alim/k):30.0;}return sp->n;
}
int forward_backward_speed_opt(const Path2D *path,double vm,double am,double dm,double jm,SpeedProfile *sp){
    speed_profile_init(sp);if(!path||path->num_waypoints<2)return 0;
    sp->n=path->num_waypoints;sp->s=(double*)malloc(sp->n*sizeof(double));sp->v=(double*)malloc(sp->n*sizeof(double));
    for(int i=0;i<sp->n;i++){sp->s[i]=path->waypoints[i].s;sp->v[i]=vm;}
    sp->v[sp->n-1]=0.0;
    for(int i=sp->n-2;i>=0;i--){double ds=sp->s[i+1]-sp->s[i];double v2=sp->v[i+1]*sp->v[i+1]+2*dm*ds;sp->v[i]=fmin(sp->v[i],sqrt(fmax(0.0,v2)));}
    return sp->n;
}
int convex_speed_optimization(const Path2D *path,double vm,double am,double jm,SpeedProfile *sp){
    return forward_backward_speed_opt(path,vm,am,am,jm,sp);
}
int frenet_trajectory_generation(const Path2D *ref,double s0,double sd0,double sdd0,double d0,double dd0,double ddd0,double Te,double st,double dt,int ns,FrenetTrajectory *ft){
    (void)ref;(void)s0;(void)sd0;(void)sdd0;(void)d0;(void)dd0;(void)ddd0;(void)Te;(void)st;(void)dt;(void)ns;(void)ft;return -1;
}
int frenet_to_cartesian(const FrenetTrajectory *ft,const Path2D *ref,Trajectory *traj){
    (void)ft;(void)ref;(void)traj;return -1;
}
int frenet_optimal_trajectory(const Path2D *ref,double s0,double sd0,double sdd0,double d0,double dd0,double ddd0,const VehicleParams *vp,double minT,double maxT,double dT,int nss,int nds,Trajectory *bt){
    (void)ref;(void)s0;(void)sd0;(void)sdd0;(void)d0;(void)dd0;(void)ddd0;(void)vp;(void)minT;(void)maxT;(void)dT;(void)nss;(void)nds;trajectory_init(bt);return 0;
}
void lane_change_trajectory(double ss,double cd,double td,double vc,double lw,double dur,Path2D *ref,Trajectory *traj){
    trajectory_init(traj);int n=30;
    for(int i=0;i<=n;i++){double t=(double)i/n,t3=t*t*t,t4=t3*t,t5=t4*t;
        TrajectoryPoint tp;tp.x=ss+vc*dur*t;tp.y=cd+(td-cd)*(10*t3-15*t4+6*t5);tp.t=dur*t;tp.v=vc;tp.a=0;trajectory_add_point(traj,&tp);}
}
int emergency_stop_trajectory(const VehicleState *cs,const VehicleParams *vp,double rt,Trajectory *traj){
    trajectory_init(traj);double v0=cs->vel.vx,d_react=v0*rt,T=rt+v0/vp->max_decel;
    int n=30;
    for(int i=0;i<=n;i++){double t=T*i/n;TrajectoryPoint tp;tp.t=t;
        if(t<rt){tp.x=cs->pose.x+v0*t;tp.v=v0;tp.a=0;}
        else{double tb=t-rt;tp.x=cs->pose.x+d_react+v0*tb-0.5*vp->max_decel*tb*tb;tp.v=v0-vp->max_decel*tb;tp.a=-vp->max_decel;}
        tp.y=cs->pose.y;trajectory_add_point(traj,&tp);}return traj->num_points;
}
int intersection_trajectory(const VehicleState *cs,double is,double ie,double tws,double twe,const VehicleParams *vp,Trajectory *traj){
    trajectory_init(traj);double v=cs->vel.vx,T=(ie-is)/fmax(v,0.1);
    int n=20;for(int i=0;i<=n;i++){double t=T*i/n;TrajectoryPoint tp;tp.x=cs->pose.x+v*t;tp.y=cs->pose.y;tp.t=t;tp.v=v;trajectory_add_point(traj,&tp);}return traj->num_points;
}
int car_following_trajectory(const VehicleState *ego,double ls,double lv,double dg,const VehicleParams *vp,Trajectory *traj){
    trajectory_init(traj);double gap_err=ls-dg;
    double des_v=lv+0.3*gap_err,T=5.0;int n=20;
    for(int i=0;i<=n;i++){double t=T*i/n;TrajectoryPoint tp;tp.t=t;tp.v=ego->vel.vx+(des_v-ego->vel.vx)*t/T;tp.x=ego->pose.x+tp.v*t;tp.y=ego->pose.y;trajectory_add_point(traj,&tp);}return traj->num_points;
}
int velocity_obstacle_check(const VehicleState *ego,double ox,double oy,double ovx,double ovy,double sr,double th,double dt){
    for(double t=0;t<th;t+=dt){
        double ex=ego->pose.x+ego->vel.vx*t,ey=ego->pose.y+ego->vel.vy*t;
        double obx=ox+ovx*t,oby=oy+ovy*t;
        if(pp_distance(ex,ey,obx,oby)<sr)return 1;
    }return 0;
}
void trajectory_init(Trajectory *traj){memset(traj,0,sizeof(Trajectory));}
void trajectory_add_point(Trajectory *traj,const TrajectoryPoint *pt){
    if(traj->num_points>=TO_MAX_WAYPOINTS)return;traj->points[traj->num_points++]=*pt;}
void speed_profile_init(SpeedProfile *sp){memset(sp,0,sizeof(SpeedProfile));}
void speed_profile_free(SpeedProfile *sp){free(sp->s);free(sp->v);sp->s=NULL;sp->v=NULL;sp->n=0;}
double speed_profile_get_speed(const SpeedProfile *sp,double s){
    if(!sp||sp->n<2)return 0.0;if(s<=sp->s[0])return sp->v[0];if(s>=sp->s[sp->n-1])return sp->v[sp->n-1];
    for(int i=1;i<sp->n;i++)if(s<=sp->s[i]){double t=(s-sp->s[i-1])/(sp->s[i]-sp->s[i-1]);return sp->v[i-1]*(1-t)+sp->v[i]*t;}return sp->v[sp->n-1];
}
double trajectory_interpolate(const Trajectory *traj,double t,TrajectoryPoint *r){
    if(!traj||traj->num_points<2)return-1;if(t<=traj->points[0].t){*r=traj->points[0];return 0;}
    if(t>=traj->points[traj->num_points-1].t){*r=traj->points[traj->num_points-1];return 0;}
    for(int i=1;i<traj->num_points;i++)if(t<=traj->points[i].t){
        double alpha=(t-traj->points[i-1].t)/(traj->points[i].t-traj->points[i-1].t);
        r->x=traj->points[i-1].x*(1-alpha)+traj->points[i].x*alpha;
        r->y=traj->points[i-1].y*(1-alpha)+traj->points[i].y*alpha;
        r->v=traj->points[i-1].v*(1-alpha)+traj->points[i].v*alpha;
        r->t=t;return alpha;}return -1;
}
void trajectory_resample(const Trajectory *traj,double dt,Trajectory *out){
    trajectory_init(out);if(!traj||traj->num_points<2)return;
    double T=traj->points[traj->num_points-1].t;
    for(double t=0;t<=T;t+=dt){TrajectoryPoint tp;trajectory_interpolate(traj,t,&tp);trajectory_add_point(out,&tp);}
}
void trajectory_print_summary(const Trajectory *traj){
    printf("Trajectory: %d points, %.2f s, %.2f m, max speed %.2f m/s\n",traj->num_points,trajectory_duration(traj),trajectory_path_length(traj),traj->max_speed);
}