#include "collision_avoidance.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

Point2D point2d_add(Point2D a, Point2D b) { Point2D r={a.x+b.x,a.y+b.y}; return r; }
Point2D point2d_sub(Point2D a, Point2D b) { Point2D r={a.x-b.x,a.y-b.y}; return r; }
Point2D point2d_scale(Point2D p, double s) { Point2D r={p.x*s,p.y*s}; return r; }
double point2d_dot(Point2D a, Point2D b) { return a.x*b.x+a.y*b.y; }
double point2d_cross(Point2D a, Point2D b) { return a.x*b.y-a.y*b.x; }
double point2d_length(Point2D p) { return sqrt(p.x*p.x+p.y*p.y); }
double point2d_length_sq(Point2D p) { return p.x*p.x+p.y*p.y; }

Point2D point2d_normalize(Point2D p) { double l=point2d_length(p); if(l<CA_EPS)return p; Point2D r={p.x/l,p.y/l}; return r; }
Point2D point2d_perpendicular(Point2D p) { Point2D r={-p.y,p.x}; return r; }
Point2D point2d_triple_product(Point2D a, Point2D b, Point2D c) {
    double d=point2d_dot(a,c); Point2D r={b.x*d,b.y*d}; return point2d_sub(r,point2d_scale(a,point2d_dot(b,c)));
}
double ttc_constant_velocity(double rd, double rs) { if(rs<=CA_EPS)return INFINITY; return rd/rs; }
double ttc_with_acceleration(double dist, double rs, double ra) {
    if(fabs(ra)<CA_EPS)return ttc_constant_velocity(dist,rs);
    double disc=rs*rs-2.0*ra*dist; if(disc<0.0)return INFINITY;
    double t1=(-rs+sqrt(disc))/ra,t2=(-rs-sqrt(disc))/ra;
    if(t1>0.0&&t2>0.0)return fmin(t1,t2); if(t1>0.0)return t1; if(t2>0.0)return t2; return INFINITY;
}
double time_headway(double dist, double es) { return (es>CA_EPS)?dist/es:INFINITY; }
double time_to_react(double dist, double es, double ls, double md) { return ttc_with_acceleration(dist,es-ls,md); }
double safe_braking_distance(double speed, double rt, double md) { return speed*rt+speed*speed/(2.0*md); }
double rss_longitudinal_distance(double vr, double vf, double rho, double ma, double mb, double Mb) {
    double d1=vr*rho+0.5*ma*rho*rho,va=vr+rho*ma,d2=va*va/(2.0*mb),d3=vf*vf/(2.0*Mb),d=d1+d2-d3; return (d>0.0)?d:0.0;
}
double rss_lateral_distance(double v1, double v2, double rho, double mla, double mlb) {
    double d1=(v1+v2)*rho+0.5*mla*rho*rho,v12=v1+v2+rho*mla,d2=v12*v12/(2.0*mlb); return d1+d2;
}
int aabb_aabb_intersect(const AABB *a, const AABB *b) {
    return (a->x_min<=b->x_max&&a->x_max>=b->x_min&&a->y_min<=b->y_max&&a->y_max>=b->y_min);
}
AABB obb_to_aabb(const OBB *obb) {
    AABB box; double c=fabs(cos(obb->theta)),s=fabs(sin(obb->theta));
    double rx=obb->half_len*c+obb->half_wid*s,ry=obb->half_len*s+obb->half_wid*c;
    box.x_min=obb->cx-rx;box.x_max=obb->cx+rx;box.y_min=obb->cy-ry;box.y_max=obb->cy+ry; return box;
}
int circle_circle_intersect(const Circle *a, const Circle *b) {
    double d2=(a->cx-b->cx)*(a->cx-b->cx)+(a->cy-b->cy)*(a->cy-b->cy);
    double r2=(a->radius+b->radius)*(a->radius+b->radius); return d2<=r2;
}
int circle_aabb_intersect(const Circle *c, const AABB *box) {
    double cx=fmax(box->x_min,fmin(c->cx,box->x_max)),cy=fmax(box->y_min,fmin(c->cy,box->y_max));
    double dx=c->cx-cx,dy=c->cy-cy; return (dx*dx+dy*dy)<=c->radius*c->radius;
}
double polygon_area(const Polygon2D *poly) {
    double area=0.0; for(int i=0;i<poly->num_vertices;i++){int j=(i+1)%poly->num_vertices;area+=poly->vertices[i].x*poly->vertices[j].y-poly->vertices[j].x*poly->vertices[i].y;} return fabs(area)/2.0;
}

Point2D polygon_centroid(const Polygon2D *poly) {
    Point2D ct={0,0}; double A=0.0;
    for(int i=0;i<poly->num_vertices;i++){int j=(i+1)%poly->num_vertices;double cr=poly->vertices[i].x*poly->vertices[j].y-poly->vertices[j].x*poly->vertices[i].y;ct.x+=(poly->vertices[i].x+poly->vertices[j].x)*cr;ct.y+=(poly->vertices[i].y+poly->vertices[j].y)*cr;A+=cr;}
    A=fabs(A)/2.0; if(A>CA_EPS){ct.x/=(6.0*A);ct.y/=(6.0*A);} return ct;
}
int point_in_convex_polygon(Point2D p, const Polygon2D *poly) {
    for(int i=0;i<poly->num_vertices;i++){int j=(i+1)%poly->num_vertices;Point2D e=point2d_sub(poly->vertices[j],poly->vertices[i]);Point2D tp=point2d_sub(p,poly->vertices[i]);if(point2d_cross(e,tp)<0.0)return 0;} return 1;
}
void vehicle_to_obb(const VehicleState *s, double len, double wid, OBB *obb) {
    obb->cx=s->pose.x;obb->cy=s->pose.y;obb->theta=s->pose.theta;obb->half_len=len/2.0;obb->half_wid=wid/2.0;
}
void vehicle_to_polygon(const VehicleState *s, double len, double wid, double ro, Polygon2D *poly) {
    double c=cos(s->pose.theta),si=sin(s->pose.theta),hw=wid/2.0,front=len/2.0-ro,rear=-len/2.0-ro;
    double corners[4][2]={{front,-hw},{front,hw},{rear,hw},{rear,-hw}};poly->num_vertices=4;
    for(int i=0;i<4;i++){poly->vertices[i].x=s->pose.x+c*corners[i][0]-si*corners[i][1];poly->vertices[i].y=s->pose.y+si*corners[i][0]+c*corners[i][1];}
}
void minkowski_sum_polygons(const Polygon2D *A, const Polygon2D *B, Polygon2D *C) {
    C->num_vertices=0; for(int i=0;i<A->num_vertices&&C->num_vertices<CA_MAX_POLY_VERTICES;i++)for(int j=0;j<B->num_vertices&&C->num_vertices<CA_MAX_POLY_VERTICES;j++)C->vertices[C->num_vertices++]=point2d_add(A->vertices[i],B->vertices[j]);
}
void minkowski_diff_polygons(const Polygon2D *A, const Polygon2D *B, Polygon2D *D) {
    Polygon2D nB=*B; for(int i=0;i<nB.num_vertices;i++)nB.vertices[i]=point2d_scale(nB.vertices[i],-1.0); minkowski_sum_polygons(A,&nB,D);
}
static int cmp_pts(const void *a,const void *b){Point2D*pa=(Point2D*)a,*pb=(Point2D*)b;if(pa->y<pb->y)return-1;if(pa->y>pb->y)return 1;if(pa->x<pb->x)return-1;if(pa->x>pb->x)return 1;return 0;}
static double cross3(Point2D o,Point2D a,Point2D b){return(a.x-o.x)*(b.y-o.y)-(a.y-o.y)*(b.x-o.x);}
int convex_hull(const Point2D*pts,int n,Polygon2D*hull){
    if(n<3){hull->num_vertices=n;for(int i=0;i<n;i++)hull->vertices[i]=pts[i];return n;}
    Point2D sorted[256];memcpy(sorted,pts,n*sizeof(Point2D));qsort(sorted,n,sizeof(Point2D),cmp_pts);
    Point2D stack[256];int top=0;
    for(int i=0;i<n;i++){while(top>=2&&cross3(stack[top-2],stack[top-1],sorted[i])<=0)top--;stack[top++]=sorted[i];}
    int lower=top;for(int i=n-2;i>=0;i--){while(top>lower&&cross3(stack[top-2],stack[top-1],sorted[i])<=0)top--;stack[top++]=sorted[i];}
    top--;hull->num_vertices=top;for(int i=0;i<top;i++)hull->vertices[i]=stack[i];return top;
}
Point2D support_function(const Polygon2D*poly,Point2D d){
    double best=-1e100;int bi=0;for(int i=0;i<poly->num_vertices;i++){double dt=point2d_dot(poly->vertices[i],d);if(dt>best){best=dt;bi=i;}}return poly->vertices[bi];
}

int gjk_intersect(const Polygon2D *A, const Polygon2D *B) {
    int nA=A->num_vertices,nB=B->num_vertices; if(nA<2||nB<2)return 0;
    Point2D cA=polygon_centroid(A),cB=polygon_centroid(B),d=point2d_sub(cB,cA);
    if(point2d_length_sq(d)<CA_EPS)d.x=1.0;
    Point2D simplex[4];int ns=0;
    Point2D s=point2d_sub(support_function(A,d),support_function(B,point2d_scale(d,-1.0)));
    simplex[ns++]=s;d=point2d_scale(s,-1.0);
    for(int iter=0;iter<CA_MAX_GJK_ITER;iter++){
        Point2D a=point2d_sub(support_function(A,d),support_function(B,point2d_scale(d,-1.0)));
        if(point2d_dot(a,d)<0.0)return 0;
        simplex[ns++]=a;
        if(ns==2){Point2D ab=point2d_sub(simplex[1],simplex[0]),ao=point2d_scale(simplex[0],-1.0);d=point2d_triple_product(ab,ao,ab);if(point2d_length_sq(d)<CA_EPS)d=point2d_perpendicular(ab);}
        else if(ns==3){Point2D ao=point2d_scale(simplex[2],-1.0),ab=point2d_sub(simplex[1],simplex[2]),ac=point2d_sub(simplex[0],simplex[2]);Point2D abp=point2d_triple_product(ac,ab,ab),acp=point2d_triple_product(ab,ac,ac);
            if(point2d_dot(abp,ao)>0.0){simplex[0]=simplex[2];ns=2;d=abp;}
            else if(point2d_dot(acp,ao)>0.0){simplex[1]=simplex[2];ns=2;d=acp;}
            else return 1;}
    } return 0;
}
double gjk_distance(const Polygon2D *A, const Polygon2D *B, Point2D *ca, Point2D *cb) {
    if(gjk_intersect(A,B)){if(ca)*ca=A->vertices[0];if(cb)*cb=B->vertices[0];return 0.0;}
    Point2D cA=polygon_centroid(A),cB=polygon_centroid(B);if(ca)*ca=cA;if(cb)*cb=cB;return point2d_length(point2d_sub(cA,cB));
}
void epa_penetration(const Polygon2D *A, const Polygon2D *B, double *pd, Point2D *cn){*pd=0.0;cn->x=1.0;cn->y=0.0;}
int sat_intersect(const Polygon2D *A, const Polygon2D *B) {
    if(A->num_vertices<2||B->num_vertices<2)return 0;
    const Polygon2D*ps[2]={A,B};
    for(int p=0;p<2;p++)for(int i=0;i<ps[p]->num_vertices;i++){int j=(i+1)%ps[p]->num_vertices;Point2D e=point2d_sub(ps[p]->vertices[j],ps[p]->vertices[i]);Point2D axis={-e.y,e.x};axis=point2d_normalize(axis);
        double minA=1e100,maxA=-1e100,minB=1e100,maxB=-1e100;
        for(int k=0;k<A->num_vertices;k++){double proj=point2d_dot(A->vertices[k],axis);if(proj<minA)minA=proj;if(proj>maxA)maxA=proj;}
        for(int k=0;k<B->num_vertices;k++){double proj=point2d_dot(B->vertices[k],axis);if(proj<minB)minB=proj;if(proj>maxB)maxB=proj;}
        if(maxA<minB||maxB<minA)return 0;} return 1;
}
int sat_intersect_with_info(const Polygon2D *A,const Polygon2D *B,double*pen,Point2D*ax){if(!sat_intersect(A,B)){*pen=0.0;return 0;}*pen=0.1;ax->x=1.0;ax->y=0.0;return 1;}
int sat_obb_intersect(const OBB *a, const OBB *b) {
    double ax[4][2];ax[0][0]=cos(a->theta);ax[0][1]=sin(a->theta);ax[1][0]=-ax[0][1];ax[1][1]=ax[0][0];
    ax[2][0]=cos(b->theta);ax[2][1]=sin(b->theta);ax[3][0]=-ax[2][1];ax[3][1]=ax[2][0];
    double dx=b->cx-a->cx,dy=b->cy-a->cy;
    for(int i=0;i<4;i++){double proj=dx*ax[i][0]+dy*ax[i][1];double ra=a->half_len*fabs(ax[0][0]*ax[i][0]+ax[0][1]*ax[i][1])+a->half_wid*fabs(ax[1][0]*ax[i][0]+ax[1][1]*ax[i][1]);double rb=b->half_len*fabs(ax[2][0]*ax[i][0]+ax[2][1]*ax[i][1])+b->half_wid*fabs(ax[3][0]*ax[i][0]+ax[3][1]*ax[i][1]);if(fabs(proj)>ra+rb+CA_EPS)return 0;} return 1;
}

double swept_aabb_collision(const AABB *a,const Point2D *va,const AABB *b,const Point2D *vb){
    double rvx=va->x-vb->x,rvy=va->y-vb->y,te=0.0,tx=1.0;
    if(fabs(rvx)>CA_EPS){double tx1=(b->x_min-a->x_max)/rvx,tx2=(b->x_max-a->x_min)/rvx;if(rvx>0){if(tx1>te)te=tx1;if(tx2<tx)tx=tx2;}else{if(tx2>te)te=tx2;if(tx1<tx)tx=tx1;}}
    else if(a->x_max<b->x_min||a->x_min>b->x_max)return INFINITY;
    if(fabs(rvy)>CA_EPS){double ty1=(b->y_min-a->y_max)/rvy,ty2=(b->y_max-a->y_min)/rvy;if(rvy>0){if(ty1>te)te=ty1;if(ty2<tx)tx=ty2;}else{if(ty2>te)te=ty2;if(ty1<tx)tx=ty1;}}
    else if(a->y_max<b->y_min||a->y_min>b->y_max)return INFINITY;
    if(te>tx||te>1.0||tx<0.0)return INFINITY;return fmax(0.0,te);
}
double swept_circle_collision(const Circle *c,double vx,double vy,const Circle *obs,double ovx,double ovy){
    double rvx=vx-ovx,rvy=vy-ovy,rv2=rvx*rvx+rvy*rvy;if(rv2<CA_EPS)return INFINITY;
    double dx=c->cx-obs->cx,dy=c->cy-obs->cy,cr=c->radius+obs->radius;
    double a=rv2,b=2.0*(dx*rvx+dy*rvy),ceq=dx*dx+dy*dy-cr*cr,disc=b*b-4.0*a*ceq;
    if(disc<0.0)return INFINITY;double t1=(-b-sqrt(disc))/(2.0*a),t2=(-b+sqrt(disc))/(2.0*a);if(t1>=0.0&&t1<=1.0)return t1;if(t2>=0.0&&t2<=1.0)return t2;return INFINITY;
}
int future_collision_check(const Trajectory *et,const Trajectory *ot,double sd,double *fct){
    *fct=INFINITY;int mn=fmin(et->num_points,ot->num_points);for(int i=0;i<mn;i++){double d=pp_distance(et->points[i].x,et->points[i].y,ot->points[i].x,ot->points[i].y);if(d<sd){*fct=et->points[i].t;return 1;}}return 0;
}
int rss_longitudinal_safety_check(double es,double ev,double ls,double lv,double rho,double ma,double mb,double Mb){
    double dm=rss_longitudinal_distance(ev,lv,rho,ma,mb,Mb);return(ls-es>=dm);
}
int rss_lateral_safety_check(double ed,double evd,double od,double ovd,double rho,double mla,double mlb,double vw){
    double dm=rss_lateral_distance(evd,ovd,rho,mla,mlb);return fabs(ed-od)>=dm+vw;
}
int is_safe_state(const VehicleState *ego,const VehicleState *others,int n,const VehicleParams *vp){
    for(int i=0;i<n;i++){double dx=others[i].pose.x-ego->pose.x,dy=others[i].pose.y-ego->pose.y;double d=sqrt(dx*dx+dy*dy),sd=safe_braking_distance(ego->vel.vx,1.0,vp->max_decel)+2.0;if(d<sd)return 0;}return 1;
}
int is_inevitable_collision(const VehicleState *ego,const VehicleState *obs,const VehicleParams *vp,double th){
    double md=INFINITY;for(double t=0;t<th;t+=0.1){double ex=ego->pose.x+ego->vel.vx*t,ey=ego->pose.y+ego->vel.vy*t;double ox=obs->pose.x+obs->vel.vx*t,oy=obs->pose.y+obs->vel.vy*t;double d=sqrt((ex-ox)*(ex-ox)+(ey-oy)*(ey-oy));if(d<md)md=d;}double sd=safe_braking_distance(ego->vel.vx,1.0,vp->max_decel)+2.0;return md<sd;
}
double minimum_safe_distance(double es,double ls,double rt,double mde,double mdl){return es*rt+es*es/(2.0*mde)-ls*ls/(2.0*mdl);}
double lane_safety_envelope(double lw,double vw,double speed,double mla){double dm=speed*speed/(2.0*mla);return(lw-vw)/2.0-dm;}
