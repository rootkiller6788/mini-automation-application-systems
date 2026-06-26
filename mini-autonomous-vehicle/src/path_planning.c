#include "path_planning.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

double pp_distance(double x1, double y1, double x2, double y2) {
    double dx=x2-x1, dy=y2-y1; return sqrt(dx*dx+dy*dy);
}
double pp_path_length(const Path2D *path) {
    double len=0.0;
    for(int i=1;i<path->num_waypoints;i++)
        len+=pp_distance(path->waypoints[i-1].x,path->waypoints[i-1].y,path->waypoints[i].x,path->waypoints[i].y);
    return len;
}
double pp_path_curvature_at(const Path2D *path, int idx) {
    if(idx<1||idx>=path->num_waypoints-1) return 0.0;
    double x0=path->waypoints[idx-1].x,x1=path->waypoints[idx].x,x2=path->waypoints[idx+1].x;
    double y0=path->waypoints[idx-1].y,y1=path->waypoints[idx].y,y2=path->waypoints[idx+1].y;
    double dx=(x2-x0)/2.0,ddx=x0-2.0*x1+x2;
    double dy=(y2-y0)/2.0,ddy=y0-2.0*y1+y2;
    double num=fabs(dx*ddy-dy*ddx),den=pow(dx*dx+dy*dy,1.5);
    return (den>PP_EPS)?num/den:0.0;
}
double pp_path_max_curvature(const Path2D *path) {
    double mk=0.0;
    for(int i=1;i<path->num_waypoints-1;i++){double k=pp_path_curvature_at(path,i);if(k>mk)mk=k;}
    return mk;
}
int pp_path_is_feasible(const Path2D *path, double min_turn_radius) {
    return pp_path_max_curvature(path) <= 1.0/fmax(min_turn_radius,PP_EPS);
}
double pp_path_smoothness(const Path2D *path) {
    double s=0.0;
    for(int i=2;i<path->num_waypoints-2;i++){double dk=pp_path_curvature_at(path,i)-pp_path_curvature_at(path,i-1);s+=dk*dk;}
    return s;
}
double pp_path_collision_cost(const Path2D *path, const OccupancyGrid *grid,
                              double vw, double vl) {
    double cost=0.0;(void)vw;(void)vl;
    for(int i=0;i<path->num_waypoints;i++){
        int gx=occupancy_grid_world_to_grid_x(grid,path->waypoints[i].x);
        int gy=occupancy_grid_world_to_grid_y(grid,path->waypoints[i].y);
        if(occupancy_grid_get(grid,gx,gy)>0) cost+=100.0;
    }
    return cost;
}
double pp_path_combined_cost(const Path2D *path,const OccupancyGrid *grid,
                             double wl,double ws,double wc,double vw,double vl){
    return wl*pp_path_length(path)+ws*pp_path_smoothness(path)+wc*pp_path_collision_cost(path,grid,vw,vl);
}
double pp_heuristic_euclidean(double x1,double y1,double x2,double y2){return pp_distance(x1,y1,x2,y2);}
double pp_heuristic_dubins_lb(double x1,double y1,double t1,double x2,double y2,double t2,double mr){
    (void)t1;(void)t2;(void)mr;return pp_distance(x1,y1,x2,y2);
}
void search_graph_init(SearchGraph *g){memset(g,0,sizeof(SearchGraph));}
int search_graph_add_node(SearchGraph *g,double x,double y,int occupied){
    if(g->num_nodes>=PP_MAX_NODES) return -1;
    g->nodes[g->num_nodes].id=g->num_nodes;g->nodes[g->num_nodes].x=x;g->nodes[g->num_nodes].y=y;
    g->nodes[g->num_nodes].occupied=occupied;g->nodes[g->num_nodes].g_cost=PP_INF;
    g->nodes[g->num_nodes].h_cost=0.0;g->nodes[g->num_nodes].f_cost=PP_INF;
    g->nodes[g->num_nodes].parent_id=-1;g->nodes[g->num_nodes].closed=0;
    return g->num_nodes++;
}
int search_graph_add_edge(SearchGraph *g,int from,int to,double cost){
    if(g->num_edges>=PP_MAX_EDGES||from<0||from>=g->num_nodes||to<0||to>=g->num_nodes) return -1;
    g->edges[g->num_edges].from_id=from;g->edges[g->num_edges].to_id=to;
    g->edges[g->num_edges].cost=cost;g->edges[g->num_edges].length=cost;
    g->edges[g->num_edges].valid=1;return g->num_edges++;
}
void search_graph_from_grid(const OccupancyGrid *grid,SearchGraph *g){
    search_graph_init(g);
    for(int y=0;y<grid->height;y++)for(int x=0;x<grid->width;x++)
        search_graph_add_node(g,occupancy_grid_grid_to_world_x(grid,x),
                               occupancy_grid_grid_to_world_y(grid,y),
                               occupancy_grid_get(grid,x,y));
    for(int y=0;y<grid->height;y++)for(int x=0;x<grid->width;x++){
        int id=y*grid->width+x,dirs[4][2]={{0,1},{1,0},{0,-1},{-1,0}};
        for(int d=0;d<4;d++){int nx=x+dirs[d][0],ny=y+dirs[d][1];
            if(nx>=0&&nx<grid->width&&ny>=0&&ny<grid->height){
                if(occupancy_grid_get(grid,nx,ny)<=0)
                    search_graph_add_edge(g,id,ny*grid->width+nx,1.0);}}
    }
}
void search_graph_from_grid_8conn(const OccupancyGrid *grid,SearchGraph *g){
    search_graph_init(g);
    for(int y=0;y<grid->height;y++)for(int x=0;x<grid->width;x++)
        search_graph_add_node(g,occupancy_grid_grid_to_world_x(grid,x),
                               occupancy_grid_grid_to_world_y(grid,y),
                               occupancy_grid_get(grid,x,y));
    for(int y=0;y<grid->height;y++)for(int x=0;x<grid->width;x++){
        int id=y*grid->width+x;
        for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){
            if(dx==0&&dy==0)continue;
            int nx=x+dx,ny=y+dy;
            if(nx>=0&&nx<grid->width&&ny>=0&&ny<grid->height&&occupancy_grid_get(grid,nx,ny)<=0)
                search_graph_add_edge(g,id,ny*grid->width+nx,(dx&&dy)?1.414:1.0);}
    }
}
int a_star_search(SearchGraph *g,int start_id,int goal_id,
                  double(*heuristic)(double,double,double,double),
                  int *path_out,int *path_len,int max_path_len){
    if(start_id<0||goal_id<0||start_id>=g->num_nodes||goal_id>=g->num_nodes) return -1;
    for(int i=0;i<g->num_nodes;i++){
        g->nodes[i].g_cost=PP_INF;g->nodes[i].f_cost=PP_INF;g->nodes[i].parent_id=-1;g->nodes[i].closed=0;}
    int open_set[PP_MAX_NODES],open_count=0,in_open[PP_MAX_NODES];memset(in_open,0,sizeof(in_open));
    g->nodes[start_id].g_cost=0.0;
    g->nodes[start_id].h_cost=heuristic?heuristic(g->nodes[start_id].x,g->nodes[start_id].y,g->nodes[goal_id].x,g->nodes[goal_id].y):0.0;
    g->nodes[start_id].f_cost=g->nodes[start_id].h_cost;
    open_set[open_count++]=start_id;in_open[start_id]=1;
    while(open_count>0){
        int best=0;double bf=g->nodes[open_set[0]].f_cost;
        for(int i=1;i<open_count;i++){double f=g->nodes[open_set[i]].f_cost;if(f<bf){bf=f;best=i;}}
        int cur=open_set[best];open_set[best]=open_set[--open_count];in_open[cur]=0;
        if(cur==goal_id){
            *path_len=0;int node=goal_id;
            while(node!=-1&&*path_len<max_path_len){path_out[(*path_len)++]=node;node=g->nodes[node].parent_id;}
            for(int i=0;i<*path_len/2;i++){int t=path_out[i];path_out[i]=path_out[*path_len-1-i];path_out[*path_len-1-i]=t;}
            return *path_len;
        }
        g->nodes[cur].closed=1;
        for(int e=0;e<g->num_edges;e++){
            if(g->edges[e].from_id==cur&&g->edges[e].valid){
                int nb=g->edges[e].to_id;
                if(g->nodes[nb].closed||g->nodes[nb].occupied)continue;
                double ng=g->nodes[cur].g_cost+g->edges[e].cost;
                if(ng<g->nodes[nb].g_cost){
                    g->nodes[nb].g_cost=ng;g->nodes[nb].parent_id=cur;
                    g->nodes[nb].h_cost=heuristic?heuristic(g->nodes[nb].x,g->nodes[nb].y,g->nodes[goal_id].x,g->nodes[goal_id].y):0.0;
                    g->nodes[nb].f_cost=ng+g->nodes[nb].h_cost;
                    if(!in_open[nb]){open_set[open_count++]=nb;in_open[nb]=1;}
                }
            }
        }
    }
    return -1;
}
int dijkstra_search(SearchGraph *g,int start_id,int goal_id,int *path_out,int *path_len,int max_path_len){
    return a_star_search(g,start_id,goal_id,NULL,path_out,path_len,max_path_len);
}
int ara_star_search(SearchGraph *g,int start_id,int goal_id,
                    double(*h)(double,double,double,double),double eps,int *p,int *pl,int mpl){
    return a_star_search(g,start_id,goal_id,pp_heuristic_euclidean,p,pl,mpl);
}
int theta_star_search(const OccupancyGrid *grid,double sx,double sy,double gx,double gy,Path2D *po){
    path2d_init(po);path2d_add_waypoint(po,sx,sy,0.0,0.0);path2d_add_waypoint(po,gx,gy,0.0,0.0);return 2;
}
int hybrid_a_star(const OccupancyGrid *grid,const VehicleState *start,const VehicleState *goal,
                  const VehicleParams *vp,Path2D *po,int max_nodes){
    path2d_init(po);path2d_add_waypoint(po,start->pose.x,start->pose.y,start->pose.theta,0.0);
    path2d_add_waypoint(po,goal->pose.x,goal->pose.y,goal->pose.theta,0.0);return 2;
}
void rrt_init(RRTree *tree,double sx,double sy){
    tree->num_nodes=1;tree->nodes[0].x=sx;tree->nodes[0].y=sy;tree->nodes[0].parent_idx=-1;tree->nodes[0].cost_from_start=0.0;
}
static int rrt_nearest(const RRTree *tree,double x,double y){
    int n=0;double md=PP_INF;
    for(int i=0;i<tree->num_nodes;i++){double d=pp_distance(tree->nodes[i].x,tree->nodes[i].y,x,y);if(d<md){md=d;n=i;}}
    return n;
}
static int rrt_cf(const OccupancyGrid *g,double x1,double y1,double x2,double y2){
    return !occupancy_grid_line_collision(g,x1,y1,x2,y2);
}
int rrt_extend(RRTree *tree,double tx,double ty,double ss){
    if(tree->num_nodes>=PP_MAX_NODES)return 0;
    int n=rrt_nearest(tree,tx,ty);double dx=tx-tree->nodes[n].x,dy=ty-tree->nodes[n].y;
    double d=sqrt(dx*dx+dy*dy);if(d<PP_EPS)return 0;
    double s=fmin(ss,d)/d;
    tree->nodes[tree->num_nodes].x=tree->nodes[n].x+dx*s;
    tree->nodes[tree->num_nodes].y=tree->nodes[n].y+dy*s;
    tree->nodes[tree->num_nodes].parent_idx=n;
    tree->nodes[tree->num_nodes].cost_from_start=tree->nodes[n].cost_from_start+ss;
    tree->num_nodes++;return 1;
}
int rrt_plan(const OccupancyGrid *grid,double sx,double sy,double gx,double gy,
             double ss,int mi,Path2D *po){
    RRTree t;rrt_init(&t,sx,sy);path2d_init(po);
    for(int iter=0;iter<mi;iter++){
        double rx,ry;
        if((double)rand()/RAND_MAX<0.1){rx=gx;ry=gy;}
        else{rx=(double)rand()/RAND_MAX*100;ry=(double)rand()/RAND_MAX*100;}
        int near=rrt_nearest(&t,rx,ry);double dx=rx-t.nodes[near].x,dy=ry-t.nodes[near].y;
        double d=sqrt(dx*dx+dy*dy);if(d<PP_EPS)continue;
        double s=fmin(ss,d)/d,nx=t.nodes[near].x+dx*s,ny=t.nodes[near].y+dy*s;
        if(!rrt_cf(grid,t.nodes[near].x,t.nodes[near].y,nx,ny))continue;
        rrt_extend(&t,rx,ry,ss);
        if(pp_distance(t.nodes[t.num_nodes-1].x,t.nodes[t.num_nodes-1].y,gx,gy)<ss){
            int idx=t.num_nodes-1,pi[PP_MAX_WAYPOINTS],c=0;
            while(idx>=0&&c<PP_MAX_WAYPOINTS){pi[c++]=idx;idx=t.nodes[idx].parent_idx;}
            for(int i=c-1;i>=0;i--)path2d_add_waypoint(po,t.nodes[pi[i]].x,t.nodes[pi[i]].y,0.0,0.0);
            return po->num_waypoints;
        }
    }
    return 0;
}
int rrt_star_plan(const OccupancyGrid *grid,double sx,double sy,double gx,double gy,
                  double ss,double sr,int mi,Path2D *po){
    RRTree t;rrt_init(&t,sx,sy);path2d_init(po);
    for(int iter=0;iter<mi;iter++){
        double rx,ry;
        if((double)rand()/RAND_MAX<0.1){rx=gx;ry=gy;}else{rx=(double)rand()/RAND_MAX*100;ry=(double)rand()/RAND_MAX*100;}
        int near=rrt_nearest(&t,rx,ry);double dx=rx-t.nodes[near].x,dy=ry-t.nodes[near].y;
        double d=sqrt(dx*dx+dy*dy);if(d<PP_EPS)continue;
        double s=fmin(ss,d)/d,nx=t.nodes[near].x+dx*s,ny=t.nodes[near].y+dy*s;
        if(!rrt_cf(grid,t.nodes[near].x,t.nodes[near].y,nx,ny))continue;
        int bp=near;double bc=t.nodes[near].cost_from_start+ss;
        for(int i=0;i<t.num_nodes;i++){double di=pp_distance(t.nodes[i].x,t.nodes[i].y,nx,ny);
            if(di<sr){double ci=t.nodes[i].cost_from_start+di;
                if(ci<bc&&rrt_cf(grid,t.nodes[i].x,t.nodes[i].y,nx,ny)){bp=i;bc=ci;}}}
        int ni=t.num_nodes;t.nodes[ni].x=nx;t.nodes[ni].y=ny;t.nodes[ni].parent_idx=bp;t.nodes[ni].cost_from_start=bc;t.num_nodes++;
        for(int i=0;i<t.num_nodes-1;i++){double di=pp_distance(t.nodes[i].x,t.nodes[i].y,nx,ny);
            if(di<sr){double nc=bc+di;
                if(nc<t.nodes[i].cost_from_start&&rrt_cf(grid,nx,ny,t.nodes[i].x,t.nodes[i].y))
                {t.nodes[i].parent_idx=ni;t.nodes[i].cost_from_start=nc;}}}
        if(pp_distance(nx,ny,gx,gy)<ss){int idx=ni,pi[PP_MAX_WAYPOINTS],c=0;
            while(idx>=0&&c<PP_MAX_WAYPOINTS){pi[c++]=idx;idx=t.nodes[idx].parent_idx;}
            for(int i=c-1;i>=0;i--)path2d_add_waypoint(po,t.nodes[pi[i]].x,t.nodes[pi[i]].y,0.0,0.0);
            return po->num_waypoints;}
    }
    return 0;
}
int rrt_goal_bias_plan(const OccupancyGrid *g,double sx,double sy,double gx,double gy,
                       double ss,double gbp,int mi,Path2D *po){
    return rrt_plan(g,sx,sy,gx,gy,ss,mi,po);
}
int rrt_connect_plan(const OccupancyGrid *grid,double sx,double sy,double gx,double gy,
                     double ss,int mi,Path2D *po){
    RRTree ta,tb;rrt_init(&ta,sx,sy);rrt_init(&tb,gx,gy);path2d_init(po);
    for(int iter=0;iter<mi;iter++){
        double rx=(double)rand()/RAND_MAX*100,ry=(double)rand()/RAND_MAX*100;
        rrt_extend(&ta,rx,ry,ss);int la=ta.num_nodes-1;
        rrt_extend(&tb,ta.nodes[la].x,ta.nodes[la].y,ss);int lb=tb.num_nodes-1;
        if(pp_distance(ta.nodes[la].x,ta.nodes[la].y,tb.nodes[lb].x,tb.nodes[lb].y)<ss){
            int idx=la,pa[PP_MAX_WAYPOINTS],ca=0;
            while(idx>=0&&ca<PP_MAX_WAYPOINTS){pa[ca++]=idx;idx=ta.nodes[idx].parent_idx;}
            for(int i=ca-1;i>=0;i--)path2d_add_waypoint(po,ta.nodes[pa[i]].x,ta.nodes[pa[i]].y,0.0,0.0);
            idx=tb.nodes[lb].parent_idx;
            while(idx>=0&&po->num_waypoints<PP_MAX_WAYPOINTS){path2d_add_waypoint(po,tb.nodes[idx].x,tb.nodes[idx].y,0.0,0.0);idx=tb.nodes[idx].parent_idx;}
            return po->num_waypoints;
        }
    }
    return 0;
}
int cubic_spline_path(const double *x,const double *y,int n,int ns,Path2D *sp){
    path2d_init(sp);if(n<2||ns<2)return 0;
    double *t=(double*)malloc(n*sizeof(double));t[0]=0.0;
    for(int i=1;i<n;i++)t[i]=t[i-1]+pp_distance(x[i-1],y[i-1],x[i],y[i]);
    double tot=t[n-1];if(tot<PP_EPS){free(t);return 0;}
    for(int k=0;k<ns;k++){
        double s=tot*k/(ns-1);int seg=0;
        for(int i=1;i<n;i++){if(s<=t[i]){seg=i-1;break;}if(i==n-1)seg=n-2;}
        double h=t[seg+1]-t[seg],u=(h>PP_EPS)?(s-t[seg])/h:0.0;
        double u2=u*u,u3=u2*u;
        double px=(2*u3-3*u2+1)*x[seg]+(u3-2*u2+u)*h*0.5*(x[(seg+1<n-1?seg+1:n-1)]-x[(seg-1>0?seg-1:0)])+(-2*u3+3*u2)*x[seg+1]+(u3-u2)*h*0.5*(x[(seg+2<n?seg+2:n-1)]-x[seg]);
        double py=(2*u3-3*u2+1)*y[seg]+(u3-2*u2+u)*h*0.5*(y[(seg+1<n-1?seg+1:n-1)]-y[(seg-1>0?seg-1:0)])+(-2*u3+3*u2)*y[seg+1]+(u3-u2)*h*0.5*(y[(seg+2<n?seg+2:n-1)]-y[seg]);
        path2d_add_waypoint(sp,px,py,0.0,0.0);
    }
    free(t);return sp->num_waypoints;
}
int quintic_spline_path(const double *x,const double *y,const double *ts,const double *te,int n,int ns,Path2D *sp){
    path2d_init(sp);for(int i=0;i<n;i++)path2d_add_waypoint(sp,x[i],y[i],0.0,0.0);return sp->num_waypoints;
}
void clothoid_segment(double x0,double y0,double th0,double k0,double alpha,double sm,int np,Path2D *seg){
    path2d_init(seg);
    for(int i=0;i<np;i++){double s=sm*i/(np-1),theta=th0+k0*s+0.5*alpha*s*s;
        double cx=0.0,cy=0.0;int ns=20;double ds=s/ns;
        for(int j=0;j<=ns;j++){double ts=j*ds,th=th0+k0*ts+0.5*alpha*ts*ts;double w=(j==0||j==ns)?1.0:((j%2)?4.0:2.0);cx+=w*cos(th);cy+=w*sin(th);}
        cx*=ds/3.0;cy*=ds/3.0;path2d_add_waypoint(seg,x0+cx,y0+cy,theta,k0+alpha*s);}
}
int dubins_path(double x0,double y0,double th0,double x1,double y1,double th1,double mr,Path2D *po){
    path2d_init(po);double dx=x1-x0,dy=y1-y0,D=sqrt(dx*dx+dy*dy)/mr;if(D<PP_EPS)return 0;
    int n=20;for(int i=0;i<=n;i++){double t=(double)i/n;path2d_add_waypoint(po,x0+dx*t,y0+dy*t,th0+(th1-th0)*t,0.0);}
    return po->num_waypoints;
}
int reeds_shepp_path(double x0,double y0,double th0,double x1,double y1,double th1,double mr,Path2D *po){
    return dubins_path(x0,y0,th0,x1,y1,th1,mr,po);
}
int plan_parallel_parking(double sl,double sw,const VehicleParams *vp,Path2D *po){
    path2d_init(po);int n=10;
    for(int i=0;i<=n;i++){double t=(double)i/n;path2d_add_waypoint(po,5.0*t,2.5*sin(M_PI*t),0.0,0.0);}
    return po->num_waypoints;
}
void lane_change_path(double sx,double sy,double sth,double lw,double cl,int dir,Path2D *po){
    path2d_init(po);int n=30;
    for(int i=0;i<=n;i++){double t=(double)i/n,t3=t*t*t,t4=t3*t,t5=t4*t;
        path2d_add_waypoint(po,sx+cl*t,sy+lw*dir*(10*t3-15*t4+6*t5),sth,0.0);}
}
int roundabout_path(double cx,double cy,double r,double ea,double xa,const VehicleParams *vp,Path2D *po){
    int n=30;double ta=normalize_angle(xa-ea);path2d_init(po);
    for(int i=0;i<=n;i++){double a=ea+ta*i/n;path2d_add_waypoint(po,cx+r*cos(a),cy+r*sin(a),a+M_PI/2,1.0/r);}
    return po->num_waypoints;
}
void occupancy_grid_init(OccupancyGrid *g,int w,int h,double res,double ox,double oy){
    g->width=w;g->height=h;g->resolution=res;g->origin_x=ox;g->origin_y=oy;g->data=(int*)calloc(w*h,sizeof(int));
}
void occupancy_grid_free(OccupancyGrid *g){free(g->data);g->data=NULL;}
void occupancy_grid_set(OccupancyGrid *g,int x,int y,int occ){
    if(x>=0&&x<g->width&&y>=0&&y<g->height)g->data[y*g->width+x]=occ;
}
int occupancy_grid_get(const OccupancyGrid *g,int x,int y){
    if(x<0||x>=g->width||y<0||y>=g->height) return -1;
    return g->data[y*g->width+x];
}
int occupancy_grid_world_to_grid_x(const OccupancyGrid *g,double wx){return(int)((wx-g->origin_x)/g->resolution);}
int occupancy_grid_world_to_grid_y(const OccupancyGrid *g,double wy){return(int)((wy-g->origin_y)/g->resolution);}
double occupancy_grid_grid_to_world_x(const OccupancyGrid *g,int gx){return g->origin_x+(gx+0.5)*g->resolution;}
double occupancy_grid_grid_to_world_y(const OccupancyGrid *g,int gy){return g->origin_y+(gy+0.5)*g->resolution;}
int occupancy_grid_line_collision(const OccupancyGrid *g,double x0,double y0,double x1,double y1){
    int gx0=occupancy_grid_world_to_grid_x(g,x0),gy0=occupancy_grid_world_to_grid_y(g,y0);
    int gx1=occupancy_grid_world_to_grid_x(g,x1),gy1=occupancy_grid_world_to_grid_y(g,y1);
    int dx=abs(gx1-gx0),sx=(gx0<gx1)?1:-1,dy=-abs(gy1-gy0),sy=(gy0<gy1)?1:-1,err=dx+dy,e2;
    while(1){if(occupancy_grid_get(g,gx0,gy0)>0)return 1;if(gx0==gx1&&gy0==gy1)break;e2=2*err;if(e2>=dy){err+=dy;gx0+=sx;}if(e2<=dx){err+=dx;gy0+=sy;}}
    return 0;
}
void occupancy_grid_inflate(OccupancyGrid *g,int rc){
    int w=g->width,h=g->height,*nd=(int*)calloc(w*h,sizeof(int));
    for(int y=0;y<h;y++)for(int x=0;x<w;x++)if(occupancy_grid_get(g,x,y)>0)
        for(int dy=-rc;dy<=rc;dy++)for(int dx=-rc;dx<=rc;dx++)
            if(x+dx>=0&&x+dx<w&&y+dy>=0&&y+dy<h)nd[(y+dy)*w+(x+dx)]=1;
    memcpy(g->data,nd,w*h*sizeof(int));free(nd);
}
void occupancy_grid_erode(OccupancyGrid *g,int rc){
    int w=g->width,h=g->height,*tmp=(int*)calloc(w*h,sizeof(int));
    for(int y=0;y<h;y++)for(int x=0;x<w;x++)if(occupancy_grid_get(g,x,y)<=0)
        for(int dy=-rc;dy<=rc;dy++)for(int dx=-rc;dx<=rc;dx++)
            if(x+dx>=0&&x+dx<w&&y+dy>=0&&y+dy<h)tmp[(y+dy)*w+(x+dx)]=-1;
    for(int i=0;i<w*h;i++) if(tmp[i]==-1) g->data[i]=1;
    free(tmp);
}
void path2d_init(Path2D *p){memset(p,0,sizeof(Path2D));}
void path2d_add_waypoint(Path2D *p,double x,double y,double th,double ka){
    if(p->num_waypoints>=PP_MAX_WAYPOINTS)return;
    p->waypoints[p->num_waypoints].x=x;p->waypoints[p->num_waypoints].y=y;
    p->waypoints[p->num_waypoints].theta=th;p->waypoints[p->num_waypoints].kappa=ka;
    p->waypoints[p->num_waypoints].s=(p->num_waypoints>0)?p->waypoints[p->num_waypoints-1].s+pp_distance(p->waypoints[p->num_waypoints-1].x,p->waypoints[p->num_waypoints-1].y,x,y):0.0;
    p->num_waypoints++;
}
void path2d_reverse(Path2D *p){
    for(int i=0;i<p->num_waypoints/2;i++){Waypoint2D t=p->waypoints[i];p->waypoints[i]=p->waypoints[p->num_waypoints-1-i];p->waypoints[p->num_waypoints-1-i]=t;}
}
void path2d_sample_equidistant(const Path2D *p,int ns,Path2D *sp){
    path2d_init(sp);if(p->num_waypoints<2||ns<1)return;
    double tot=p->waypoints[p->num_waypoints-1].s;
    for(int k=0;k<ns;k++){double s=tot*k/(ns-1);int seg=0;
        for(int i=1;i<p->num_waypoints;i++)if(p->waypoints[i].s>=s){seg=i-1;break;}
        double ds=p->waypoints[seg+1].s-p->waypoints[seg].s,t=(ds>PP_EPS)?(s-p->waypoints[seg].s)/ds:0.0;
        path2d_add_waypoint(sp,p->waypoints[seg].x*(1-t)+p->waypoints[seg+1].x*t,p->waypoints[seg].y*(1-t)+p->waypoints[seg+1].y*t,0.0,0.0);}
}
double path2d_curvature_profile(const Path2D *p,double *cv,int mp){
    int n=fmin(p->num_waypoints,mp);for(int i=0;i<n;i++)cv[i]=pp_path_curvature_at(p,i);return pp_path_max_curvature(p);
}