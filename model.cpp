#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <cassert>
using namespace std;
struct C {
 double H=1500,e=.68,w=.55,F=3;
 double E=1800,D=.85,gv=0,gh=0;
 int mask=3; // vertical=1, lateral=2
 bool split=true,loss=false;
 int branch=0; // 1=additive carry, 2=ratio carry, 3=loss, 4=softening
 int offset=14;
 double U() const{return 128*(.64+.36*w);}
 double A(double t) const{return t<=F?0:E*pow(-expm1(-(t-F)/14),1.35);}
};
struct State{double k=0,p=0,d=0;};
State operator+(State a, State b){return {a.k+b.k,a.p+b.p,a.d+b.d};}
State operator*(State a,double s){return {a.k*s,a.p*s,a.d*s};}
struct EQ{double eps,P,V;};
struct R{double t[3]={NAN,NAN,NAN},d365=NAN,dend=0,margin=NAN,instant=NAN,res=0,v=NAN,h=NAN;};
struct Run{
 C c;
 double ef=0,pf=0;
 double pa=0,ha=0,ma=0,ratio=0,anchor=NAN;
 R r;
 EQ solve(double z,double damage,double M){
  const double L=.027*c.H,K=30000*max(1-damage,.015),J=(1-c.e)*K;
  double x=(L+J*z)/(2800+J);
  if(x<z)x=L/2800;
  double a=ef+c.gv;
  if((c.mask&1)&&M>0&&x>a){
   // monotone piecewise equilibrium, including slack pillar and compaction cap
   double lo=a,hi=x;
   for(int n=0;n<55;n++){
    double s=x-a,q=max(1-s/.12,.12);
    double f=2800*x+J*max(x-z,0.)+c.e*M*s/q-L;
    if(abs(f)<1e-11)break;
    if(f>0)hi=x;else lo=x;
    double next=x-f/(2800+(x>z?J:0)+c.e*M/(q>.12?q*q:q));
    x=next>lo&&next<hi?next:.5*(lo+hi);
   }
  }
  double s=max(x-a,0.);
  double P=K*max(x-z,0.),V=(c.mask&1)?M*s/max(1-s/.12,.12):0;
  r.res=max(r.res,abs((1-c.e)*P+c.e*V+2800*x-L));
  return {x,P,V};
 }
 State derivative(State y,double age,double &eps,bool save=false){
  double M=c.A(age),u=c.U();
  auto g=solve(y.k+y.p,y.d,M);eps=g.eps;
  double h=0;
  if(c.mask&2){
   if(c.split)h=.85*M*max(0.,c.D*(y.p-pf)-c.gh);
   else{
    double s=max(eps-ef-c.gv,0.);
    if(s>0)h=.55*M*s/max(1-s/.12,.12)+.85*M*max(0.,.85*(eps-ef)-.30*c.gv);
   }
  }
  if(ma>0 && c.branch){
    double dp=max(y.p-pa,0.);
    if(c.branch==1)h=M*(ha/ma+.7225*dp);
    if(c.branch==2)h=M*(ha/ma+ratio*dp);
    if(c.branch==3)h=0;
    if(c.branch==4)h=ha*exp(-dp/.0005);
    if(c.branch>=5){
      double scale=.00025*(1<<(c.branch-5)),q=dp/scale;
      h=M*(ha/ma+.7225*dp)*exp(-q*q);
    }
  }
  if(c.loss&&age>=365)h=0;
  double b=.72*u+4.5*h,stress=g.P/max(1-y.d,.05);
  if(save){
   r.d365=y.d;r.instant=b-stress;r.h=h;r.v=g.V;
   if(c.split){
    double lo=y.p,hi=y.k+y.p;
    for(int n=0;n<60;n++){
     double m=(lo+hi)/2;
     if(solve(m,y.d,c.E).P>=85000*(m-y.p))lo=m;else hi=m;
    }
    r.margin=b-solve(lo,y.d,M).P/(1-y.d);
   }
  }
  double v=max(0.,stress/b-.65),q=max(0.,(stress-b)/(.38*u));
  return {(g.P-85000*y.k)/650000,2.8e-5*v*v*v,q>0?.014*pow(q,2.6)/pow(max(1-y.d,.06),1.6):0};
 }
 R run(double dt,int order,int W=1460){
  int N=lround(W/dt),fill=lround(c.F/dt);
  assert(abs(N*dt-W)<1e-8&&abs(fill*dt-c.F)<1e-8);
  State y;
  double eps=0,last=0,targets[]={.70,.80,.85};
  for(int i=0;i<=N;i++){
   double t=i*dt;
   if(i==fill){ef=order<=0?last:solve(y.k+y.p,y.d,0).eps;pf=y.p;}
   if(c.branch && i==lround((c.F+c.offset)/dt)){
    derivative(y,t,eps,true);anchor=ha=r.h;pa=y.p;ma=c.A(t);
    ratio=pa-pf>1e-14?ha/(ma*(pa-pf)):0;
   }
   if(i==lround(365/dt))derivative(y,t,eps,true);
   if(i==N)break;
   int sub=y.d>.25?8:1;
   double h=dt/sub;
   for(int j=0;j<sub;j++){
    double now=t+j*h;
    State k1=derivative(y,order==0&&j? t+h:now,eps);
    if(j==0)last=eps;
    State next=y+k1*h;
    double right=c.loss&&i+1==lround(365/dt)&&j==sub-1?nextafter(365.,0.):now+h;
    if(order==2)next=y+(k1+derivative(next,right,eps))*(h*.5);
    if(order==4){
     State k2=derivative(y+k1*(h/2),now+h/2,eps);
     State k3=derivative(y+k2*(h/2),now+h/2,eps);
     State k4=derivative(y+k3*h,now+h,eps);
     next=y+(k1+k2*2+k3*2+k4)*(h/6);
    }
    if(!isfinite(next.d+next.k+next.p)||next.d<y.d)abort();
    for(int k=0;k<3;k++)
     if(isnan(r.t[k])&&next.d>=targets[k])
      r.t[k]=order>=-1&&order<=0?t+dt:now+h*(targets[k]-y.d)/(next.d-y.d);
    y=next;
    if(y.d>=.85){r.dend=min(y.d,.9);return r;}
   }
  }
  r.dend=y.d;return r;
 }
};
#ifndef MATCHED
int main(){
 puts("set,H,e,w,fill,modulus,dilation,gv,gh,mask,split,order,step,t70,t80,t85,d365,end_damage,margin,instant,residual,v365,h365");
 auto go=[](const char* id,C c,double dt,int order=2){
   auto r=Run{c}.run(dt,order);
   assert(r.res<1e-7);
   printf("%s,%g,%g,%g,%g,%g,%g,%g,%g,%d,%d,%d,%g,%.11g,%.11g,%.11g,%.11g,%.11g,%.11g,%.11g,%.11g,%.11g,%.11g\n",id,c.H,c.e,c.w,c.F,c.E,c.D,c.gv,c.gh,c.mask,c.split,order,dt,r.t[0],r.t[1],r.t[2],r.d365,r.dend,r.margin,r.instant,r.res,r.v,r.h);
   return r;
 };
 for(int mask=0;mask<4;mask++){
  C c;c.mask=mask;c.split=false;
  auto a=go("legacy",c,.02,0);
  assert(mask>=2?isnan(a.t[2]):abs(a.t[2]-(mask?160.52:108.16))<1e-5);
  go("clock_only",c,.02,-1);
  go("interpolate",c,.02,-2);
  go("placement",c,.02,1);
  for(bool b:{false,true}){
   c.split=b;
   for(double dt:{.1,.05,.025,.0125,.00625})go("steps",c,dt);
   go("reference",c,.00625,4);
  }
 }
 using V=vector<double>;
 for(bool hold:{false,true})
 for(double z:hold?V{1375,1475,1525,1625}:V{1300,1400,1450,1500,1550,1600,1700})
 for(double e:hold?V{.65,.71}:V{.62,.68,.74})
 for(double w:hold?V{.475,.625}:V{.40,.55,.70})
 for(double F:hold?V{7,21}:V{3,14})
 for(int m=0;m<4;m++){
   C c{z,e,w,F};c.mask=m;
   const char *id=hold?"interlaced":"grid";
   c.split=false;go(id,c,.05);
   c.split=true;auto r=go(id,c,.05);
   go(id,c,.025);
   if((m&2)&&r.h>0&&r.margin>1e-7){
    c.loss=true;go("remove",c,.05);
   }
 }
 for(double E:{900.,1800.,3600.})for(double D:{0.,.425,.85,1.7})
 for(double gv:{0.,.0005,.002})for(double gh:{0.,.0001,.0005}){
  C c;c.E=E;c.D=D;c.gv=gv;c.gh=gh;go("sensitivity",c,.05);
 }
}
#else
int main(){
 puts("group,H,e,w,F,mask,offset,branch,step,anchor,scale,plastic,t85,damage_end,res");
 using V=vector<double>;
 for(bool hold:{false,true})
 for(double z:hold?V{1375,1475,1525,1625}:V{1300,1400,1450,1500,1550,1600,1700})
 for(double e:hold?V{.65,.71}:V{.62,.68,.74})
 for(double w:hold?V{.475,.625}:V{.40,.55,.70})
 for(double F:hold?V{7,21}:V{3,14})
 for(int m:{2,3})for(int off:{7,14,28})for(int b=0;b<=7;b++){
   if(b==0&&off!=14)continue;
   if(b>=5&&off!=14)continue;
   for(double dt:{.05,.025}){
   if(dt==.025&&(off!=14||m!=3))continue;
   C c{z,e,w,F};c.split=false;c.mask=m;c.offset=off;c.branch=b;
   Run sim{c};
   auto r=sim.run(dt,2);
   assert(r.res<1e-7);
   printf("%d,%g,%g,%g,%g,%d,%d,%d,%g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",hold,z,e,w,F,m,off,b,dt,sim.anchor,sim.ratio,isfinite(sim.anchor)?sim.pa-sim.pf:NAN,r.t[2],r.dend,r.res);
   }
 }
}
#endif
