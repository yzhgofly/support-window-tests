#define main previous_main
#include "model.cpp"
#undef main
int main(){
 if(!getenv("GITHUB_ACTIONS")) return 2;
 puts("E,D,H,e,w,F,dt,split,mask,t70,t80,t85,residual");
 for(double E:{200.,400.,800.,1800.})
 for(double D:{0.,.425,.85,1.7})
 for(double H:{1300.,1400.,1450.,1500.,1550.,1600.,1700.})
 for(double e:{.62,.68,.74}) for(double w:{.4,.55,.7}) for(double F:{3.,14.}){
   if(D!=.85 && !(H==1500&&e==.68&&w==.55&&F==3))continue;
   for(double dt:{.05,.025}) for(int split:{0,1})for(int mask:{1,2}){
     C c{H,e,w,F};c.mask=mask;c.split=split;c.E=E;c.D=D;
     auto r=Run{c}.run(dt,2);
     assert(r.res<1e-7);
     printf("%g,%g,%g,%g,%g,%g,%g,%d,%d,%.12g,%.12g,%.12g,%.12g\n",E,D,H,e,w,F,dt,split,mask,r.t[0],r.t[1],r.t[2],r.res);
   }
 }
}
