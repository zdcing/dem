#include "../src/motion_diagnostics.h"
#include <cassert>
#include <iostream>
int main(){
  using namespace MotionV3;
  using namespace AeolianMotion;
  Criteria c;
  assert(!c.accepts(0,true) && c.accepts(.05,false));
  assert(!c.accepts(.04,false) && c.accepts(.02,true) && !c.accepts(.019,true));
  double h[CREEP_SIZE],x[HISTORY_SIZE],old[CREEP_SIZE];
  const double d=.0002,dt=5.e-7;
  auto run=[&](int gaps,int length,bool reverse=false){
    clear(h,x);reset_creep(old);
    for(int i=0;i<=10000;++i){
      const bool loss=i>=1 && i<gaps*100 && i%100>=1 && i%100<=length;
      const double px=.02*dt*(reverse && i>5000?10000-i:i);
      if(loss)reset_creep(old);else advance_creep(old,i,dt,px,0,d,.005,.25,.7);
      const bool pending=advance(h,x,c,!loss,true,i,dt,px,0,0,d,.005,.25,.7);
      assert(pending==loss);
    }
  };
  run(100,10);assert(!old[QUALIFIED] && h[QUALIFIED] && std::abs(x[RATIO]-.9)<1.e-12);
  run(100,11);assert(!h[QUALIFIED]);
  run(0,0,true);assert(!h[QUALIFIED]);
  run(0,0);assert(h[QUALIFIED] && old[QUALIFIED]);
  auto sample=[&](int i,bool supported,bool near,double z){
    return advance(h,x,c,supported,near,i,dt,0,0,z,d,.005,.25,.7);
  };
  for(int i=1;i<200;i++)assert(sample(10000+i,false,true,0));
  assert(!sample(10200,false,true,0) && h[START_STEP]<0);
  sample(10201,true,true,0);assert(!sample(10202,false,true,.11*d) && h[START_STEP]<0);
  sample(10203,true,true,0);assert(sample(10204,false,true,.08*d));
  sample(10205,true,true,.11*d);assert(h[START_STEP]==10205);
  sample(10206,true,false,0);assert(h[START_STEP]<0);
  double zero[]={0.,0.,0.},n[]={0.,0.,1.},v[]={1.,0.,0.},spin[]={0.,1.,0.};
  assert(slip_class(slip(v,zero,spin,zero,n,1.,1.))==ROLL);
  assert(slip_class(slip(v,zero,zero,zero,n,1.,1.))==SLIDE);
  assert(slip_class(slip(zero,zero,zero,zero,n,1.,1.))==UNDEFINED);
  assert(slip_class(.5)==MIXED);
  for(int j=0;j<bins-1;j++){
    assert(bin(edges[j],edges)==j && bin(edges[j]+1.e-8,edges)==j+1);
  }
  std::cout<<"PASS: support hysteresis, short gaps, occupancy, reversals, slip, 14 bins\n";
}
