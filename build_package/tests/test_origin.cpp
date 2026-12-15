#include "../src/motion_origin.h"
#include <cassert>
#include <iostream>
int main(){
  using namespace Launch;
  assert(decide(true,true,false,0,false).origin==INJECTED);
  assert(decide(true,false,true,HIT,false).origin==UNKNOWN);
  assert(decide(false,false,false,HIT,true).reason==SLOW);
  assert(decide(false,false,true,0,false).reason==INSUFFICIENT);
  assert(decide(false,false,true,0,true).reason==WEAK);
  assert(decide(false,false,true,AIR,false).origin==UNKNOWN);
  assert(decide(false,false,true,AIR,true).origin==WIND);
  assert(decide(false,false,true,BOUNCE,false).origin==REBOUND);
  assert(decide(false,false,true,HIT,true).origin==DIRECT);
  assert(decide(false,false,true,RELAY,true).origin==INDIRECT);
  assert(decide(false,false,true,RELAY|AIR,true).origin==MIXED);
  assert(decide(false,false,true,HIT|BOUNCE|AIR,true).reason==OVERLAP);
  assert(compressing(.1,.01,.02,.01) && !compressing(.1,0,.03,.01) && !compressing(0,.2,.2,.01));
  assert(relay(101,100,1,7,9) && !relay(101,100,0,7,9) && !relay(100,100,2,7,9));
  assert(!relay(101,100,2,7,7) && !relay(103,100,2,7,9));
  double w[WIDTH]={};
  hit(w,9,7,2,.2,7,9);hit(w,9,8,1,.2,8,9);assert(w[ROOT]==7);
  hit(w,9,6,2,.2,6,9);assert(w[ROOT]==6);
  double h[BOOK_SIZE]={},a[TERMS]={};
  for(int i=1;i<=9000;i++){
    next(h,4000)[WD]+=1.;
    const int count=sum(h,4000,a);
    assert(count==a[WD] && count<=4000);
    if(i<=4000)assert(count==i);else assert(count>=3501);
  }
  h[LENGTH]=0;next(h,4000)[WD]=5;
  assert(sum(h,4000,a)==1 && a[WD]==5);
  // m=2, dt/2=0.1, Fd=(2,0,0), Fc=(0,4,19.62), gravity balances z.
  double v0[]={1,1,0},v1[]={1.1,1.2,0},drag[]={2.,0.,0.},force[]={2.,4.,0.};
  std::fill_n(a,TERMS,0.);
  kick(a,2.,.1,v0,v1,drag,force);
  assert(std::abs(a[WD]-.21)<1e-14 && std::abs(a[WC]-.44)<1e-14);
  assert(std::abs(a[JCZ]-1.962)<1e-14 && std::abs(a[RE])<1e-14);
  for(int k=RX;k<=RZ;k++)assert(std::abs(a[k])<1e-14);
  std::cout<<"PASS: launch evidence, relay timing, conflicts, work, impulse, history bounds\n";
}
