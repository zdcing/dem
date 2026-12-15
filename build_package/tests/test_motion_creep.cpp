#include "motion_creep.h"
#include <cassert>
#include <cmath>
#include <iostream>
using namespace AeolianMotion;
int main(){
  double h[CREEP_SIZE];
  reset_creep(h);
  // Sustained horizontal motion qualifies only after a complete window.
  for(int i=0;i<20;++i){advance_creep(h,i,.001,.02*i*.001,0,.0003,.02,.5,.7);assert(!h[QUALIFIED]);}
  advance_creep(h,20,.001,.0004,0,.0003,.02,.5,.7);
  assert(h[QUALIFIED] && std::abs(h[COHERENCE]-1)<1e-12);
  assert(supported_state(.02,.02,.01,true,h[QUALIFIED])==1);
  // Reversal with tiny net displacement is bed activity, despite high speed.
  reset_creep(h);
  for(int i=0;i<=20;++i)advance_creep(h,i,.001,(i%2)*.000002,0,.0003,.02,.5,.7);
  assert(!h[QUALIFIED]);assert(supported_state(.02,.02,.01,true,h[QUALIFIED])==5);
  // A mostly reversing path may have sufficient net travel but low coherence.
  reset_creep(h);
  for(int i=0;i<=20;++i)advance_creep(h,i,.001,(i%2)*.0005+.00001*i,0,.0003,.02,.5,.7);
  assert(h[NET_DM]>.5 && h[COHERENCE]<.7 && !h[QUALIFIED]);
  // Vertical-only motion and deep supported activity are not surface creep.
  assert(supported_state(.02,0,.01,true,true)==5);
  assert(supported_state(.02,.02,.01,false,true)==5);
  assert(supported_state(.001,.001,.01,true,true)==0);
  // Coordinates are unwrapped, so crossing a periodic boundary remains smooth.
  reset_creep(h);
  for(int i=0;i<=20;++i)advance_creep(h,i,.001,.0599+.00002*i,0,.0003,.02,.5,.7);
  assert(h[QUALIFIED] && h[COHERENCE]>.9999);
  // Sorting/migration/restart must retain the full in-progress state.
  reset_creep(h);
  for(int i=0;i<=10;++i)advance_creep(h,i,.001,.00002*i,0,.0003,.02,.5,.7);
  double copy[CREEP_SIZE];std::copy(h,h+CREEP_SIZE,copy);
  for(int i=11;i<=20;++i){
    advance_creep(h,i,.001,.00002*i,0,.0003,.02,.5,.7);
    advance_creep(copy,i,.001,.00002*i,0,.0003,.02,.5,.7);
  }
  for(int i=0;i<CREEP_SIZE;++i)assert(copy[i]==h[i]);
  // Losing support/depth eligibility clears both qualification and history.
  reset_creep(h);assert(!h[QUALIFIED] && h[START_STEP]<0);
  advance_creep(h,100,.001,.01,0,.0003,.02,.5,.7);assert(!h[QUALIFIED]);
  std::cout<<"Motion creep tests passed\n";
}
