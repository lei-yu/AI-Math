#include "arith.hpp"
// Lower ratio bound at b, using the smallest of the five normal moments.
// x=section volume divided by b. The possible normalized volumes in this
// calculation lie below 3b<1/2. The test uses upper and lower flux endpoints.
constexpr I K=3000, qstep=100000, ts=100000, beta_bound=98700000;
int main(){
 #ifdef LOWER_DIM
 constexpr I maxT=33400000;
 #else
 constexpr I maxT=20000000;
 #endif
 vector<I> J(3*K+1);
 for(I i=0;i<=3*K;i++){
  I x=i*Q/K;
  J[i]=min({
#ifndef LOWER_DIM
     root(x*root(I(B(32)*PI*x/81))),
#endif
     cubic(B(x)*x*Q),root(x*Q),9*Q*Q/(2*(PI+1))});
 }
 I boxes=0,marg=Q;
 for(I q=50000000;q<66700000;q+=qstep)
  for(I t=0;t<maxT;t+=ts){
   I sum=0,prev=0;
   for(I i=1;i<=3*K;i++){
    I f=Q-t+up((i<=K?q:q+qstep)*(i-K),K);
    I v=f*beta_bound>=J[i]*Q?0:proj(up(f*beta_bound,J[i]));
    sum+=min(prev,v);prev=v;
   }
   I m=2*sum/(9*K)-up(beta_bound*(t+ts),Q);
   marg=min(m,marg);boxes++;
   if(m<=0){cout<<"FAIL "<<q<<" "<<t<<" "<<m<<endl;return 1;}
  }
 cout<<"b, beta="<<beta_bound<<" checks="<<boxes<<" margin="<<marg<<" PASS"<<endl;
}
