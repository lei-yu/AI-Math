// Build with g++ -std=c++17 -O3 elastic.cpp -o elastic
// Optional -fopenmp for parallel runs. Outward fixed-point rounding at 1/Q.
// Run uses [w,W], [d,D], [q0,q]. A here denotes the scalar coefficient C.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <cassert>
#include <cstdint>
#include <cstdlib>
using namespace std;
using I=long long;using B=__int128_t;
constexpr I Q=100000000,q3=66666667,pi0=314159265,pi1=pi0+1;
I down(B n,I d){assert(d>0);return n>=0?n/d:-((-n+d-1)/d);}
I up(B n,I d){return -down(-n,d);}
I root(I n){assert(n>=0);I t=sqrt(double(n));while(t*t>n)--t;while((t+1)*(t+1)<=n)++t;return t;}
I cube(B n){assert(n>=0);I t=cbrt(double(n));while(B(t)*t*t>n)--t;while(B(t+1)*(t+1)*(t+1)<=n)++t;return t;}
I flo(I a,I b){return down(B(a)*b,Q);}
I cei(I a,I b){return up(B(a)*b,Q);}
I J(I x,I w,I W){
 I a=root(I(B(32)*pi0*w*x/(81*Q))); // sqrt((32pi/81)*w*x)
 I b4=root(x*a); // fourth root of (32pi/81)*w*x^3
 I b3=cube(B(x)*x*Q);
 I b2=root(I(B(x)*Q*Q/W));
 I b1=I(B(9)*Q*Q*Q*Q/(B(2)*pi1*W*W));
 return min({b4,b3,b2,b1});
}

// z<= T=Q/Ti. a may be negative if crude.
I ming(I a,I b,I Ti){
 if(a<=0)return -1;
 if(b*2>=a)return a;
 assert(Ti>0);
 if(B(b)*(2*Ti+Q)>=B(a)*Ti)return 2*root(b*(a-b));
 B n=B(a)*Ti+B(b)*Q;
 if(n<0)return -1;
 return down(n,root(Ti*(Ti+Q))+1);
}
struct Run{
 I w,W,d,D,A,Z,q0,q,u,s,xi,low,m=Q;
 // Restricted conjugate H(p), capped at loss 1−(.864/w)^3.
 I Ht(I p,I p0,I p1)const{
  // tangent at exact κ0 rounded, with variable d lower d and p endpoints.
  I k=q0+down(d*p,s);
  I k0=max(q3,q0+down(d*((p0+p1)/2),s));
  k0=min(k0,down(w*(q3-1),86400000)); assert(k0>=q3);
  // 4/27k0² -8(k-k0)/27k0³ = (12k0-8k)/27k0³
  assert(12*k0>8*k);
  return k-Q+I(B(12*k0-8*k)*Q*Q*Q/(B(27)*k0*k0*k0));
 }
 bool setup(){
   auto good=[&](I x){return J(x,w,W)>D+cei(q,x);};
   if(!good(Q))return false;
   I l=0,r=Q;
   while(l+1<r){I x=(l+r)/2;if(good(x))r=x;else l=x;}u=r+1000;
   l=Q;r=285000000;
   while(l+1<r){I x=(l+r)/2;if(good(x))l=x;else r=x;}s=l-30000;
   xi=flo(Z,d);
   if(u>=Q || s<=Q || !good(u) || !good(s))return false;
   low=Q;
   return true;
 }
 I F(I x,I v) const{return v+cei(q,x);}
 I ti(I x)const{
   I f=F(x,D),j=J(x,w,W);
   assert(j>f);
   return min<I>(10*Q,down(B(j*j-f*f)*Q,f*f));
 }
 bool left(I y)const{
   // D0(x)=d(1-x/s)/F decreasing, minimum on [x,y] at y,d
   I delta=down(B(d)*(s-y)*Q,s*F(y,d));
   return 2*(Q-A)*(Q+xi+root(xi*(2*Q+xi)))>=Q*(2*Q-delta);
 }
 bool cell(I x,I y,I inv,I p0,I p1,I &r0,I&r1){
   // lower tangent using arbitrary S, D0
   double f0=(x+y)*.5, d0=(d+D)*.5,p=(p0+p1)*.5/Q;
   double E=(d0*(1-p*f0/s))/(d0+(2./3)*f0);
   double G=(A*1./Q)*d0*(1-f0/s)/(d0+(2./3)*f0);
   double e=E*(2-E),h=E-G;
   // pick z0 approximate minimizer
   double t=double(Q)/inv;
   auto dir=[&](double z){return h*(2+z)-1-double(xi)/Q+(1-e)/sqrt(1+e*z);};
   double z=t;
   if(dir(t)>0){
    z=0;
    if(dir(0)<0){
     double l=0.0,r=t;
     for(int j=0;j<25;j++){
      double g=.5*(l+r);
      if(dir(g)<0)l=g;else r=g;
     }
     z=.5*(l+r);
    }
   }
   I D0=clamp(I(round(Q*E)),I(0),Q);
   I S=max(Q,I(round(Q*sqrt(1+e*z))));
   if(S>8*Q)return false;
   I a=Q+xi-up(S*S+Q*Q,2*S);
   I eta=Q-up((Q-D0)*Q,S);
   I loss=up(D0*D0,2*S);
   auto chk=[&](I p){
    I b=3*Q;
    for(I r:{x,y}){
     // b = ((eta−A)(s−x)+eta(1−p)x) * d/s/F
     I n=(eta-A)*(s-r)+flo(eta,Q-p)*r;
     I f=n>=0?F(r,d):D+flo(q0,r);
     I v=down(B(n)*(n>=0?d:D),s*f);
     b=min(b,v-loss);
    }
    return ming(a,b,inv);
   };
   r0=chk(p0);r1=chk(p1);
   return min(r0,r1)>=0;
 }
 bool check(int N,int K){
  if(!setup() || !left(u))return false;

  vector<I> x(N+1),Ti(N+1);
  for(I i=0;i<=N;i++){
    x[i]=u+down(B(s-u)*i*i*(3*N-2*i),I(N)*N*N);
    Ti[i]=ti(x[i]);assert(Ti[i]>0);
  }
  for(int k=0;k<max(1,K);k++){
   I p0=K?Q*k/K:Q,p1=K?Q*(k+1)/K:Q;
   I f0=0,f1=0;
   for(int i=0;i<N;i++){
    I r0,r1;
    if(!cell(x[i],x[i+1],min(Ti[i],Ti[i+1]),p0,p1,r0,r1)&&!cell(x[i],x[i+1],min(Ti[i],Ti[i+1]),p1,p1,r0,r1)){m=-10;return false;}
    f0+=r0*(x[i+1]-x[i]);f1+=r1*(x[i+1]-x[i]);
   }
   I tmax=Q-q0-d;
   I coeff=flo(A,Q-up(Q*Q,s))-cei(Z,tmax);
   I B0=flo(coeff,coeff>=0?d:D);
   auto sum=[&](I p,I f){
    I e=f/Q-u;
    return min<I>(e,B0+(K?Ht(p,p0,p1):0)+down(2*w*e,9*Q));
   };
   I score=min(sum(p0,f0),sum(p1,f1));
   low=min(low,score);
   if(score<=0){m=score;return false;}
  }
  m=low;
  return true;
 }
};
struct Result{I count=0,score=Q;};
Result process(I w,I W,I d,I D,I a,I z,I q0,I q,bool comparison){
 I h=max(4*(D-d),W-w);
 auto [N,K]=h>=1000000?pair{96,6}:h>=200000?pair{180,10}:h>=80000?pair{300,14}:h>=30000?pair{500,21}:q0>=q3-1?pair{800,30}:pair{1150,42};
 Run r{w,W,d,D,a,z,q0,q};
 if(r.check(N,comparison?K:0))return {1,r.m};
 if(h<100){
  printf("Failure w[%lld,%lld] d[%lld,%lld] A%lld Z%lld m%lld u%lld s%lld\n",w,W,d,D,a,z,r.m,r.u,r.s);fflush(stdout);exit(1);
 }
 Result m,n;
 if(W-w>=4*(D-d)){
  I t=(w+W)/2;
  m=process(w,t,d,D,a,z,q0,q,comparison);
  n=process(t,W,d,D,a,z,q0,q,comparison);
 }else{
  I t=(d+D)/2;
  m=process(w,W,d,t,a,z,q0,q,comparison);
  n=process(w,W,t,D,a,z,q0,q,comparison);
 }
 return {m.count+n.count,min(m.score,n.score)};
}
int main(){
 #ifdef NDEBUG
 #error "Enable assertions"
 #endif
 I ds[]={1500000,4000000,6000000,8000000,10000000,11500000,13333334};
 I As[]={42000000,49000000,53000000,56000000,56500000,60000000};
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<10;j++){
   bool cp=j<6;
   int i=cp?j:j-6;
   I w=cp?89000000:80570000,W=cp?Q:89000000;
   I d=ds[i],D=ds[i+1];
   Result T=process(w,W,d,D,As[i],i<5?2*Q:180000000,q3-1,q3,cp);
   printf("Case %d d[%lld,%lld] count %lld min %lld\n",j,d,D,T.count,T.score);fflush(stdout);
 }
}
