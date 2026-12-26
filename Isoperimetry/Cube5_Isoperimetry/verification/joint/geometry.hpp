#pragma once
#include "arith.hpp"
#include <map>
#include <thread>
#include <atomic>
#include <mutex>
#include <cstdio>
constexpr I ALO=69813170;
inline I fup(I q,I z,I x){return up(B(2)*AUP*(Q-q-z)+9*B(q)*x,2*Q);}
inline I maxF(I q,I r,I z,I x){return max(fup(q,z,x),fup(r,z,x));}
inline I rbound(I q,I z,bool right){
 // closed volume bounds allow no successful inward test for extremely small moments
 assert(q>=50000000&&q<=66700000&&z>=0&&q+z<=Q);
 auto active=[&](I x){return profile(x)>fup(q,z,x);};
 if(!active(right?VHI:VLO))return right?VLO:VHI;
 I l=right?VHI:0,r=right?Q/2:VLO;
 while(l+1<r){
  I t=(l+r)/2;
  if(active(t)==right)l=t;else r=t;
 }
 assert(active(right?l:r));return right?l:r;
}
struct Roots{
 I top,bot;
 I d()const{return max(I(0),bot-top);}
};
inline Roots rails(I q,I r,I z){
 return {rbound(q,z,false),rbound(r,z,true)};
}
struct Leg{
 I V,T,W,U;
 I value(I a,I b,I w,I v)const{return lo(a*V-b*T+w*W-v*U,Q);}
};
struct Box{
 I q,r,z,t,M; // [q,r] [z,t] and upper moment M
 I upperX(I x)const{return maxF(q,r,z,x);}
 vector<Leg> legs;
 bool fill(int mode,I p=Q,I second=-1,I extra=0){
  assert(mode==0||mode==1);
  legs.clear();
  int n=4-mode;
  I h=second<0?z:second,tot=max(n*h,(mode?q:Q)-t);
  if(tot>n*M||h>M)return false;
  Roots R[6]{};R[0]=rails(q,r,h);R[1]=rails(q,r,M);
  for(int l=0;l<n;l++)for(int k=0;l+k<n;k++){
   int mid=n-l-k;
   I u=tot-l*h-k*M;
   if(u<h*mid||u>M*mid)continue;
   Roots c=rails(q,r,u/mid);
   Leg v{};
   for(int j=0;j<n;j++){
    auto y=j<l?R[0]:j>=n-k?R[1]:c;
    if(j==0)v.W=y.d(),v.U=y.top;
    else v.V+=y.d(),v.T+=y.top;
   }
   if(mode)v.V+=2*Q*p/(9*r);
   v.V+=extra;
   legs.push_back(v);
  }
  assert(!legs.empty());return true;
 }
};
inline I Smax(I x,I f){
 I j=profile(x);
 return j<=f?Q:up(Q*f,j);
}
// Minimize (1+(h-1)s^2-cs)/sqrt(1-s^2), s in [0,d].
inline I radial(I h,I c,I d=Q){
 assert(0<c&&c<2*Q&&h>=c&&h<80*Q&&d>=0&&d<=Q);
 if(h==c&&d==Q)return 0;
 auto sign=[&](I t){return B(h-Q)*t*(2*Q*Q-t*t)+B(t-c)*Q*Q*Q;};
 I l=0,r=d;
 if(d<Q&&sign(d)<=0)l=d;
 else while(l+1<r){I a=(l+r)/2;if(sign(a)>0)r=a;else l=a;}
 I s=h<Q?r:l;
 B num=B(Q)*Q*Q+B(h-Q)*s*s-B(c)*r*Q;
 return num<=0?0:I(num/(Q*(root(Q*Q-l*l)+1)));
}
