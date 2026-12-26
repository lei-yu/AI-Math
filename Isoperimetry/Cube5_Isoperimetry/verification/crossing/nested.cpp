#ifdef NDEBUG
#error "Enable assertions"
#endif
// Projection estimate on the support of disk fibers at a.
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <climits>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using I=long long;
using B=__int128_t;
constexpr I S=100000000, pi=314159265;
I up(B x,I y){assert(x>=0&&y>0);return (x+y-1)/y;}
I root(I x){assert(x>=0);I a=sqrt((double)x);while(a*a>x)--a;while((a+1)*(a+1)<=x)++a;return a;}
I J(I x){return min(S,root(pi*min(x,S-x)));}
I quad(I l,I m,I N){
 if(l>=m)return 0;
 I a=J(l)+1,b=J(m)+1;
 I u=l,j0=0,r0=0,e0=0;
 I total=0;
 for(I i=0;i<=N;i++){
  I v=l+(m-l)*i*i*(3*N-2*i)/(N*N*N);
  I j=J(v);
  I e=up(a*(m-v)+b*(v-l),m-l);
  I x=e<j?up(e*S,j):S;
  I r=root(S*S-x*x);
  if(i&&e<=j&&e0<=j0&&min(j,j0)>0){
    I p=up(abs(j-j0)*abs(r0-r),6*min(j,j0));
    total+=(v-u)*max<I>(0,(r0+r)/2-p);
  }
  u=v;j0=j;r0=r;e0=e;
 }
 return total/S;
}
#include "upper.hpp"
I down(B x,I y){return x>=0?x/y:-up(-x,y);}
constexpr I unit=100000; // prefix step .001
struct Lin{I c=0,a=0,b=0;};
struct Gain{
 vector<array<Lin,501>> v;
 I qstep;
 void init(int side,int fine=0){
  I st=fine?10000:25000;
  qstep=st;
  vector<I> d{0,35000000};
  for(I t=40000000;t<=60000000;t+=(fine?20000:100000))d.push_back(t);
  d.push_back(70000000);d.push_back(S);
  int n=d.size()-1;v.resize(n);
  #pragma omp parallel for schedule(dynamic)
  for(int i=0;i<n;i++){
   I y=d[i+1],z=d[i];
   I kk=pi*y/(4*S);
   Lin t;
   for(I u=S/2;u>8000000;u-=st){
     I x=u-st;
     I p=J(x)+1,q=J(u)+1;
     I L=min(S,up(p*S,root(pi*x)));
     if(x*S>up(B(pi)*y*y,4*S)){
       I arc=kk+x*S/y;
       L=min(S,up(p*S,arc));
     }
     I r=min<I>(60000000,29*max<I>(0,z-u)/10);
     I r2=up(r*r,S),r4=up(r2*r2,S),r6=up(r2*r4,S);
     I c=S-up(r2,6)-up(r4,40)-up(r6,56)+r*(z-u)/S;
     I ratio=min<I>(S,max({L,up(q*S,c),up(q*S,root(pi*(S-u)))}));
     // lower tangent in chord variable r0 for radical increment f(r0)
     if(ratio<S){
      I chord=side?82000000-(x-23000000)*19/100:71000000+(x-17000000)*20/100;
      I a=min<I>(94000000,chord*S/q);
      I u0=root(S*S-a*a),v0=root(S*S-up(B(a)*a*ratio*ratio,S*S));
      I d1=max<I>(0,a*S/(u0+1)-up(B(a)*ratio*ratio,S*v0));
      I cost=up(a*S,u0)-I(B(a)*ratio*ratio/(S*(v0+1)));
      I h=d1*S/q;
      t.c+=v0-u0-1-up(cost*a,S);
      t.a+=h*(2*S-x-u)/(2*S);
      t.b+=h*(u+x)/(2*S);
     }
     if(x%unit==0)v[i][x/unit]=t;
   }
  }
 }
 I extra(I l,I m,I a,I b,I lo,I hi)const{
   I i=max<I>(80,up(lo,unit)),j=min<I>(500,hi/unit);
   if(j<=i)return 0;
   I x=down(a*m-b*l,m-l),y=down(b*(S-l)-a*(S-m),m-l);
   if(min(x,y)<0)return 0;
   I ans=S;
   for(auto& r:v){
    auto u=r[i],z=r[j];
    I t=u.c-z.c+I((B(u.a-z.a)*x+B(u.b-z.b)*y)/S);
    ans=min(ans,down(t*qstep,S));
   }
   return max<I>(0,ans);
 }
} L[2];
I count0=0,leaves=0,steps=0;
bool solve(I l,I L0,I m,I M,int dep){
 if(3*(M-l)<S)return true;
 I s=max(l,I(35000000)),e=min(M,I(58000000));
 if(s>e)return true;
 ++count0; if(count0%1000000==0){printf("nodes%lld l%lld m%lld dep%d\n",count0,l,m,dep);fflush(stdout);}
 I n=dep<9?32:dep<16?96:dep<22?256:dep<27?512:1024;
 I a=J(l),b=J(M),d=quad(L0,m,n);
 I add0=L[0].extra(l,M,a,b,L0,m),add1=L[1].extra(S-M,S-l,b,a,S-m,S-L0);
 d+=add0+add1;
 steps+=n;

 I eta=dep<17?30000:dep<23?10000:dep<28?3000:500;
 auto pass=[&](auto&&self,I u,I v)->bool{
   I C=min(a*(M-u)+b*(u-l),a*(M-v)+b*(v-l))/(M-l);
   I target=p_upper(u,v);
   if(2*d<=C?3*C*C+6*d*d>2*target*target:C+d>target)return true;
   if(v-u<=eta){
    if(dep>35)printf("unresolved %lld %lld %lld %lld x%lld add%lld %lld R%lld target%lld nodes%lld\n",l,L0,m,M,u,add0,add1,2*d<=C?root(3*C*C/2+3*d*d):C+d,target,count0);
    return false;
   }
   return self(self,u,(u+v)/2)&&self(self,(u+v)/2,v);
 };
 if(pass(pass,s,e)){++leaves;return true;}
 if(dep>35)return false;
 if(L0-l>M-m){I z=(l+L0)/2;return solve(l,z,m,M,dep+1)&&solve(z,L0,m,M,dep+1);}
 I z=(m+M)/2;return solve(l,L0,m,z,dep+1)&&solve(l,L0,z,M,dep+1);
}
int main(int argc,char**argv){
 L[0].init(0,argc>1);L[1].init(1,argc>1);
 bool ok=solve(8550000,58000000,35000000,S,0);
 printf("ok %d omega nodes %lld leaves %lld steps %lld\n",int(ok),count0,leaves,steps);
 return !ok;
}
