#ifdef NDEBUG
#error "Enable assertions"
#endif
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
using Z=long long;using W=__int128_t;
constexpr Z B=100000000,P=314159265,step=1000;
Z up(Z a,Z b){assert(a>=0&&b>0);return (a+b-1)/b;}
Z rt(Z x){assert(x>=0);Z a=sqrt(double(x));while(a*a>x)--a;while((a+1)*(a+1)<=x)++a;return a;}
Z J(Z s,int dim=4){
 Z z=min(s,B-s);
 Z y=min(B,rt(P*z));
 W c=W(9)*P*z*z/2;
 if(W(y)*y*y>c){
    y=cbrt(double(c));
    while(W(y)*y*y>c)--y;
    while(W(y+1)*(y+1)*(y+1)<=c)++y;
 }
 if(dim==3)return y;
 W f=W(8)*P*P/B*z*z*z;
 if(W(y)*y*y*y>f){
   y=sqrt(sqrt(double(f)));
   while(W(y)*y*y*y>f)--y;
   while(W(y+1)*(y+1)*(y+1)*(y+1)<=f)++y;
 }
 return y;
}
Z A[100001],C[100001];
Z low(Z v){return A[v/step];}
Z G(Z x,Z a){
 if(a>=B/2)return B;
 if(W(B-a)*x*x>=W(B-2*a)*B*B)return rt(4*a*(B-a));
 return (B*B-Z((W(B-a)*x*x+B-1)/B))/(rt(B*B-x*x)+1);
}
Z integ(Z b,Z x,int n){
 if(x<=b)return 0;
 Z fl=J(b,3)+1,fr=J(x,3)+1,S=0,l=b,j=fl-1,r=0;
 for(int i=1;i<=n;i++){
   Z m=i*2<n?b+2*(x-b)*i*i/(n*n):x-2*(x-b)*(n-i)*(n-i)/(n*n);
   Z L=up((m-b)*fr+(x-m)*fl,x-b),k=J(m,3),t=0;
   if(k>L){Z u=up(L*B,k);t=rt(B*B-u*u);}
   S+=(m-l)*(min(r,t)+abs(r-t)*min(j,k)/(2*(max(j,k)+1)));
   l=m;j=k;r=t;
 }
 return S/B;
}
// certified min of L+D+(1-4D)_+^2/8 for l>=target at s in [sl,sh]
struct Cut{
 Z l,sl,sh,needed;
 bool ok(Z a,Z b,Z x,Z y,int depth=0){
    if(y-a<B/4||y<sl||a>sh)return true;
    Z f=J(a,3),g=J(y,3);
    Z s=f<=g?max(sl,a):min(sh,y);
    Z L=((y-s)*f+(s-a)*g)/(y-a);
    if(4*L*L>3*needed*needed)return true;
    if(b<x){
     Z D=integ(b,x,depth<10?12:depth<15?24:depth<21?64:depth<28?144:384);
     Z e=max(Z(0),B-4*D);
     if(8*B*(L+D-needed)+e*e>0)return true;
    }
    if(depth>31)return false;
    if(b-a>=y-x){
      Z z=(a+b)/2;
      return ok(a,z,x,y,depth+1)&&ok(z,b,x,y,depth+1);
    }
    Z z=(x+y)/2;
    return ok(a,b,z,y,depth+1)&&ok(a,b,x,z,depth+1);
 }
 bool test(Z M){return ok(l,sh,sl,M);}
};
struct Plane{
 Z L,sl,sh; Z betas,D; 
 bool test(Z a,Z b,Z x,Z y,int depth=0){
   if(y<sl||a>sh)return true;
   Z f=J(a,3),g=J(y,3);
   Z z=(g-f)*B+betas*(y-a)>0?max(a,sl):min(y,sh);
   Z low=((y-z)*f+(z-a)*g)/(y-a);
   Z need=D+up((B-z)*betas,B);
   if(low>need)return true;
   Z d=integ(b,x,depth<8?18:depth<14?48:depth<20?120:depth<24?256:512);
   if(low+d>=need)return true;
   if(depth>=34)return false;
   if(3*(b-a)>8*(y-x)){Z u=(a+b)/2;return test(a,u,x,y,depth+1)&&test(u,b,x,y,depth+1);}
   Z u=(x+y)/2;return test(a,b,x,u,depth+1)&&test(a,b,u,y,depth+1);
 }
};

constexpr Z unit=100000;
constexpr Z Cap[] = {1050,1056,1060,1064,1070,1075,1080,1084,1088,1093,1095,1092,1091,1086,1082,1078,1072,1067,1061,1055,1048,1040,1033,1024,1014,1005};
Z cap(Z low,Z high){
 if(low>=660*unit||high<=400*unit||low<400*unit||high>660*unit)return 0;
 if(low>=580*unit&&high<=645*unit&&high>640*unit)return 1019*unit;return unit*min(Cap[(low/unit-400)/10],Cap[(up(high,unit)-401)/10]);
}
Z ls(int j){return j*25000;}
constexpr int N=210;
Z betas[N+1],D[N+1],S[N+1];
void init(bool verify=true){
 for(int i=0;i<=B/step;++i)A[i]=J(i*step);
 if(verify){assert((Cut{0,640*unit,645*unit,1019*unit}.test(920*unit)));}if(verify)for(int i=0;i<26;++i){
   Z x=(400+10*i)*unit;
   if(!Cut{0,x,x+10*unit,Cap[i]*unit}.test(920*unit)){cerr<<"capfail "<<i<<endl;exit(1);}
 }
 for(int j=1;j<=N;++j){
   Z l=ls(j);
   S[j]=(j<=8?660:j<=32?650:j<=100?645:640)*unit;
   betas[j]=J(l,3)*B/(B-l);
   D[j]=integ(l,B,800)-30000;
   if(verify&&!Plane{l,400*unit,S[j],betas[j],D[j]}.test(l,S[j],920*unit,B)){
      cerr<<"planefail "<<j<<" "<<S[j]<<endl;exit(1);}
 }
}
Z require(Z s,Z l){
 int i=min<Z>(N,l/25000);
 if(i<1)return B;
 while(i>0&&S[i]<s)--i;
 if(!i)return B;
 return max(B,D[i]+betas[i]*(B-s)/B);
}
Z smallL(Z s,Z p){
 int lo=0,hi=N+1;
 while(hi-lo>1){
   int j=(lo+hi)/2;
   if(S[j]<s)hi=j;
   else if(D[j]+betas[j]*(B-s)/B>p)hi=j;
   else lo=j;
 }
 if(hi>N||S[hi]<s)return B;
 return ls(hi);
}
