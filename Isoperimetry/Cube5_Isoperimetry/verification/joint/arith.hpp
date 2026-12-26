#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "The verifier needs assertions"
#endif
using namespace std;
using I=int64_t;using B=__int128_t;
constexpr I Q=100000000, PI=314159265, VLO=15514037,VHI=15514038,AUP=69813171;
inline I up(B x,I y){assert(y>0);B s=x>0?(x+y-1)/y:x/y;assert(s>=INT64_MIN && s<=INT64_MAX);return I(s);}
inline I lo(B x,I y){return -up(-x,y);}
inline I root(I x){assert(0<=x&&x<9000000000000000000LL);I y=I(sqrt((double)x));while(y*y>x)--y;while((y+1)*(y+1)<=x)++y;return y;}
inline I cubic(B x){assert(x>=0);I y=I(cbrt((double)x));while(B(y)*y*y>x)--y;while(B(y+1)*(y+1)*(y+1)<=x)++y;return y;}
inline I proj(I u,I scale=Q){return u>=scale?0:root(scale*scale-u*u);}
inline I profile(I x,int d=4){
 assert(0<=x && x<=Q);x=min(x,Q-x);
 I r=min({Q,root(PI*x),cubic(B(9)*PI*x*x/2)});
 if(d==4) r=min(r,root(2*x*root(I(B(2)*PI*PI*x/Q))));
 return r;
}
inline I cubicgrid(I l,I r,I k,I n){return l+I(B(r-l)*k*k*(3*n-2*k)/(B(n)*n*n));}
inline I meanLower(I u,I v,I a,I b){
 assert(min(a,b)>0);
 return max(I(0),(u+v)/2-up(B(abs(u-v))*abs(a-b),6*min(a,b)));
}
inline I mixlo(I a,I b,I i,I n){return lo(B(a)*(n-i)+B(b)*i,n);}
inline I mixup(I a,I b,I i,I n){return up(B(a)*(n-i)+B(b)*i,n);}
