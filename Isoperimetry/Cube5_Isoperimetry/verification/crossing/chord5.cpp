// Integer verification of the anisotropic chord inequality.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using I=long long;
using W=__int128;
constexpr I S=100000000, tau=17904931,A=101198502,step=25000;
I ceilrat(W a,W b){assert(a>=0&&b>0);return I((a+b-1)/b);}
W sq(W a){return a*a;}
W cube(W a){return a*a*a;}
W fourth(W a){return sq(sq(a));}
I isqrt(W a){
 assert(a>=0);
 I k=sqrt((double)a);
 while(sq(k)>a)--k;
 while(sq(k+1)<=a)++k;
 return k;
}
I icbrt(W a){
 assert(a>=0);
 I k=cbrt((double)a);
 while(cube(k)>a)--k;
 while(cube(k+1)<=a)++k;
 return k;
}
I ifour(W a){
 assert(a>=0);
 I k=sqrt(sqrt((double)a));
 while(fourth(k)>a)--k;
 while(fourth(k+1)<=a)++k;
 return k;
}
I ball4(I z){return ifour(cube(z)*S);}
I ball3(I z){return icbrt(sq(z)*S);}
I lower(I z){return min(A*ball4(z)/S,ball3(z)+27*z/1000);}
I upper(I z){return min(ceilrat((A+1)*(ball4(z)+1),S),ball3(z)+1+ceilrat(27*z,1000));}
I face(I q,I w){
 I l=0,r=S;
 while(r-l>1){
  I m=(l+r)/2;
  I rhs=(3*S-4*q+w)*S+q*m;
  // m^(3/4)>rhs/S^2 if and only if the scaled fourth powers compare.
  I y=ceilrat(rhs,S);
  if(cube(m)*S>fourth(y))r=m;else l=m;
 }
 return r;
}
I maxcost(I a,I b,I c,I d){
 // l in [a,b], s in [c,d].
 I minw=max(1500000LL,I(sq(tau)*sq(c-b)/cube(S)));
 I ul=S-ball4(a), ur=S-ball3(d);
 I cost=-1;
 for(I q=72400000;q<75000000;q+=step){
  I Q=q+step;
  I maxw=min({ceilrat(3*Q-2*S,2),ul-q*(S-a)/S,ur+ceilrat(W(Q)*(d-S),S)});
  if(minw>maxw)continue;
  for(I w:{minw,maxw}){
   I xi=face(q,w);
   cost=max(cost,ceilrat(4*xi+5*(3*Q-2*S-w),100));
  }
 }
 return cost;
}
I integrate(I l,I r,I n){
 I a=upper(l),b=upper(r),prev=l,m=0;
 W total=0;
 for(I i=1;i<=n;i++){
  I z=l+(r-l)*i/n;
  I Z=lower(z), L=ceilrat(a*(r-z)+b*(z-l),r-l);
  I h=Z>L?isqrt(sq(Z)-sq(L)):0;
  if(h+m){
   I mid=prev+ceilrat(W(z-prev)*(m+2*h),3*(m+h));
   total+=W(z-prev)*(m+h)*S/(2*upper(mid));
  }
  prev=z;m=h;
 }
 return I(total*tau/sq(S));
}
I visits=0,discard=0,Nmax=0,accept=0,minmargin=S;
void solve(I a,I b,I c,I d,int depth=0){
 ++visits;
 I cost=maxcost(a,b,c,d);
 if(cost<0){++discard;return;}
 if(b<c){
  I base=(lower(a)*(d-S)+lower(d)*(S-a))/(d-a);
  I n=24;
  if(b-a+d-c<3000000)n=48;
  if(b-a+d-c<1500000)n=96;
  if(b-a+d-c<600000)n=192;
  if(b-a+d-c<300000)n=384;
  if(b-a+d-c<160000)n=768;
  I margin=base+integrate(b,c,n)-S-cost;
  if(margin>1000){
   ++accept;Nmax=max(Nmax,n);minmargin=min(minmargin,margin);
   return;
  }
  if(depth>45){
   cerr<<"failure "<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<cost<<" "<<margin<<" "<<base<<endl;exit(1);
  }
 }
 if(b-a>=d-c){
  I m=(a+b)/2;
  solve(a,m,c,d,depth+1); solve(m,b,c,d,depth+1);
 }else{
  I m=(c+d)/2;
  solve(a,b,c,m,depth+1); solve(a,b,m,d,depth+1);
 }
}
int main(){
 solve(0,S,S,3*S);
 cout<<"visits "<<visits<<" discarded "<<discard<<" accepted "<<accept<<" Nmax "<<Nmax<<" minmargin "<<minmargin<<"/"<<S<<endl;
}
