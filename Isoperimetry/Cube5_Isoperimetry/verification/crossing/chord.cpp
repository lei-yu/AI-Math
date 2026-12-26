#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <cassert>
#include <cstdio>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I S=1000000000,pl=3141592653,ph=3141592654;
I up(W x,I y){assert(x>=0&&y>0);return I((x+y-1)/y);}
I root(I x){assert(x>=0);I a=sqrt((double)x);while(a*a>x)--a;while((a+1)*(a+1)<=x)++a;return a;}
I cub(W x){assert(x>=0);I a=cbrt((double)x);while(W(a)*a*a>x)--a;while(W(a+1)*(a+1)*(a+1)<=x)++a;return a;}
I J(I x,I p=pl){return min({S,root(p*x),cub(W(9)*p*x*x/2)});}
I quad(I l,I m,int N){
 if(l>=m)return 0;
 I a=J(l,ph)+1,b=J(m,ph)+1;
 if(m>=319000000)b=S;
 assert(b>=a);
 I beg=cub(W(l)*S*S)+1,end=cub(W(m)*S*S);
 if(end<=beg)return 0;
 I prev=0,t=beg;
 W total=0;
 for(I i=1;i<=N;i++){
  I u=beg+(end-beg)*(i*2<=N?2*i*i:N*N-2*(N-i)*(N-i))/(N*N);
  I y=I(W(u)*u*u/(S*S));
  I L=a+up(W(b-a)*(y+1-l),m-l);
  I A=J(y);
  I r=L>=A?0:root(S*S-up(L*S,A)*up(L*S,A));
  total+=W(u-t)*(W(3*t*t+2*t*u+u*u)*prev+W(3*u*u+2*t*u+t*t)*r);
  prev=r;t=u;
 }
 return I(total/(W(4)*S*S*S));
}
constexpr I lo=168000000,hi=180000000;
I visits=0,leaves=0,cells=0;
void check(I l,I L,I m,I M,int depth){
 if(M<lo||m-L>390000000)return;
 ++visits;
 I a=J(l),b=J(M);
 assert(b>=a&&M>l);
 I N=depth<=10?24:depth<=16?48:depth<=22?96:256;
 I R=quad(L,m,N); cells+=N;
 I s=(lo+hi)/2;
 I c=a+(b-a)*(s-l)/(M-l);
 I h=max<I>(10000,30000*R/max<I>(1,c)); I den=root(300000000+h*h)+1;
 for(I y:{lo,hi}){
  I A=a+(b-a)*(y-l)/(M-l);
  I Y=2*(10000*A+h*R)/den;
  I C=max(l,I(54000000));
  if(Y*1000>=743520000000LL+2565*(y-175000000)-143*(C-65000000))continue;
  if(depth>38){printf("fail %lld %lld %lld %lld %lld %lld\n",l,L,m,M,y,Y);exit(1);}
  if(L-l>=M-m){I r=(l+L)/2;check(l,r,m,M,depth+1);check(r,L,m,M,depth+1);}
  else{I k=(m+M)/2;check(l,L,m,k,depth+1);check(l,L,k,M,depth+1);}
  return;
 }
 ++leaves;
}
int main(){
 check(0,85000000,lo,475000000,0);
 printf("visited %lld leaves %lld cells %lld\n",visits,leaves,cells);
}
