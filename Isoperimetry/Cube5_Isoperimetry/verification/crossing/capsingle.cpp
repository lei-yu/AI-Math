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
I fourth(W x){assert(x>=0);I a=sqrt((double)x);while(W(a)*a>x)--a;while(W(a+1)*(a+1)<=x)++a;return root(a);}
I sec(I r){return min(J(r),fourth((W(8)*pl*pl*r/S)*r*r));}
I intcap(I l,I m,I b,I H,int N){
 I area=0,prev=0;
 if(l>=m)return 0;
 for(int i=0;i<=N;i++){
  I z=l+(m-l)*i/N;
  I f=b+up(H*z,S);
  I j=J(z);
  I v=f>=j?S:up(f*S,j);
  I w=root(S*S-v*v);
  if(i)area+=min(w,prev)*((m-l)/N);
  prev=w;
 }
 return area/S;
}
bool captrial(I C,I D,I H,I U,I M){
 I k=min(H,J(M)*S/M);
 I offset=J(M)-up(k*M,S);
 for(I l=0;l<=U;l+=100000){
   I b=min({offset,2*l,J(l)-up(k*l,S)});
   if(b<0 || b+intcap(l+100000,C,b,k,256)<=D+up((H-k)*U,S))return false;
 }
 return true;
}

int main(){
 long long n=0;
 for(I q=690000000;q<715000000;q+=100000){
  for(I e=0;e<4500000;e+=100000){
   I C=67200000+7*(700000000-q-100000)/10+20*e/10;
   I d=S-5*q/4+3*(e+100000),k=q+100000;
   I D=up(453218570*d,S),H=up(k*S,179049310);
   I u=0,U=49000000;
   auto ok=[&](I z){return sec(z)>D+up(H*z,S);};
   assert(ok(U));
   while(U-u>1){I c=(U+u)/2;if(ok(c))U=c;else u=c;}
   I M=U+D+up(H*U,S);
   if(M>145000000||!captrial(C,D,H,U,145000000)){
     printf("fail %lld %lld C %lld M %lld\n",q,e,C,M);return 1;
   }
   n++;
  }
 }
 printf("passed %lld\n",n);
}
