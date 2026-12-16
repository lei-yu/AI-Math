#include <iostream>
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
using namespace std;
using I=int64_t; using W=__int128_t;
constexpr I S=10000000, PI=31416000;
I up(I a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
I isq(I a){
 I y=sqrt((double)a);
 while(y*y>a)--y;
 while((y+1)*(y+1)<=a)++y;
 return y;
}
I icb(W a){
 I y=cbrt((double)a);
 while(W(y)*y*y>a)--y;
 while(W(y+1)*(y+1)*(y+1)<=a)++y;
 return y;
}
I G(I r,I t){
 if(t>=S/2)return S;
 if(W(r)*r*(S-t)<=W(S)*S*t) return 2*isq(t*(S-t));
 return (r*(S-t)+I(W(S)*S*t/r))/S;
}
constexpr I k=350000;
I nodes=0, leaves=0, countBy[8];
I profile(I z, I M){
 I std3=icb(W(S)*z*z),std2=isq(S*z);
 if (z<=S|| z*S<=M*M)return min(std3,std2);
 I p=2*M,r=p+3*S;
 I C=S*z-M*M;
 for (int j=0;j<13;++j){
   I s=(p+r)/2;
   if (8*W(s)*s*(s-2*M)<27*W(S)*C)p=s;
   else r=s;
 }
 // lower bound by tangent to C/s at r and minimizing the quadratic
 // C/r + C/r^2*(r-2M) - (27/16)*(C/r^2)^2
 I v=I(W(C)*S/(r*r));
 I J=M+C/r+v*(r-2*M)/S-up(27*(v+1)*(v+1),16*S);
 return min(std3,max(J,std2));
}
struct Range{
 I a,b,x,y;
 I Q(I z)const{return S-x+(z>=S?b:a)*(z-S)/S+1;}
 I R(I z,I M)const{
   I q=Q(z), j=profile(z,M);
   if(q>=j)return 0;
   I f=up(q*S,j);return isq(S*S-f*f);
 }
 I probe(I n,I M){
   I l=S,h=S,j=0,t=2*S;
   while(l-j>1){I m=(l+j)/2;if(R(m,2*S))l=m;else j=m;}
   while(t-h>1){I m=(t+h)/2;if(R(m,2*S))h=m;else t=m;}
   I D=up(9*(isq(S*y)+1),2)-(h-l);
   if(D<0)return 0;
   I A=0,B=0, m=l,r=R(m,M);
   for(I i=1;i<=n;i++){
     I z=l+(h-l)*i/n,v=R(z,M),w=min(r,v);
     I g=k*(h-z)/Q(z),g1=k*(h-z+D)/Q(z);
     A+=(z-m)*G(w,g); B+=(z-m)*G(w,g1);
     r=v;m=z;
   }
   I L=2*A/(9*S)-y-up(k*(h-S),S);
   I E=2*B/(9*S)-y-up(k*(h-S+D),S);
   I v=min(S/2,k*D/Q(h+D));
   I C=I(W(8)*D*isq(v*(S-v))/(W(27)*S));
   I Z=L-E;
   if(Z>0){
     if(2*Z>=3*C)L=E+C;
     else L-=I((W(4)*Z*Z*Z+27*C*C-1)/(27*C*C));
   }
   if(L>0)return 0;
   I g=G(0,k*(h-l)/Q(l));
   I lower=max(I(0),l-up(9*(-L)*S,2*g));
   I left=0,right=15*S/10;
   // require 8*B^3>=27*r and 4B^2/27 +r/B> Q(r)
   while(right-left>1){
      I s=(left+right)/2;
      if(W(8)*s*s*s>=27*W(lower)*S*S && 4*s*s/(27*S)+lower*S/s>Q(lower))right=s;
      else left=s;
   }
   return right;
 }
};
void run(I a,I b,I x,I y,int depth=0){
 ++nodes;
 x=max(x,a-S/2);y=min(y,up(b,3));
 if(x>y){leaves++;countBy[0]++;return;}
 I n=256;
 if(depth>=9)n=512;
 if(depth>=13)n=1024;
 if(depth>=16)n=2048;
 if(depth>=20)n=4096;
 if(depth>=24)n=8192;
 if(depth>=28)n=32768;
 Range A={a,b,x,y},B={a,b,max(2*a-S-y,I(0)),min(b-S/2,2*b-S-x)};
 I m=2*S,M=2*S;
 for(int i=1;i<=4;i++){
    I next=i%2?A.probe(n,m):B.probe(n,M);
    if(!next){leaves++;countBy[i]++;return;}
    if(i%2)M=next;else m=next;
 }
 if(depth>=30){cerr<<"Fail "<<a<<" "<<b<<" "<<x<<" "<<y<<" M="<<M<<" m="<<m<<" nodes="<<nodes<<endl;exit(1);}
 if(3*(b-a)>y-x){I t=(a+b)/2;run(a,t,x,y,depth+1);run(t,b,x,y,depth+1);}
 else {I t=(x+y)/2;run(a,b,x,t,depth+1);run(a,b,t,y,depth+1);}
}
int main(int argc,char**argv){
 run(argc>1?atoi(argv[1]):6400000,6666667,1400000,2222223);
 cout<<nodes<<" "<<leaves<<endl;for(I i:countBy)cout<<i<<" ";cout<<endl;
}
