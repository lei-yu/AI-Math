#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <fstream>
#include <cstdint>

#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=long long;
using B=__int128_t;
constexpr I Q=100000000, P0=314159265,P1=P0+1;
I sq(B x){
 assert(x>=0);I j=sqrt(double(x));
 while(B(j)*j>x)--j;while(B(j+1)*(j+1)<=x)++j;
 return j;
}
I cb(B x){
 assert(x>=0);I j=cbrt(double(x));
 while(B(j)*j*j>x)--j;while(B(j+1)*(j+1)*(j+1)<=x)++j;
 return j;
}
constexpr int N=4000,NX=3*N;
constexpr I D=Q/N;
struct Family{
 I t,w,L,A;
 vector<I> x,p;
 void read(ifstream& is){
  int n;is>>t>>w>>L>>A>>n;
  assert(is&&n>=2&&n<=200&&0<=t&&t<Q/3&&0<w&&w<=Q&&0<=L&&L<=12*Q&&0<=A&&A<=Q);
  x.resize(n);p.resize(n);
  for(auto &v:x)is>>v;
  for(auto &v:p)is>>v;
  for(int i=0;i<n;i++){
   assert(is&&x[i]>=0&&x[i]<=NX&&abs(p[i])<=Q&&A*Q>=p[i]*p[i]&&L+2*p[i]>=0);
   if(i)assert(x[i]>x[i-1]&&p[i]>=p[i-1]);
  }
 }
};
vector<Family> bank;
array<I,NX+1> j3sq;
bool low;
void init(){
 ifstream is(low?"lowerbank.txt":"bank.txt");
 int nt=0;is>>nt;assert(is&&1<=nt&&nt<=5000);
 bank.resize(nt);
 for(auto& b:bank)b.read(is);
 for(int i=0;i<=NX;i++){
  I u=i*D;j3sq[i]=cb(B(u)*u*u*u/Q);
 }
}
I ordinate(I r,I b,I c,I d){
 // r lower for R. b,c,d nonnegative and rounded down.
 if(r==0)return 0;
 I rr=r*r/Q, e=b*rr/Q+c*(Q-rr-1)/Q;
 if(!rr)return 0;
 I y=b;
 I end=(b+d)*r/Q+c*(Q-rr-1)/r;
 I k=b+d-c;
 if(k>c)y=min(y,(k*rr>=c*Q?end:2*sq(k*c)));
 // E=b+c(1-r^2)/r^2. Derivative at r is E - d (1+r)/(1-r)
 I rr1=rr+1;
 if(B(e)*(Q-r)>=B((d*rr1+Q-1)/Q)*(Q+r))y=min(y,end);
 else{
  I lo=e-(d*rr1+Q-1)/Q+2*sq((B(e)*d/Q)*(Q-rr1));
  y=min(y,lo);
 }
 return max<I>(0,y);
}
struct Box{
 I w,W,t,T;
 array<I,NX+1> r;
 int l,h;
 void init(){
  I c=32*P0*w/(81*Q);
  I j=I(B(9)*Q*Q*Q*Q/(2*P1*B(W)*W));
  I j1=j*j/Q;
  l=NX;h=0;
  for(int i=0;i<=NX;i++){
   I x=i*D,f=(Q+2*x+2)/3-t;
   I j4=sq(I(B(c)*x*x*x/(Q*Q)));
   I z=min({j1,x*Q/W,j3sq[i],j4});
   I delta=z-(f*f+Q-1)/Q;
   r[i]=delta>0?sq(I(B(delta)*Q*Q/z)):0;
   if(r[i]>0){l=min(l,i);h=max(h,i);}
  }
 }
 I test(const Family& b){
  I sum=0;int n=b.x.size(),k=0;
  for(int i=l;i<h;i++){
   I v=min(r[i],r[i+1]);
   if(!v)continue;
   while(k<n&&b.x[k]<=i)k++;
   I u,p,d=0;
   if(k==0)u=p=b.p[0];
   else if(k==n)u=p=b.p.back();
   else{
     I m=b.x[k]-b.x[k-1],a=b.p[k]-b.p[k-1],j=i-b.x[k-1];
     u=b.p[k-1]+a*j/m;
     p=b.p[k-1]+(a*(j+1)+m-1)/m;
     d=min<I>(400*Q,(Q+2*(i*D)-3*T)*a/(m*D));
   }
   I B0=b.L+2*u;
   I C=b.A-(max(u*u,p*p)+Q-1)/Q;
   assert(B0>=0&&C>=0&&d>=0);
   sum+=ordinate(v,B0,C,d);
  }
  I add=low?(T<=3000000?-240000:min({((T-3000000)*32+99)/100,1100000LL,7200000-320*t/1000})):0;
  return -add+I(B(sum)*2*w/(9*Q*N))-(b.L*T+b.A*(Q-t)+Q*T/2+Q-1)/Q;
 }
};
int pick(I t,I w){
 I best=Q*100;int j=-1;
 for(int i=0;i<int(bank.size());i++){
   I dist=6*abs(bank[i].t-t)+abs(bank[i].w-w);
   if(dist<best){best=dist;j=i;}
 }
 return j;
}
struct Count{I calls=0,leaves=0,margin=Q,depth=0;
 bool go(I w,I W,I t,I T,I d){
  ++calls;
  Box a{w,W,t,T};
  I score=-Q;
  if(max(W-w,6*(T-t))<=1200000){
   int i=pick((t+T)/2,(w+W)/2);
   a.init();score=a.test(bank[i]);
   if(score<=100 && max(W-w,6*(T-t))<90000){
    for(int j=0;j<int(bank.size())&&score<=100;j++){
     if(j==i||abs(bank[j].t-(t+T)/2)>450000||abs(bank[j].w-(w+W)/2)>1300000)continue;
     score=max(score,a.test(bank[j]));
    }
   }
   if(score>100){leaves++;margin=min(margin,score);depth=max(depth,d);return true;}
  }
  if(d>=28||max(W-w,6*(T-t))<7000){
   printf("FAIL %lld %lld %lld %lld %lld\n",w,W,t,T,score);fflush(stdout);return false;
  }
  if(W-w>6*(T-t)){
   I m=(W+w)/2;
   return go(w,m,t,T,d+1)&&go(m,W,t,T,d+1);
  }
  I m=(low&&t<3000000&&T>3000000)?3000000:(t+T)/2;
  return go(w,W,t,m,d+1)&&go(w,W,m,T,d+1);
 }
};
int cover(bool lower){
 low=lower; init();
 I w0=low?80570000:89000000,w1=low?89000000:Q;
 I t0=low?480000:6666666,t1=low?23333334:20000000;
 I yes=0,calls=0,leaves=0,margin=Q,depth=0;
 constexpr int n=48;
 #pragma omp parallel for schedule(dynamic) reduction(+:yes,calls,leaves) reduction(min:margin) reduction(max:depth)
 for(int i=0;i<n;i++){
  Count r;
  bool ok=r.go(w0,w1,t0+(t1-t0)*i/n,t0+(t1-t0)*(i+1)/n,0);
  yes+=ok;calls+=r.calls;leaves+=r.leaves;margin=min(margin,r.margin);depth=max(depth,r.depth);
 }
 printf("Range [%lld,%lld] x [%lld,%lld], %lld/%d strips, %lld calls, %lld accepted, minimum margin %lld, depth %lld\n",w0,w1,t0,t1,yes,n,calls,leaves,margin,depth);
 return yes!=n;
}
int main(){
 if(cover(false))return 1;
 if(cover(true))return 1;
 return 0;
}
