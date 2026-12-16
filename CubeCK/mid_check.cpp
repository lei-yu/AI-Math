// Compile with assertions enabled. Keep one_check.cpp in this folder.
#ifdef NDEBUG
#error Assertion checks must remain active
#endif
#define main basic_check_main
#include "one_check.cpp"
#undef main
namespace balance {
using namespace fourier;
constexpr int Z=1<<20;
I checks=0, boxes=0;
// Upper bound the integral of (C-1+rho^2)/[rho^2 a(1-a)]
// against the weight (a-v) on [v,1/2] for every v in [1/4,1/2].
struct Pair {
 W m=0, n=0;
 bool add(I upper) {
  if (upper<0 && m>0) return false;
  n+=upper+2*m; m+=upper;
  checks++;
  return n<0;
 }
};
R xc[L][M+1],xs[L][M+1];
void tables(int dx){
 for(int x=0;x<L;x+=dx)
 for(int k=1;k<=M;k++){
  xc[x][k]=cosbox(x*k,(x+dx)*k);
  xs[x][k]=cosbox(x*k-L/2,(x+dx)*k-L/2);
 }
}
bool attempt(int m,int n,int da,int dx){
 Pair pair;
 for(int h=L/2;h>L/4;h-=da){
  int l=h-da;
  R a{l*U/L,h*U/L},b=one-a,rho{m*U/L,n*U/L},power=one;
  R D[M+1],E[M+1],V[M+1],S[M+1];
  for(int k=1;k<=M;k++){
   if(k>1) for(int j=0;j<2*k-1;j++) power=power*rho;
   R ca=cosbox(l*k,h*k),sa=cosbox(l*k-L/2,h*k-L/2);
   R c{U*k,U*k},w=two*power;
   V[k]=w*sa/(pi*c*a);
   S[k]=w*sa;
   D[k]=w*ca-V[k];
   E[k]=w*ca+w*sa/(pi*c*b);
  }
  I sum=0;
  for(int x=0;x<L;x+=dx){
   R d=tiny,e=tiny,v=tiny,s=tiny;
   for(int k=1;k<=M;k++){
    R c=xc[x][k],z=xs[x][k];
    d=d+D[k]*c;
    e=e+E[k]*c;
    v=v+V[k]*c;
    s=s+S[k]*z;
   }
   R q=one+rho*v, u=one-rho*v*a/b;
   if(q.a<U/4096||u.a<U/4096)return false;
   R ss=sq(s);
   R f=(sq(d)-ss)/q, g=(sq(e)-ss)/u;
   // Compute d*f+a*g before averaging
   sum+= (f*b+g*a).b;
   boxes++;
  }
  I top=U+sum/(L/dx)+1;
  I answer=(R{top,top}/(a*b)).b;
  if(!pair.add(answer)){
    return false;
  }
 }
 return true;
}
void run(int da,int dx,int dr,int lo=0,int hi=2376) {
 checks=0; boxes=0;
 fourier::init(); tables(dx);
 for (int m=lo;m<hi;m+=dr) assert(attempt(m,min(m+dr,hi),da,dx));
 printf("OK Fourier %d %d %d, %lld checks, %lld boxes\n",da,dx,dr,checks,boxes);
}
}
namespace other {
using namespace image;
using balance::Pair;
using balance::Z;
I boxes=0;
// Negative exponential upper bound from the degree 12 Taylor polynomial.
I cutoff(int H){
 W t=(W(98696)*N*N*Z)/(W(10000)*H*H);
 W term=Z,y=Z;
 for(int i=1;i<=12;i++){
  term=term*t/(i*Z);
  y+=i%2?-term:term;
 }
 return Z-y-32;
}
bool attempt(int h,int H,int da,int step){
 Pair pair;
 I target=cutoff(H);
 for(int b=N/2;b>N/4;b-=da){
  int a=b-da,s=(a*h)/N,S=(b*H+N-1)/N;
  W sum=0;
  for(int x=0;x<H;x+=step){
   int X=min(x+step,H);
   W p=density(x-S,X-s)+density(2*h-X+s,2*H-x+S)+density(2*h+x-S,2*H+X-s);
   W r=density(x+s,X+S)+density(2*h-X-S,2*H-x-s);
   W q=(mass(X-s,x+s)+mass(2*H-x-s,2*h-X+s))/N;
   W u=(mass(S-x,2*h-X-S)+mass(S+X,2*h+x-S))/N;
   if(q<=0 || u<=0) return false;
   W v=product(p,r);
   W d=(v*T)/q+(v*T)/u+2;
   if(d>W(8)*N*T) return false;
   sum+=d*(X-x);
   if(sum>W(8)*N*T) return false;
   boxes++;
  }
  W top=(W(4)*S*(H-s)*sum*1000003*Z)/(W(1000000)*h*N*N*T)+1-target;
  int v=top>0?a:b;
  W value=top*N*N/(v*(N-v))+1;
  assert(value>-1000*Z && value<1000*Z);
  if(!pair.add((I)value)){
   return false;
  }
 }
 return true;
}
void run(int da,int dx,int dh,int lo=3*N,int hi=10*N) {
 balance::checks=0; boxes=0;
 image::init();
 for (int h=lo;h<hi;h+=dh) assert(attempt(h,min(h+dh,hi),da,dx));
 printf("OK image %d %d %d, %lld checks, %lld boxes\n",da,dx,dh,balance::checks,boxes);
}
}
int main(){
 balance::run(4,8,12);
 other::run(4,16,16,12288,14336);
 other::run(8,32,32,14336,16384);
 other::run(16,64,64,16384,40960);
}
