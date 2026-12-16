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
struct Pair {
 W m=0, n=0;
 bool add(I upper) {
  if (upper<0 && m>0) return false;
  n+=upper+2*m; m+=upper;
  checks++;
  return n<0;
 }
};

R frac(I n,I d){return {n*U/d-1,n*U/d+1};}
R pw(R x,int k){
 R y=one;
 for(;k;k>>=1,x=x*x) if(k&1)y=y*x;
 return y;
}
R expneg(R x){
 R y=one,t=one;
 for(int i=1;i<=14;i++){
  t=t*x/R{U*i,U*i};
  if(i%2)y=y-t; else y=y+t;
 }
 return y+tiny;
}
I curvature(int l,int h,R lam,I cup,int A,int B){
 R a={l*U/L,h*U/L}, z=one-two*a;
 R result=R{cup,cup}/(two*two*a*(one-a))-frac(2*A,1000);
 for(int k=1;k<=9;k++){
  result=result-two*pw(lam,k*k-1)*cosbox(2*k*l,2*k*h);
 }
 return result.b+1;
}
R xc[L][M+1],xs[L][M+1];
void tables(int dx){
 for(int x=0;x<L;x+=dx)
 for(int k=1;k<=M;k++){
  xc[x][k]=cosbox(x*k,(x+dx)*k);
  xs[x][k]=cosbox(x*k-L/2,(x+dx)*k-L/2);
 }
}
bool attempt(int m,int n,int da,int dx,int A=694,int B=0){
 Pair pair;
 for(int h=L/2;h>L/16;h-=da){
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
  I top=sum/(L/dx)+1;
  R lam=sq(rho); I answer=curvature(l,h,lam,top,A,B);
  if(!pair.add(answer)){ printf("fail Fourier %d %d %d %lld\n",m,n,l,answer); fflush(stdout);
    return false;
  }
 }
 return true;
}
void run(int da,int dx,int dr,int lo=0,int hi=2253) {
 checks=0; boxes=0;
 fourier::init(); tables(dx);
 for (int m=lo;m<hi;m+=dr) assert(attempt(m,min(m+dr,hi),da,dx,445,0));
 printf("OK Fourier %d %d %d, %lld checks, %lld boxes\n",da,dx,dr,checks,boxes);
}
}

int main(){balance::run(4,8,8);}
