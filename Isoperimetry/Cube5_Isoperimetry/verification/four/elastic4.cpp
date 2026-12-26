#include <cstdio>
#include <cstdlib>
#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cassert>
#ifdef NDEBUG
#error "Enable assertions"
#endif
// g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all elastic4.cpp -o elastic4
// Q=scale, p=3/4, A=C, z and Z are endpoints of the interval for p in the paper.
// x,y are cell endpoints.  R bounds the cell average below and T bounds the minimum below.
// In Box: d,D bound d, q,r bound q, t,T bound tau, U=u and M=s.
// The two instances in main are the two rows in the paper, respectively.
using namespace std;
using I=long long;
using B=__int128_t;
constexpr I Q=100000000,PI=314159266,p=75000000;
inline I up(B a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
inline I down(B a,I b){assert(b>0);return a<0?-up(-a,b):a/b;}
inline I sr(I x){assert(x>=0);I y=sqrt(double(x));while(y*y>x)--y;while((y+1)*(y+1)<=x)++y;return y;}
inline I cr(B x){assert(x>=0);I y=cbrt(double(x));while(B(y)*y*y>x)--y;while(B(y+1)*(y+1)*(y+1)<=x)++y;return y;}
inline I j(I x,I T){
 // min x^(.75), (9/(16pi tau))^(1/3) x^(2/3), (8pi tau²)^(-1/2)x^.5
 I a=sr(sr(x*Q)*x);
 I b=cr((B(9)*Q*Q*Q/(B(16)*PI*T))*x*x);
 I c=sr((B(Q)*Q*Q*Q/(B(8)*PI*T*T))*x);
 return min({a,b,c});
}
inline I loss(I b,I c,I vmax){
 if(2*c>=b)return 0;
 if(B(b*b-4*c*c)*Q*Q<=B(4)*b*c*c*vmax)
   return up(B(b-2*c)*(b-2*c)*Q,4*b*c);
 assert(vmax<10*Q);
 return sr(Q*Q+b*vmax)+1-Q-c*vmax/Q;
}
struct Cell{I x,y,len,j0,j1,R,T;
 I D(I d,I q,I z,I X,I M)const{
   return B(d)*Q*(Q*M-z*X)/(B(M)*(d*Q+q*X));
 }
 I err(I d,I q,I Dhi,I qlo,I A,I M,I z,I Z)const{
    I b=2*Q-D(d,q,Z,y,M);
    I c=Q-up(B(A)*Q*(M-x),Q*M-Z*x);
    assert(c>=29000000&&b>=Q&&b<=2*Q);
    I V=T==0 ? 100*Q : I(min(B(100*Q),(B(D(Dhi,qlo,z,x,M)+1)*(Q*Q-T*T)+T*T-1)/(T*T)));
    return loss(b,c,V);
 }
};
static bool crossing;
struct Stats{I visits=0,leaves=0,integrals=0,cells=0,margin=Q;};
struct Box{
 I d,D,q,r,t,T,M,U,A;
 vector<Cell> v;
 I F(I x)const{return D+up(r*x,Q);}
 bool active(I x)const{return j(x,T)>F(x);}
 bool setup(I N){
   if(!active(Q))return false;
   I l=0,h=Q;
   while(h-l>1){
     I m=(h+l)/2;
     if(active(m))h=m;else l=m;
   }
   U=h;
   l=Q;h=Q*5/2;
   while(h-l>1){
     I m=(h+l)/2;
     if(active(m))l=m;else h=m;
   }
   M=l*9975/10000;
   if(M<=Q||U>=Q||t*p<15360000*(r+up(D*Q,M)))return false;
   A=44000000+d+D;assert(A<=71000000);
   auto ratio=[&](I x,I J){I z=up(F(x)*Q,J);return sr(Q*Q-z*z);};
   I x=U,k=j(x,T),u=ratio(x,k);
   v.clear();
   v.push_back({0,U,0,0,k,0,0});
   for(I i=1;i<=N;i++){
    I y=U+(M-U)*i*i*(3*N-2*i)/(N*N*N);assert(y>x);
    I L=j(y,T);if(L<=F(y))return false;
    I b=ratio(y,L),R=min(u,b)+abs(u-b)*k/(2*L);
    I m=min(u,b);
    I cap=m;
    v.push_back({x,y,y-x,k,L,R,cap});
    x=y;k=L;u=b;
   }
   return true;
 }
 I score(I z,I Z,Stats&st){
   st.integrals++;st.cells+=v.size();
   I sum=0,sum1=0,n=0,xi=0;
   for(const auto&c:v){
    I e=c.err(d,r,D,q,A,M,z,Z);
    xi=max(xi,e);
    sum+=c.len*c.R;
    sum1+=c.len*up(e*c.R,Q);
    n+=c.len*e;
   }
   I k=max(p,q+d*z/M);
   I H=k-Q+I(B(27)*Q*Q*Q*Q/(B(256)*k*k*k));
   I c=H+I(B(A)*d*(M-Q)/(Q*M))-up(xi*(Q-q-d),Q);
   I I1=down(B(sum)*xi-B(sum1)*Q,Q*Q)-U;
   I I0=down((M-U)*xi-n,Q)-U;
   // lambda in [.9914,1]; test corners using concavity of residual.
   return min(c+down(I1*(I1<0?T:t),Q),down(B(c)*9914*Q+B(9914*I1+86*I0)*(9914*I1+86*I0<0?T:t),10000*Q));
 }
 bool check(I z,I Z,I tol,Stats&s){
   I e=score(z,Z,s);
   if(e>25){s.margin=min(s.margin,e);return true;}
   if(Z-z<tol)return false;
   I m=(Z+z)/2;
   return check(z,m,tol,s)&&check(m,Z,tol,s);
 }
 bool rec(int dep,Stats&s){
   s.visits++;
   if(crossing && (2*D+r<81000000||3*d+5*q>400000000||(q+d>80000000&&r<73600000)))return true;
   I w=max({2*(D-d),10*(T-t),3*(r-q)});
   if(w<=600000){
    I N=w>=120000?128:w>=50000?288:w>=15000?640:w>=5000?1440:3200;
    I tol=w>=120000?Q/16:w>=50000?Q/32:w>=15000?Q/96:w>=5000?Q/256:Q/1024;
    if(setup(N)&&check(min(Q,(p-r)*M/D),Q,tol,s)){s.leaves++;return true;}
   }
   if(dep>31||w<500){
    printf("FAIL d=%lld,%lld q=%lld,%lld tau=%lld,%lld M=%lld U=%lld\n",d,D,q,r,t,T,M,U);
    
    puts("");fflush(stdout);return false;
   }
   Box a{d,D,q,r,t,T},b{d,D,q,r,t,T};
   if(w==2*(D-d))a.D=b.d=(D+d)/2;
   else if(w==10*(T-t))a.T=b.t=(T+t)/2;
   else a.r=b.q=(r+q)/2;
   return a.rec(dep+1,s)&&b.rec(dep+1,s);
 }
};
int run(I b,I e,I lo,I q,I r,I N){
 I v=0,l=0,a=0,c=0,m=Q,ok=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:v,l,a,c,ok) reduction(min:m)
 for(I i=0;i<N;i++){
   Stats s;
   Box B{b+(e-b)*i/N,b+(e-b)*(i+1)/N,q,r,lo,17904932};
   bool good=B.rec(0,s);
   ok+=good;v+=s.visits;l+=s.leaves;a+=s.integrals;c+=s.cells;m=min(m,s.margin);

 }
 printf("ok=%lld/%lld visits=%lld leaves=%lld integrals=%lld cells=%lld margin=%lld\n",ok,N,v,l,a,c,m);
 return ok!=N;
}
int main(){
 crossing=false;if(run(1000000,12500000,17000000,p,p,115))return 1;
 crossing=true;return run(3000000,13400000,17904930,66666666,p,104);
}
