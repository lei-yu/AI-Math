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
// g++ -std=c++17 -O3 -fopenmp -fsanitize=undefined -fno-sanitize-recover=all doubleall.cpp -o doubleall
// Q=scale, p=3/4, A=C, z and Z are endpoints of the interval for p in the paper.
// x,y are cell endpoints.  R bounds the cell average below and T bounds the minimum below.
// In Box: d,D bound d, q,r bound q, t,T bound tau, U=u and M=s.
// In Box, E,G bound the excess moment e. Fine mode includes the extra height reserve.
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
    assert(c>=23000000&&b>=Q&&b<=2*Q);
    I V=T==0 ? 100*Q : I(min(B(100*Q),(B(D(Dhi,qlo,z,x,M)+1)*(Q*Q-T*T)+T*T-1)/(T*T)));
    return loss(b,c,V);
 }
};
struct Stats{I visits=0,leaves=0,integrals=0,cells=0,margin=Q;};
template<bool fine> struct Box{
 
 I E,G,q,r,d,D,M=0,U=0,A=0,gain=0,coef=0;
 constexpr static I t=17904931,T=17904932;
 // The cap slopes are fixed before choosing the deformation parameter.
 bool roundcap(){
   constexpr I dt=fine?6000:20000;
   const I H=99300000*q/T;
   const I k=Q*(q+d*Q/M)/T;
   const I lim=B(d)*(M-Q)*(M-Q)*Q/(B(M)*M*(d+r))+(fine&&G<=500000&&M>=199000000?1000000:0);
   I b0=F(U),vol=t*U/Q;
   B g=0,h=0,a1=0;
   for(I y=0;y+dt<=20000000;y+=dt){
      I a=Q-H*y/(3*Q);
      I b=(B(b0)*a*a*a+B(Q)*Q*Q-1)/(B(Q)*Q*Q);
      vol-=up(b*dt,Q);
      if(vol<=0)break;
      I v=k*vol/Q;
      if(v>=b)break;
      I S=sr(b*b-v*v);
      if(S==0)break;
      I dh=up(B(dt)*v,S);
      if(h+dh>lim)break;
      h+=dh;a1+=B(dh)*vol;
      g+=B(dt)*max(I(0),b-S-1);
   }
   assert(h*(r+up(D*Q,M))<=B(Q)*t);
   gain=g/Q;coef=up(a1,T);
   return true;
 }

 vector<Cell> v;
 I F(I x)const{return Q-E-down(B(5*Q-3*x)*(3*x>5*Q?r:q)-B(Q)*Q,3*Q);}
 bool active(I x)const{return j(x,T)>F(x);}
 bool setup(I N){
   d=(4*Q-5*r)/3-G;D=up(4*Q-5*q,3)-E;
  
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
   M=l*99993/100000;
   if(M<=Q||U>=Q||t*p<15360000*(r+up(D*Q,M)))return false;
   A=46200000+18*(d+D)/20;assert(A<=77000000);
   auto ratio=[&](I x,I J){I z=up(F(x)*Q,J);return sr(Q*Q-z*z);};
   I x=U,k=j(x,T),u=ratio(x,k);
   v.clear();
   v.push_back({0,U,0,0,k,0,0});
   for(I i=1;i<=N;i++){
    I y=U+(M-U)*i*i*(3*N-2*i)/(N*N*N);assert(y>x);
    I L=j(y,T);k=j(x,T);
    if(L<=F(y)||k<=F(x))return false;
    u=ratio(x,k);
    I b=ratio(y,L),R=min(u,b)+abs(u-b)*k/(2*L);
    I m=min(u,b);
    I cap=m;
    v.push_back({x,y,y-x,k,L,R,cap});
    x=y;k=L;u=b;
   }
   return roundcap();
 }
 
 // Tangent to the square root. Return a maximum and save a cell-mean bound in av.
 I alt(const Cell&w,I Z,I e,I&av)const{
   if(w.R<5000000||e<=200000||!w.len)return e;
   I x=w.x,y=w.y;
   I m=(x+y)/2,v=w.D(d,r,Z,m,M);
   I b=2*Q-v;
   I z=w.R;
   I T=sr(Q*Q+I(min(B(20)*Q*Q,B(v)*b*(Q*Q-z*z)/(z*z))));
   I c=Q-up(B(A)*Q*(M-m),Q*M-Z*m);
   if(c<=0||b<=2*c)return e;
   T=min(T,b*Q/(2*c));assert(T>=Q);
   I a=up(B(T-Q)*(T-Q),2*T);if(a>=e)return e;
   I fx=F(x),fy=F(y);
   I lx=Q-G+down(B(3*x-5*Q)*(3*x>5*Q?q:r)+B(Q)*Q,3*Q);
   I ly=Q-G+down(B(3*y-5*Q)*(3*y>5*Q?q:r)+B(Q)*Q,3*Q);
   I dx=Q-Z*x/M,dy=Q-Z*y/M;
   I gx=max(I(0),Q-up(B(Z)*x+B(A)*(M-x),M));
   I gy=max(I(0),Q-up(B(Z)*y+B(A)*(M-y),M));
   I ax=fx+up(B(r+up(B(D)*Z,M))*x,Q);
   I ay=fy+up(B(r+up(B(D)*Z,M))*y,Q);
   I bx=2*T*lx/Q,by=2*T*ly/Q;
   // Store twice the middle Bernstein coefficient for each quadratic.
   I a0=dx*ax-gx*bx;
   I a1=dx*ay+dy*ax-gx*by-gy*bx;
   I a2=dy*ay-gy*by;
   I b0=w.j0*w.j0-fx*fx;
   I b1=2*(w.j0*w.j1-fx*fy);
   I b2=w.j1*w.j1-fy*fy;
   if(min({b0,b1,b2})<500000000000LL)return e;
   I coef=max({I(0),1+I(B(D)*a0/b0),1+I(B(D)*a1/b1),1+I(B(D)*a2/b2)});
   I top=min(e,a+up(B(coef)*Q,2*T));
   I base=min({max(I(0),I(B(D)*a0/b0)),max(I(0),I(B(D)*a1/b1)),max(I(0),I(B(D)*a2/b2))});
   I div=min({b0,b1/2,b2});
   B delta=B(D)*(max(a0,I(0))+max(a1,I(0))/2+1+max(a2,I(0)))-B(base)*(b0+b1/2+b2);
   assert(delta>=0);
   I m1=base+up(delta,3*div);
   av=min(top,a+up(B(m1)*Q,2*T));
   return top;
 }
 I score(I z,I Z,Stats&st){
   st.integrals++;st.cells+=v.size();
   I sum=0,sum1=0,n=0,xi=0;
   for(const auto&c:v){
    // The loss at fixed F/W is nondecreasing in the compression parameter.
    I e=c.err(d,r,D,q,A,M,Z,Z);
    I av=e;e=alt(c,Z,e,av);xi=max(xi,e);
    sum+=c.len*c.R;
    sum1+=c.len*up(e*c.R-(e-av)*c.T,Q);
    n+=c.len*av;
   }
   I k=max(p,q+d*z/M);
   I H=k-Q+I(B(27)*Q*Q*Q*Q/(B(256)*k*k*k));
   I c=H+I(B(A)*d*(M-Q)/(Q*M))-up(xi*(up(2*r-Q,3)+G),Q);
   I I1=down(B(sum)*xi-B(sum1)*Q,Q*Q)-U;
   I I0=down((M-U)*xi-n,Q)-U;
   // lambda in [.9914,1]; test corners using concavity of residual.
   I km=q+d*Q/M,kp=q+d*z/M;
   I g1=gain-up(B(coef)*(km-kp),Q);
   I g0=gain-up(B(coef)*(10000*km-9914*kp),10000*Q);
   return min(g1+c+down(I1*(I1<0?T:t),Q),g0+down(B(c)*9914*Q+B(9914*I1+86*I0)*(9914*I1+86*I0<0?T:t),10000*Q));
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
   if(E+(2*q-Q)/3>20000000)return true;
   I w=max(2*(G-E),3*(r-q));
   if(w<=300000){
    I N=w>=60000?104:w>=20000?112:w>=7000?136:w>=3400?(fine?192:176):fine?(w>=1600?320:512):256;
    I tol=w>=60000?Q/4:w>=20000?Q/20:w>=7000?Q/72:w>=2000?Q/256:fine?Q/4096:Q/1024;
    if(setup(N)&&check(min(Q,(p-r)*M/D),Q,tol,s)){s.leaves++;return true;}
   }
   if(dep>31||w<100){
    printf("FAIL E=%lld G=%lld gain=%lld d=%lld,%lld q=%lld,%lld tau=%lld,%lld M=%lld U=%lld\n",E,G,gain,d,D,q,r,t,T,M,U);
    
    puts("");fflush(stdout);return false;
   }
   Box a{E,G,q,r},b{E,G,q,r};
   if(w==2*(G-E))a.G=b.E=(G+E)/2;
   else a.r=b.q=(r+q)/2;
   return a.rec(dep+1,s)&&b.rec(dep+1,s);
 }
};
void extra_height(){
 for(I n:{64}){
  I sum=0;
  // 0.16 to 1.99
  for(I i=0;i<n;i++){
   I x=16000000+183000000*i/n,y=16000000+183000000*(i+1)/n;
   I J0=j(x,17904932),J1=j(y,17904932);
   I F=12584000+up(72500000*y,Q),f=12584000+up(72500000*x,Q);
   I u=max(up(F*Q,J1),up(f*Q,J0));if(u>=Q){assert(false);}
   I R=sr(Q*Q-u*u);
   I m=max({I(0),x-Q,Q-y});
   I a=min(Q/2,I(B(8000000)*m*m/(F*F)));
   I G;
   if(B(Q-a)*R*R<B(a)*Q*Q)G=2*sr(a*(Q-a));
   else G=(Q-a)*R/Q+a*Q/R;
   sum+=(y-x)*G;
  }
  assert(B(17904931)*sum>B(16500000)*Q*Q);
 }
}

template<bool fine> int run(I b,I e,I N){
 if (fine) assert(72450000<=b&&e<=72500000);
 I v=0,l=0,a=0,c=0,m=Q,ok=0;
 #pragma omp parallel for schedule(dynamic) reduction(+:v,l,a,c,ok) reduction(min:m)
 for(I i=0;i<N;i++){
   Stats s;
   Box<fine> B{0,5200000,b+(e-b)*i/N,b+(e-b)*(i+1)/N};
   bool good=B.rec(0,s);
   ok+=good;v+=s.visits;l+=s.leaves;a+=s.integrals;c+=s.cells;m=min(m,s.margin);
   if(i%10==0||!good){fprintf(stderr,"i=%lld ok=%d visits=%lld verified=%lld totals=%lld min=%lld\n",i,good,s.visits,s.leaves,s.cells,s.margin);fflush(stderr);}
 }
 printf("ok=%lld/%lld visits=%lld leaves=%lld integrals=%lld cells=%lld margin=%lld\n",ok,N,v,l,a,c,m);
 return ok!=N;
}

int main(){
 extra_height();
 return run<true>(72450000,72480000,24)
     || run<false>(72480000,72500000,12)
     || run<false>(72500000,73600000,44);
}
