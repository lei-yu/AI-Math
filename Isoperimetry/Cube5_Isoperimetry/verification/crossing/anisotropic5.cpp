#ifdef NDEBUG
#error "Enable assertions"
#endif
// Coordinate trace gap at a = 6561/(8192*pi^2). All real bounds use scale S.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I S=100000000, t0=17904931,t1=17904932, C=102828559, th=37500000, Dmax=301500000;
I up(W a,W b){ assert(a>=0&&b>0);return I((a+b-1)/b); }
I sq(I a){
 assert(a>=0); I v=I(sqrt(double(a)));
 while(v*v>a)--v;
 while((v+1)*(v+1)<=a)++v;
 return v;
}
I cb(W a){
 assert(a>=0); I v=I(cbrt(double(a)));
 while(W(v)*v*v>a)--v;
 while(W(v+1)*(v+1)*(v+1)<=a)++v;
 return v;
}
W fourth(I i){return W(i)*i*i*i;}
struct Node{ I x,B,r,Z; };
template<int N> struct Mesh{
 static constexpr int n=4*N/3;
 array<Node,n+1> z;
 array<I,2*N> zz;
 Mesh(){
  for(I i=0;i<=n;i++){
   W p=fourth(N),u=fourth(i);
   I x=u*S/p;
   I b1=W(i)*i*i*S/(I(N)*N*N), b2=cb(W(x)*x*S);
   I B=min(b1,b2),Z=min(I(W(C)*i*i*i/(I(N)*N*N)),b2);
   I r=(i<=N)?S:up(W(i)*i*i*S*S,W(B)*N*N*N);
   z[i]={x,B,r,Z};
  }
  zz[0]=0;
  for(I i=1;i<2*N;i++)zz[i]=sq(sq(W(i)*i*i*S*S/(W(N)*N*N))*S);
 }
 I tail(I q,I d)const{
  I y=sq((sq(d*S)+1)*S)+1;
  I sum=S;
  for(I i=1;i<2*N;++i){
   I a=up(W(y)*(S*N+q*i),W(zz[i])*N);
   sum+=a>=S?S:S-sq(S*S-a*a);
  }
  return up(W(t1)*sum,S*N);
 }
 bool aniso(I q,I Q,I w,I v)const{
  for(I a:{q,Q})for(I b:{w,v}){
    W cost=0; I last=0;
    for(I i=1;i<=n;i++){
      auto j=z[i];
      I hi=3*S+v-4*q+up(W(q)*(j.x+1),S);
      if(hi>=j.B){last=0;continue;}
      I f=3*S+b-4*a+up(W(a)*(j.x+1),S);
      I x=up(W(f)*S,j.Z);assert(x<=S);
      I g=sq(S*S-x*x);
      if(last){
        I L=10*i*i*i-20*i*i+15*i-4;
        I R=10*i*i*i-10*i*i+5*i-1;
        cost+=W(last)*L+W(g)*R;
      }
      last=g;
    }
    if(W(t0)*cost*8<=5*fourth(N)*S*(24*a-16*S-7*b))return false;
  }
  return true;
 }
 bool ok(I q,I Q,I d,I D,bool dbg=false)const{
  I M=224700000;
  I m=224700000;
  I u=2*d,U=2*D;
  I g=S-q-d;
  if(M<2*S||(S-Q-D)*m<th*(m-S))return false;
  I last=0;W cost=0;W sum=0;
  const I K=tail(Q,D);
  if(K>2*S/5)return false;
  for(I i=1;i<=n;i++){
   auto b=z[i],a=z[i-1];
   I m1=D+up(W(Q)*(b.x+1),S);
   I r=b.B ? min(S,up(W(m1)*S,b.B)):S;
   I v=sq(S*S-r*r);
   if(last&&v){
    I L=10*i*i*i-20*i*i+15*i-4;
    I R=10*i*i*i-10*i*i+5*i-1;
    cost+=W(last)*L+W(v)*R;
   }
   last=v;
   if(b.x<u||a.x>=m)continue;
   I h=S-I(W(a.x)*S/m);
   I lo=d+I(W(q)*a.x/S);
   if(i<=N)lo=max(lo,I(W(2*q)*d/S)+d);
   I r0=a.B?min(S,up(W(D+up(W(Q)*(a.x+1),S))*S,a.B)):S;
   I A=max(r,r0);
   if(i<=N)A=min(A,up(i*(Q+S/2),N));
   if(A>=S)return false;
   I R2=S*S-A*A;
   if(W(th)*h*max<I>(0,A*A+A*S-S*S)>W(lo)*S*R2)return false;
   sum+=up(W(h)*b.r*A,W(S)*sq(R2));
  }
  I G=up(4*W(t1)*sum,W(N)*S);
  I mass=W(t0)*cost/(5*fourth(N)*S);
  if(mass>g)return true;
  I L=S-up(W(S)*S,M)-G-up((g-mass)*S,th);
  if(L<=0)return false;
  I e=W(L)*m/(m-u);
  assert(e<=S);
  // A lower bound e for lambda*ell at the crossing. Use lambda >= 0.9.
  if (mass*10<g*9)return false;
  I y=e*u/S;
  I val=I(W(e)*(S-U)/S)-up(W(g)*e*e*2*D,W(S)*S*(S*9/10))-up(W(K)*(2*S*S-2*y*S+y*y),2*W(S)*S);
  if(dbg)printf("mass %.6lf G %.6lf L %.6lf e %.6lf K %.6lf margin %.6lf\n",mass/double(S),G/double(S),L/double(S),e/double(S),K/double(S),val/double(S));
  return val>0;
 }
};
Mesh<480> m0;Mesh<1200> m1;Mesh<3600> m2;Mesh<9600> m3;
I nodes=0,leaves[4]={};
void test(I q,I Q,I d,I D){
 if(d+4*q>Dmax)return;
 ++nodes;
 I size=max(Q-q,D-d);
 if(m0.ok(q,Q,d,D)){leaves[0]++;return;}
 if(size<400000&&m1.ok(q,Q,d,D)){leaves[1]++;return;}
 if(size<140000&&m2.ok(q,Q,d,D)){leaves[2]++;return;}
 if(size<60000&&m3.ok(q,Q,d,D)){leaves[3]++;return;}
 if(size<80){printf("failed %lld %lld %lld %lld\n",q,Q,d,D);m3.ok(q,Q,d,D,true);exit(1);}
 if(Q-q>=D-d){I h=(q+Q)/2;test(q,h,d,D);test(h,Q,d,D);}
 else{I h=(d+D)/2;test(q,Q,d,h);test(q,Q,h,D);}
}
void sweep(I q,I Q,I w,I v){
 ++nodes;
 I size=max(3*(Q-q),v-w);
 if(m0.aniso(q,Q,w,v)){leaves[0]++;return;}
 if(size<400000&&m1.aniso(q,Q,w,v)){leaves[1]++;return;}
 if(size<140000&&m2.aniso(q,Q,w,v)){leaves[2]++;return;}
 if(size<60000&&m3.aniso(q,Q,w,v)){leaves[3]++;return;}
 if(size<80){printf("anisotropic failed %lld %lld %lld %lld\n",q,Q,w,v);exit(1);}
 if(3*(Q-q)>=v-w){I h=(q+Q)/2;sweep(q,h,w,v);sweep(h,Q,w,v);}
 else{I h=(w+v)/2;sweep(q,Q,w,h);sweep(q,Q,h,v);}
}
int main(){
 sweep(72000000,74280000,0,1500000);
 printf("Anisotropic %lld nodes. Leaves %lld %lld %lld %lld\n",nodes,leaves[0],leaves[1],leaves[2],leaves[3]);fflush(stdout);
 nodes=0;for(auto& e:leaves)e=0;
 test(74280000,75000000,3000000,4380000);
 printf("%lld nodes. Leaves %lld %lld %lld %lld\n",nodes,leaves[0],leaves[1],leaves[2],leaves[3]);
}
