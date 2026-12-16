// g++ -O3 -std=c++17 one_check.cpp -o one_check && ./one_check
// Keep assertions enabled. GCC or Clang with 128-bit integers.
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
using std::min;
using std::max;
using I = long long;
using W = __int128;
namespace image {
constexpr int N=4096, K=11*N;
constexpr W A=W(1)<<96, B=W(1)<<48, T=W(1)<<24;
W pdf[K+1],cdf[K+1];
// Upper bound for (a/A)(b/A) in units of 1/A, excess at most 2.
W product(W a,W b){
 assert(0<=a && a<=2*A && 0<=b && b<=2*A);
 W h=a>>48, l=a&(B-1), j=b>>48, m=b&(B-1);
 return h*j+((h*m+j*l)>>48)+2;
}
void init(){
 // Binary long division for floor(2^96 times the first 28 decimal
 // digits of 1/sqrt(2pi), after the decimal point).
 W c=(W(3989422804014326LL)*1000000000000LL+779399460599LL);
 W base=W(100000000000000LL)*100000000000000LL;
 W g=0;
 for(int i=0;i<96;i++){ c*=2; g=2*g+c/base; c%=base; }
 for(int k=0;k<=K;k++){
  // y=k^2/(128*N^2) < 1. Degree 28 alternating Taylor sum.
  W term=A,z=A;
  for(int i=1;i<=28;i++){
   term=(term*k*k)/(W(128)*N*N*i);
   z+=(i%2 ? -term : term);
  }
  for(int i=0;i<6;i++) z=product(z,z);
  W v=product(z,g);
  pdf[k]=v+8192;
  if(k) cdf[k]=cdf[k-1]+max(W(0),v-8192);
 }
}
// A density upper bound on [lo/N,hi/N]. Beyond 11 use phi(11).
W density(int lo,int hi){
 int k=max(0,max(lo,-hi));
 return pdf[min(k,K)];
}
W integral(int k){return k>=0?cdf[min(k,K)]:-cdf[min(-k,K)];}
// N*A times a lower Riemann sum, dropping any parts outside [-11,11].
W mass(int l,int u){return max(W(0),integral(u)-integral(l));}
int count=0, smallest=N;
W calls=0;
// Image coordinates: H in [h,H]/N, s in [s,S]/N, x in [x,X]/N.
// Bound p and r by the leading images. The final check includes tails.
bool test(int h,int H,int s,int S,int step){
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
  calls++;
 }
 return W(4)*S*(H-s)*sum*1000003 < W(1000000)*h*N*N*T;
}
void check(int h,int H,int s,int S){
 if(50*S<7*h || 2*s>H) return;
 int w=max(H-h,S-s);
 if(w<=N/4 && test(h,H,s,S,max(1,w))){
  count++; smallest=min(w,smallest); return;
 }
 assert(w>1);
 int m=(h+H)/2,n=(s+S)/2;
 if(H-h>=S-s){check(h,m,s,S); check(m,H,s,S);}
 else{check(h,H,s,n); check(h,H,n,S);}
}
void run(){
 init(); check(3*N,10*N,0,5*N);
 printf("Images: %d leaves, minimum width %d, %lld spatial boxes\n",count,smallest,(I)calls);fflush(stdout);
}
}
namespace fourier {
constexpr I U=I(1)<<26;
constexpr int L=4096, M=6;
struct R{I a,b;};
R operator+(R x,R y){return {x.a+y.a,x.b+y.b};}
R operator-(R x,R y){return {x.a-y.b,x.b-y.a};}
void small(R x){assert(x.a>-(I(1)<<31)&&x.b<(I(1)<<31)&&x.a<=x.b);}
R operator*(R x,R y){
 small(x);small(y);
 I p=x.a*y.a,q=x.a*y.b,r=x.b*y.a,s=x.b*y.b;
 return {min(min(p,q),min(r,s))/U-1,max(max(p,q),max(r,s))/U+1};
}
R operator/(R x,R y){
 assert(y.a>0 && x.a>-(I(1)<<36) && x.b<(I(1)<<36));
 return {x.a*U/(x.a>=0?y.b:y.a)-1,x.b*U/(x.b>=0?y.a:y.b)+1};
}
R sq(R x){
 small(x);
 I u=x.a*x.a,v=x.b*x.b;
 return {x.a<=0&&x.b>=0?0:min(u,v)/U,max(u,v)/U+1};
}
constexpr R one{U,U},two{2*U,2*U},zero{0,0},tiny{-1,1};
R pi{3141592653LL*U/1000000000LL,3141592654LL*U/1000000000LL+1};
R tab[L/2+1];
void init(){
 for(int i=0;i<=L/2;i++){
  R z{U*i/L,U*i/L};
  R t=sq(pi*z),term=one,sum=one;
  for(int j=1;j<=9;j++){
   term=term*t/R{2*j*(2*j-1)*U,2*j*(2*j-1)*U};
   if(j%2) sum=sum-term; else sum=sum+term;
  }
  tab[i]=sum+tiny;
 }
}
R cosine(int x){
 int j=abs(x)%(2*L);
 j=min(j,2*L-j);
 return j>L/2?zero-tab[L-j]:tab[j];
}
R cosbox(int x,int y){
 R u=cosine(x),v=cosine(y);
 R w{min(u.a,v.a),max(u.b,v.b)};
 for(int n=x/L-1;n<=y/L+1;n++) if(x<=n*L&&n*L<=y){
  if(n%2) w.a=-U; else w.b=U;
 }
 return w;
}
int count=0,smallest=L;
I calls=0;
// Fourier coordinates: a in [l,h]/L, rho in [m,n]/L, theta/pi in [x,X]/L.
// D, E, V, S are the four series of the accompanying proof.
bool test(int l,int h,int m,int n,int step){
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
 W sum=0;
 for(int x=0;x<L;x+=step){
  int X=min(x+step,L);
  R d=tiny,e=tiny,v=tiny,s=tiny;
  for(int k=1;k<=M;k++){
   R c=cosbox(x*k,X*k),z=cosbox(x*k-L/2,X*k-L/2);
   d=d+D[k]*c;
   e=e+E[k]*c;
   v=v+V[k]*c;
   s=s+S[k]*z;
  }
  R q=one+rho*v, u=one-rho*v*a/b;
  if(q.a<U/4096||u.a<U/4096)return false;
  R ss=sq(s);
  R f=(sq(d)-ss)/q, g=(sq(e)-ss)/u;
  W y=W(f.b>=0?b.b:b.a)*f.b/U+1;
  W z=W(g.b>=0?a.b:a.a)*g.b/U+1;
  sum+=(X-x)*(y+z);
  calls++;
 }
 return sum<0;
}
void check(int l,int h,int m,int n){
 int w=max(h-l,n-m);
 if(w<=L/32 && test(l,h,m,n,max(w*2,1))){
  count++; smallest=min(smallest,w); return;
 }
 if(w<=1){printf("failed %d %d %d %d\n",l,h,m,n);fflush(stdout);}
 assert(w>1);
 if(h-l>=n-m){int k=(l+h)/2; check(l,k,m,n); check(k,h,m,n);}
 else{int k=(m+n)/2;check(l,h,m,k);check(l,h,k,n);}
}
void run(){
 init(); check(7*L/50,L/2,0,58*L/100+1);
 printf("Fourier: %d leaves, minimum width %d, %lld spatial boxes\n",count,smallest,calls);
}
}
int main(){image::run(); fourier::run(); return 0;}
