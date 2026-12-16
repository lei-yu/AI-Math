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
 R result=R{cup,cup}/(two*two*a*(one-a))-frac(2*A,1000)-frac(12*B,1000)*sq(z);
 for(int k=1;k<=11;k++){
  result=result-two*pw(lam,k*k)*cosbox(2*k*l,2*k*h);
 }
 return result.b+1;
}
}
namespace other {
using namespace image;
using balance::Pair;
using balance::Z;
I boxes=0;
bool attempt(int h,int H,int da,int step,int AA,int BB){
 Pair pair;
 using namespace fourier;
 R lam=balance::expneg(sq(pi/R{h*U/N,H*U/N}));

 for(int b=N/2;b>N/(h>=23429?64:32);b-=da){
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
  W top=(W(4)*S*(H-s)*sum*1000003*U)/(W(1000000)*h*N*N*T)+1;

  I reply=balance::curvature(a,b,lam,(I)top,AA,BB); if(!pair.add(reply)){printf("fail Image %d %d %d %lld\n",h,H,a,reply);fflush(stdout);
   return false;
  }
 }
 return true;
}
void run(int da,int dx,int dh,int lo,int hi,int AA,int BB) {
 balance::checks=0; boxes=0;
 image::init();
 for (int h=lo;h<hi;h+=dh) assert(attempt(h,min(h+dh,hi),da,dx,AA,BB));
 printf("OK image %d %d %d, %lld checks, %lld boxes\n",da,dx,dh,balance::checks,boxes);
}
}
namespace paired {
using namespace fourier;
using balance::frac;
using balance::pw;
constexpr int N=32768;
R gammaTable[N+1], sincTable[N+1], pTable[N+1],gTable[N+1],alpha,b,p,A,D;
I countBoxes; R bot,top,bonus; int mode;
void endpoint(int r,int bound){
 I sum=0;
 for(int i=1;i<=L/2;i++){
  R u=zero, rho=frac(r,1000);
  for(int k=1;k<17;k+=2){
   R t=pw(rho,k*k)*cosine(i*k)/(pi*R{k*U,k*U});
   if(k%4==1)u=u+t; else u=u-t;
  }
  u=two*two*u+R{-2,2};
  R y=sq(u),term=y;
  for(int j=2;j<=100;j++){
   term=term*y;
   sum+=term.a/(2*j*(2*j-1))-1;
  }
 }
 assert(sum/(L/2)>frac(69315-100*bound,100000).b);
}
R sinc(R x){
 R s=one,t=one,w=sq(pi*x);
 for(int i=1;i<=12;i++){
  t=t/(R{2*i*(2*i+1)*U,2*i*(2*i+1)*U})*w;
  if(i%2)s=s-t;else s=s+t;
 }
 return s+tiny;
}
void tables(){
 for(I j=0;j<=N;j++){
  R x={U*j/N,U*j/N};
  gammaTable[j]=sq(pi)*sq(sinc(x/R{4*U,4*U}))/R{8*U,8*U};
  sincTable[j]=sinc(x);
 }
}
R fromtable(const R* arr,R x){
 I l=max(I(0),x.a*N/U), h=min(I(N),x.b*N/U+1);
 assert(l<=h);
 return {arr[h].a,arr[l].b};
}
// P(x)/x^2 is the supremum of 2y-alpha*y^2-b*x^2*y^4.
R dual(R x){
 I l=0,h=2*U;
 while(h-l>1){
  I j=(h+l)/2; R y={j,j};
  R slope=one-alpha*y-two*(b*(sq(x)*pw(y,3)));
  if(slope.a>0) l=j;
  else if(slope.b<0) h=j;
  else{
   I d=2*max(-slope.a,slope.b)+2;
   l=j-d;h=j+d;break;
  }
 }
 R y={l,h};
 return two*y-alpha*sq(y)-b*(sq(x)*pw(y,4));
}
R third(R x,R g){
 R q=g*(two-x*g);
 R v=x*q; v.a=max(I(0),v.a);v.b=min(U,v.b);return q*sq((one+two)-(two*two)*v);
}
R correction(R x,R a,R lam){
 // Divide each harmonic correction by x_input^2=x.
 R t=x*a; t.a=max(0LL,t.a); t.b=min(U,t.b);
 R u=two-t,h=a*sq(one+two-two*t);
 R z=t*u; z.a=max(0LL,z.a);z.b=min(U,z.b);
 R g5=frac(5,1)-(frac(20,1)-frac(16,1)*z)*z;
 g5.a=max(-5*U/4,g5.a);g5.b=min(5*U,g5.b);
 R t3=x*h;t3.a=max(0LL,t3.a);t3.b=min(2*U,t3.b);
 return pw(lam,8)*(one-lam)*h*(t3-frac(27,100))/frac(18,1)
       +pw(lam,24)*(a*u)*sq(g5)/frac(50,1);
}
bool refined;
bool box(R x,R y,R lam){
 R K=two*two/sq(pi), A0=fromtable(gammaTable,x),A1=sq(y)*fromtable(gammaTable,x*y);
 R g=(A0+A1)/two, E2=sq(x)*(sq(A0)+sq(A1))/two, Gm=sq(x)*sq((A0-A1)/two);
 R V=(one+sq(y))/two;
 R S=(sq(fromtable(sincTable,x))+sq(y)*sq(fromtable(sincTable,x*y)))/two;
 R l2=sq(lam),l1=lam*(one-lam);
 R V3=x*(one+pw(y,3))/two,V4=sq(x)*(one+pw(y,4))/two;
 R S4=(sq(fromtable(sincTable,x))*sq(one-two*sq(x)*A0*(two-sq(x)*A0))
      +sq(y)*sq(fromtable(sincTable,x*y))*sq(one-two*sq(x)*A1*(two-sq(x)*A1)))/two;
 R base=K*(two-(one-l2)*p)*g
  -K*(l2*E2+l1*Gm)-A*l2*V
  -D*frac(refined?779:764,1000)*(frac(57,100)*V3+frac(43,100)*V4)
  -pw(lam,4)*S-pw(lam,15)*(S4+frac(refined?56:45,1000)*S)
  +K*pw(lam,8)*(third(sq(x),A0)/R{18*U,18*U}+third(sq(x),A1)/R{18*U,18*U});
 if(refined) base=base+K*(correction(sq(x),A0,lam)+correction(sq(x),A1,lam));
 R j=sq(x)*(A0-A1)/two;
 base=base+K*lam*(one-l2)*Gm*(one-fromtable(gTable,j));
 for(int i:{-1,1}){
  R w=i>0?y:zero-y;
  R off=(one-w)/two, center=(one+w)/two;
  R m=(fromtable(sincTable,x)+w*fromtable(sincTable,x*y))/two+frac(mode,1000)*center;
  R val=base-l1*l2*sq(m)-A*(l1*sq(center)+(one-l2)*sq(off)*fromtable(pTable,x*off));
  if(bonus.a>=0)
   val=val+bonus*(bot*g-sq(off)*fromtable(pTable,x*off));
  if(val.a<=0)return false;
 }
 return true;
}
void check(I x,I X,I y,I Y,I m,I n){
 if(box({x,X},{y,Y},{m,n})){
  countBoxes++;
  return;
 }
 I w=max(max(X-x,Y-y),n-m);
 if(w<U/N){
  printf("fail pair %.9f %.9f %.9f\n",double(x)/U,double(y)/U,double(m)/U);fflush(stdout);abort();
 }
 if(w==X-x){
  I j=(x+X)/2; check(x,j,y,Y,m,n);check(j,X,y,Y,m,n);
 }else if(w==Y-y){
  I j=(y+Y)/2; check(x,X,y,j,m,n);check(x,X,j,Y,m,n);
 }else{
  I j=(m+n)/2;check(x,X,y,Y,m,j);check(x,X,y,Y,j,n);
 }
}
void run(int lo,int hi,int p0,int a0,int d0,int b0,int l=0,int h=1000,int e=-1,int a=-1){
 refined=hi>925;mode=a;bot=frac(l,1000);top=frac(h,1000);bonus=e<0?R{-U,-U}:R{e*U/1000,e*U/1000+1};
 p=frac(p0,1000);b=frac(b0,1000);
 A=frac(a0,1000);D=frac(d0,1000);
 alpha=one-(one+two)*p*b*top;
 assert(alpha.a>U/2);
 for(I j=0;j<=N;j++)pTable[j]=dual({U*j/N,U*j/N});
 {
  b=frac(refined?28:27,1);
  alpha=one-(one+two)*p*b*frac(190,1000);
  assert(alpha.a>U/2);
  for(I j=0;j<=N;j++)gTable[j]=dual({U*j/N,U*j/N});
 }
 countBoxes=0;
 check(0,U,0,U,max(0LL,frac(lo*lo,1000000).a),frac(hi*hi,1000000).b);
 printf("Pair %d to %d, p<=%d/1000, %lld boxes\n",lo,hi,p0,countBoxes);fflush(stdout);
}
}
int main(){
 fourier::init();
 paired::tables();
 paired::run(925,930,30,506,81,13550,0,400,0,0);
 paired::run(925,930,30,506,81,9480,400,460,55,111);
 paired::run(925,930,30,506,81,8700,460,500,57,70);
 paired::run(925,930,30,506,81,6800,500,540,87,130);
 paired::run(925,930,30,506,81,5500,540,590,115,187);
 paired::run(925,930,30,506,81,5160,590,650,113,187);
 paired::run(925,930,30,506,81,4820,650,730,108,140);
 paired::run(925,930,30,506,81,2820,730,1000,197,70);
 for(int r:{925,920,910}){
  int l=(r==925?920:r-10),a=(r==925?512:r==920?515:520),d=(r==925?80:r==920?82:83);
  paired::run(l,r,30,a,d,13000,0,400,0,25);
  paired::run(l,r,30,a,d,8800,400,460,46,75);
  paired::run(l,r,30,a,d,7800,460,520,49,100);
  paired::run(l,r,30,a,d,6700,520,600,52,125);
  paired::run(l,r,30,a,d,4300,600,700,102,160);
  paired::run(l,r,30,a,d,3550,700,1000,92,240);
 }
 paired::endpoint(925,587);
 paired::endpoint(900,603);
 paired::endpoint(910,597);
 paired::endpoint(920,592);
 other::run(4,16,16,32587,33777,506,81);
 other::run(4,16,16,31510,32588,512,80);
 other::run(4,16,16,29628,31511,515,82);
 other::run(4,16,16,28032,29629,520,83);
}