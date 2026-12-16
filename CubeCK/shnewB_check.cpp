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
  R u=zero, rho=frac(r,100000);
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
 return pw(lam,8)*(one-lam)*h*(t3-frac(9,1)*p)/frac(18,1)
       +pw(lam,24)*(a*u)*sq(g5)/frac(50,1);
}
R eTable[N+1],geTable[N+1],L4,target;
// Given lower bounds d/U, b/10000, enclose P(x)/x^2 on the table.
void fill(R *arr,I d,I b){
 assert(d>U/2 && d<=U && b>=0 && b<3000000);
 for(I i=0;i<=N;i++){
  W t=W(b)*U*i*i/(W(10000)*N*N);
  I low=0,high=4*U;
  for(int j=0;j<28;j++){
   I r=(low+high)/2;
   W den=d+2*t*r/U;
   if(r*den*den<W(U)*U*U)low=r;else high=r;
  }
  I r=low;
  W den=d+2*t*r/U;
  W ub=W(U)*U/den+t*r*r/(W(U)*U)+2;
  assert(ub>=0 && ub<3*U);
  arr[i]={0,(I)ub};
 }
}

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
  -D*L4*(frac(49,100)*V3+frac(51,100)*V4)
  -pw(lam,4)*S-pw(lam,15)*(S4+frac(30,1000)*S)
  +K*pw(lam,8)*(third(sq(x),A0)/R{18*U,18*U}+third(sq(x),A1)/R{18*U,18*U});
 base=base+K*(correction(sq(x),A0,lam)+correction(sq(x),A1,lam));
 R j=sq(x)*(A0-A1)/two;
 base=base+K*lam*(one-l2)*Gm*(one-fromtable(gTable,j));
 R g0=sq(x)*g;
 base=base+K*l2*(one-l2)*(sq(x)*sq(g)*(one-fromtable(geTable,g0))-p*g)-target*g;
 for(int i:{-1,1}){
  R w=i>0?y:zero-y;
  R off=(one-w)/two, center=(one+w)/two;
  R m=(fromtable(sincTable,x)+w*fromtable(sincTable,x*y))/two+frac(mode,10000)*center;
  R val=base-l1*l2*sq(m)-A*(l1*sq(center)+(one-l2)*sq(off)*fromtable(pTable,x*off));
  if(bonus.a>=0)
   val=val+bonus*(bot*g-sq(off)*fromtable(pTable,x*off));
  val=val+A*lam*(one-l2)*sq(center)*(one-fromtable(eTable,x*center));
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
struct Row { I z,q,l,h,hg,L,b,bg,eta,a,b2,bg2; };
constexpr Row rows[]={
{100,104,0,410,933,6352,318252,1683293,0,0,17046,17047},
{100,104,410,630,933,6352,169556,1683293,270,1017,42632,18329},
{100,104,630,1000,933,6352,50314,1683293,1422,3114,82521,24028},
{104,110,0,410,969,6402,305715,1532351,0,0,13995,13995},
{104,110,410,630,969,6402,163353,1532351,275,1011,41318,15048},
{104,110,630,1000,969,6402,49126,1532351,1441,3175,79061,20534},
{110,118,0,410,1015,6464,290293,1363725,0,0,10649,10645},
{110,118,410,630,1015,6464,155615,1363725,282,986,38831,11449},
{110,118,630,1000,1015,6464,47340,1363725,1475,3194,66346,16485},
{118,129,0,450,1077,6544,248707,1175627,0,0,7065,7063},
{118,129,450,670,1077,6544,128309,1175627,397,1570,29975,8442},
{118,129,670,1000,1077,6544,36137,1175627,1912,3484,64731,15257},
{129,144,0,450,1159,6644,227958,978653,0,0,3510,3506},
{129,144,450,670,1159,6644,117991,978653,417,1422,22313,4579},
{129,144,670,1000,1159,6644,35077,978653,1925,3484,47376,12697},
{144,162,0,500,1254,6753,187432,804012,0,0,588,589},
{144,162,500,820,1254,6753,75656,804012,736,1611,18891,1636},
{144,162,820,1000,1254,6753,18342,804012,4000,3500,112026,20165},
{162,183,0,500,1360,6868,168954,656273,0,0,0,0},
{162,183,500,720,1360,6868,75931,656273,778,1611,11426,0},
{162,183,720,1000,1360,6868,27750,656273,2324,3484,37501,17851},
{183,206,0,550,1471,6981,139625,539008,0,0,0,0},
{183,206,550,870,1471,6981,52836,539008,1018,1955,8075,391},
{183,206,870,1000,1471,6981,17745,539008,4000,3500,121982,15858},
{206,231,0,500,1588,7092,138383,445259,0,0,0,0},
{206,231,500,720,1588,7092,69146,445259,658,1607,1734,0},
{206,231,720,1000,1588,7092,26333,445259,2270,3484,15110,11497},
{231,254,0,500,1692,7186,127527,380050,0,0,0,0},
{231,254,500,660,1692,7186,67145,380050,723,1525,0,0},
{231,254,660,1000,1692,7186,30517,380050,1738,2668,5901,4165},
{254,274,0,500,1780,7261,119221,334892,0,0,0,0},
{254,274,500,660,1780,7261,64405,334892,696,1477,0,0},
{254,274,660,1000,1780,7261,29749,334892,1700,2526,3645,3515},
{274,290,0,450,1848,7318,125160,304772,0,0,0,0},
{274,290,450,550,1848,7318,76973,304772,575,763,0,0},
{274,290,550,770,1848,7318,44463,304772,1110,1611,0,0},
{274,290,770,1000,1848,7318,20480,304772,2913,3500,11005,11264},
{290,300,0,450,1890,7353,120988,288066,0,0,0,0},
{290,300,450,530,1890,7353,77052,288066,585,763,0,0},
{290,300,530,690,1890,7353,49869,288066,1007,1611,0,0},
{290,300,690,1000,1890,7353,27205,288066,1814,2829,1575,4235},
};
// exact multiplication of a nonnegative integer by factors <=10^12, radix 10^6
struct Big{
 I v[1000]={1}; int n=1;
 void mul(I a,int times){
  assert(a>0&&a<=1000000000000LL);
  while(times-->0){
   I carry=0;
   for(int j=0;j<n;j++){
    I x=v[j]*a+carry;v[j]=x%1000000;carry=x/1000000;
   }
   while(carry>0){assert(n<1000);v[n++]=carry%1000000;carry/=1000000;}
  }
 }
 bool above(const Big& y) const {
  if(n!=y.n)return n>y.n;
  for(int j=n-1;j>=0;j--) if(v[j]!=y.v[j])return v[j]>y.v[j];
  return false;
 }
};
void run(){
 I last=100,lastH=0,prev=0,total=0;
 R lambda{83828260LL*U/100000000,83828261LL*U/100000000+1};
 for(const Row& s: rows){
  assert(s.z==last && s.l==lastH && s.q>s.z && s.h>s.l);
  if(lastH)assert(prev==s.q);
  prev=s.q;lastH=s.h;
  if(lastH==1000){last=s.q;lastH=0;}
  assert(2*s.hg*s.hg*s.hg>=15*s.q*s.q*10000LL);
  Big X,Y;
  X.mul(83828260LL*s.L,355);
  Y.mul(s.q,49);Y.mul(10000,3*355-49);
  assert(X.above(Y));
  p=frac(s.q,10000);bot=frac(s.l,1000);top=frac(s.h,1000);
  A=frac(503,1000);D=frac(89,1000);L4=frac(s.L,10000);
  bonus=frac(s.eta,10000); mode=s.a;
  target=frac(54,100000)/(lambda*frac(s.z,10000));
  fill(pTable,U-I(W(3)*U*s.q*s.h*s.b/100000000000LL)-1,s.b);
  fill(gTable,U-I(W(3)*U*s.q*s.hg*s.bg/1000000000000LL)-1,s.bg);
  fill(eTable,U-I(W(15)*U*s.q*(1000-s.l)*s.b2/100000000000LL)-1,s.b2);
  fill(geTable,U-I(W(15)*U*s.q*s.bg2/100000000LL)-1,s.bg2);
  countBoxes=0;
  printf("p %lld %lld W/p %lld %lld   ",s.z,s.q,s.l,s.h);fflush(stdout);
  check(0,U,0,U,lambda.a,lambda.b);
  printf("%lld boxes\n",countBoxes);fflush(stdout);total+=countBoxes;
 }
 assert(last==300 && lastH==0);
 printf("Verified %lld boxes for the deficit.\n",total);
}
}
int main(){
 fourier::init();paired::tables();paired::endpoint(91557,592);
 other::run(1,4,1,30638,30639,503,89);
 paired::run();
}
