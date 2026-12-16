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
  R u=zero, rho=frac(r,100);
  for(int k=1;k<15;k+=2){
   R t=pw(rho,k*k)*cosine(i*k)/(pi*R{k*U,k*U});
   if(k%4==1)u=u+t; else u=u-t;
  }
  u=two*two*u+R{-2,2};
  R y=sq(u),term=y;
  for(int j=2;j<=45;j++){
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
  R slope=one-alpha*y-two*b*sq(x)*pw(y,3);
  if(slope.a>0) l=j;
  else if(slope.b<0) h=j;
  else{
   I d=2*max(-slope.a,slope.b)+2;
   l=j-d;h=j+d;break;
  }
 }
 R y={l,h};
 return two*y-alpha*sq(y)-b*sq(x)*pw(y,4);
}
R third(R x,R g){
 R q=g*(two-x*g);
 R v=x*q; v.a=max(I(0),v.a);v.b=min(U,v.b);return q*sq((one+two)-(two*two)*v);
}
bool box(R x,R y,R lam){
 R K=two*two/sq(pi), A0=fromtable(gammaTable,x),A1=sq(y)*fromtable(gammaTable,x*y);
 R g=(A0+A1)/two, E2=sq(x)*(sq(A0)+sq(A1))/two, Gm=sq(x)*sq((A0-A1)/two);
 R V=(one+sq(y))/two;
 R S=(sq(fromtable(sincTable,x))+sq(y)*sq(fromtable(sincTable,x*y)))/two;
 R l2=sq(lam),l1=lam*(one-lam);
 R base=K*(two-(one-l2)*p)*g
  -K*(l2*E2+l1*Gm)-A*l2*V-D*frac(701,1000)*V-pw(lam,4)*S-frac(1001,1000)*pw(lam,15)*V;
 if(bonus.a>=0){
  R V4=sq(x)*(one+sq(sq(y)))/two;
  base=base+D*(frac(701,1000)*V-frac((mode==84?647:(mode==85?667:mode==86?686:mode==87?706:mode==88?727:mode==89?748:769)),1000)*V4-(mode==84?frac(84,1000):frac(mode==85?707:mode==86?677:mode==87?645:mode==88?611:mode==89?576:539,1000)*p)*V)
    +pw(lam,15)*(frac(mode==84?999:mode<=86?998:mode<=88?994:986,1000)*V-S)
    +K*pw(lam,8)*(third(sq(x),A0)/R{18*U,18*U}+third(sq(x),A1)/R{18*U,18*U});
 }
 if(mode>=87){
  R j=sq(x)*(A0-A1)/two;
  base=base+K*lam*(one-l2)*Gm*(one-fromtable(gTable,j));
 }
 for(int i:{-1,1}){
  R w=i>0?y:zero-y;
  R off=(one-w)/two, center=(one+w)/two;
  R m=(fromtable(sincTable,x)+w*fromtable(sincTable,x*y))/two+(mode<=75?zero:frac(1,5))*center;
  R C=one/two-A*(one-l2)-D*frac(1,6); if(C.a<=0 && mode>75)return false;
  R add=zero;
  if(mode<=75){
   if(mode>55){add=(zero-C)/lam;add.a=max(I(0),add.a);add.b=max(I(0),add.b);}
   C=one;
  }
  R R0=one-sq(mode<=75?zero:frac(1,5))*l1*l2*lam/C; if(R0.a<=0)return false;
  R val=base-add*sq(center)-l1*l2*sq(m)/R0-A*(l1*sq(center)+(one-l2)*sq(off)*fromtable(pTable,x*off));
  if(mode==55){
   val=K*(two-(one-l2)*p)*g-K*(l2*E2+l1*Gm)-pw(lam,3)*S-frac(1001,1000)*pw(lam,15)*V
        -frac(635,1000)*sq(off)-frac(445,1000)*sq(center)-frac(65,1000)*V;
  }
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
void run(int lo,int hi,int p0,int a0,int d0,int b0,int l=0,int h=1000,int e=-1,int bg0=0){
 mode=hi;bot=frac(l,1000);top=frac(h,1000);bonus=e<0?R{-U,-U}:R{e*U/1000,e*U/1000+1};
 p=frac(p0,1000);b=frac(b0,1000);
 A=frac(a0,1000);D=frac(d0,1000);
 alpha=one-(one+two)*p*b*top;
 assert(alpha.a>U/2);
 for(I j=0;j<=N;j++)pTable[j]=dual({U*j/N,U*j/N});
 if(mode>=87){
  b=frac(bg0,1000);
  alpha=one-(one+two)*p*b*(mode<=88?frac(500,1000):frac(275,1000));
  assert(alpha.a>U/2);
  for(I j=0;j<=N;j++)gTable[j]=dual({U*j/N,U*j/N});
 }
 countBoxes=0;
 check(0,U,0,U,max(0LL,frac(lo*lo,10000).a),frac(hi*hi,10000).b);
 printf("Pair %d to %d, p<=%d/1000, %lld boxes\n",lo,hi,p0,countBoxes);fflush(stdout);
}
}
int main(){
 fourier::init();
 paired::tables();
 paired::run(0,55,110,694,0,340);
 paired::run(55,60,110,694,0,340);
 paired::run(60,70,110,694,0,420);
 paired::run(70,75,110,669,0,370);
 for(int i:{89,90}){
  int r=i-1,A=i==89?534:529,D=77;
  paired::run(r,i,50,A,D,5170,0,570,0,11500);
  paired::run(r,i,50,A,D,3370,570,630,86,11500);
  paired::run(r,i,50,A,D,2550,630,740,130,11500);
  paired::run(r,i,50,A,D,1930,740,1000,145,11500);
 }
 for(int i:{87,88}){
  int r=i-1,A=i==87?544:539,D=76;
  paired::run(r,i,70,A,D,3430,0,610,0,4500);
  paired::run(r,i,70,A,D,2250,610,670,103,4500);
  paired::run(r,i,70,A,D,1690,670,790,157,4000);
  paired::run(r,i,70,A,D,1210,790,1000,216,500);
 }
 for(int i:{85,86}){
  int r=i-1,A=i==85?557:552,D=i==85?71:72;
  paired::run(r,i,80,A,D,1800,0,660,0);
  paired::run(r,i,85,A,D,1550,660,710,160);
  paired::run(r,i,90,A,D,1220,710,750,220);
  paired::run(r,i,95,A,D,1140,750,787,220);
  paired::run(r,i,100,A,D,1090,787,820,210);
  paired::run(r,i,110,A,D,970,820,910,210);
  paired::run(r,i,110,A,D,900,910,1000,220);
 }
 paired::run(82,84,110,571,64,1200,0,650,0);
 paired::run(82,84,110,571,64,1000,650,700,76);
 paired::run(82,84,110,571,64,1000,700,750,155);
 paired::run(82,84,110,571,64,960,750,850,205);
 paired::run(82,84,110,571,64,880,850,1000,190);
 
 
 
 paired::run(75,78,120,658,0,330);
 paired::run(78,80,120,606,44,270);
 paired::run(80,81,120,586,56,230);
 paired::run(81,82,120,580,58,212);
}