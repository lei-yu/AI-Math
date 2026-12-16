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
 for(int k=1;k<=9;k++){
  result=result-two*pw(lam,k*k)*cosbox(2*k*l,2*k*h);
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
 for(int h=L/2;h>L/32;h-=da){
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
  R lam=sq(rho); I answer=curvature(l,h,lam,(one+lam*R{top,top}).b,A,B);
  if(!pair.add(answer)){ printf("fail Fourier %d %d %d %lld\n",m,n,l,answer); fflush(stdout);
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
  R m=(fromtable(sincTable,x)+w*fromtable(sincTable,x*y))/two+frac(1,5)*center;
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
 paired::endpoint(88,611);
 paired::endpoint(89,606);
 for(int i:{89,90}){
  int r=i-1,A=i==89?534:529,D=77;
  paired::run(r,i,50,A,D,5170,0,570,0,11500);
  paired::run(r,i,50,A,D,3370,570,630,86,11500);
  paired::run(r,i,50,A,D,2550,630,740,130,11500);
  paired::run(r,i,50,A,D,1930,740,1000,145,11500);
 }
 other::run(4,16,16,25449,26655,534,77);
 other::run(4,16,16,26654,28033,529,77);
 paired::endpoint(86,620);
 paired::endpoint(87,615);
 for(int i:{87,88}){
  int r=i-1,A=i==87?544:539,D=76;
  paired::run(r,i,70,A,D,3430,0,610,0,4500);
  paired::run(r,i,70,A,D,2250,610,670,103,4500);
  paired::run(r,i,70,A,D,1690,670,790,157,4000);
  paired::run(r,i,70,A,D,1210,790,1000,216,500);
 }
 other::run(4,16,16,23429,24383,544,76);
 other::run(4,16,16,24382,25450,539,76);
 paired::endpoint(84,628);
 paired::endpoint(85,624);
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
 other::run(4,16,16,21791,22571,557,71);
 other::run(4,16,16,22570,23430,552,72);
 paired::endpoint(82,635);
 paired::run(82,84,110,571,64,1200,0,650,0);
 paired::run(82,84,110,571,64,1000,650,700,76);
 paired::run(82,84,110,571,64,1000,700,750,155);
 paired::run(82,84,110,571,64,960,750,850,205);
 paired::run(82,84,110,571,64,880,850,1000,190);
 other::run(4,16,16,20425,21792,571,64);
 paired::endpoint(70,669);
 paired::endpoint(75,658);
 paired::endpoint(78,650);
 paired::run(0,60,200,694,0,340);
 paired::run(60,70,150,694,0,420);
 paired::run(70,75,120,669,0,370);
 paired::run(75,78,120,658,0,330);
 paired::run(78,80,120,606,44,270);
 paired::endpoint(80,642);paired::endpoint(81,638);
 paired::run(80,81,120,586,56,230);
 paired::run(81,82,120,580,58,212);
 other::run(4,16,16,19262,19822,586,56);
 other::run(4,16,16,19821,20426,580,58);
 balance::run(4,16,16);
 other::run(8,32,32,12288,15236,694,0);
 other::run(8,32,32,15235,16965,669,0);
 other::run(8,32,32,16964,18255,658,0);
 other::run(8,32,32,18254,19263,606,44);
}
