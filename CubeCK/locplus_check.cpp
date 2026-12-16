// g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all locplus_check.cpp -o locplus_check
#define main prior_main
#include "one_check.cpp"
#undef main
namespace dplocal {
constexpr I U=100000000000LL;
constexpr int Z=1000, T=2048;
using image::N;
struct Q{
 I a,b;
 Q(I a,I b):a(a),b(b){assert(a<=b&&a>-100000*U&&b<100000*U);}
 Q(I n=0):Q(n*U,n*U){}
};
Q point(I a){return Q(a,a);}
Q operator+(Q x,Q y){return Q(x.a+y.a,x.b+y.b);}
Q operator-(Q x,Q y){return Q(x.a-y.b,x.b-y.a);}
Q operator*(Q x,Q y){
 W a=W(x.a)*y.a,b=W(x.a)*y.b,c=W(x.b)*y.a,d=W(x.b)*y.b;
 return Q(min(min(a,b),min(c,d))/U-1,max(max(a,b),max(c,d))/U+1);
}
Q operator/(Q x,Q y){
 assert(y.a>0);
 return Q(W(U)*x.a/(x.a>0?y.b:y.a)-1,W(U)*x.b/(x.b>0?y.a:y.b)+1);
}
Q rat(I a,I b){assert(b>0);return Q(W(a)*U/b-1,W(a)*U/b+1);}
Q pi(314159265358,314159265360),s=pi/2,invroot(56418958354,56418958356);
Q sq(Q x){return x*x;}
Q F[4*N+1];
void init(){
 using image::A;
 image::init();
 // Enclose 4 integral phi(x-a) phi(x+a) (1/q + 1/(1-q)) over x >=0
 using image::pdf;using image::mass;using image::density;
 constexpr int h=8,y=8;
 constexpr W V=W(1)<<26;
 for(int a=N/2;a<4*N;a+=h){
  W acc=0;
  for(int x=0;x<7*N;x+=y){
   W q=mass(x+y-a,x+a)/N;
   W p=(mass(a+h-x,11*N)+mass(x+y+a+h,11*N))/N;
   assert(p>0&&q>0);
   W w=image::product(density(x-a-h,x+y-a),density(x+a,x+y+a+h));
   acc+=(w*V/q + w*V/p+2)*y;
  }
  I bound=4*acc*U/(N*V)+1001;
  for(int i=a;i<a+h;i++) F[i]=Q(0,bound);
 }
 for(int a=4*N-2;a>=N/2;a--)F[a].b=max(F[a].b,F[a+1].b);
}
Q curv(Q a,bool analytic=false){
 int n=W(a.a)*N/U;
 assert(n>=N/2);
 if(n<4*N&&!analytic)return Q(0,max(F[n].b,I(1510)*U/1000000))*rat(1005,1000);
 if(n>=10*N)return Q(0,1);
 Q x=rat(n,N);
 W u=image::pdf[n]>>40;
 Q phi(0,u*U/(W(1)<<56)+2);
 return rat(1005,1000)*rat(25067,10000)*phi*(2+sq(x))/x;
}
// k(t)=integral_0^t erf(v/2)dv. t=y/z.
Q kernel(I y,I z){
 if(y>=8*z)return rat(y,z)-2*invroot+Q(0,500);
 constexpr W A=W(1000000000000000000LL);
 W term=A,sum=A/2;
 for(int j=1;j<=96;j++){
  term=term*y*y/(W(4)*z*z*j);
  W v=term/((2*j+1)*(2*j+2));
  sum+=(j%2?-v:v);
 }
 constexpr W err=2000000000;
 return sq(rat(y,z))*invroot*Q((sum-err)*U/A-1,(sum+err)*U/A+1);
}
Q beta(Q p,Q sig){
 // Gaussian tail brackets
 using image::A;
 using image::pdf;
 if(p.b>=U*99/100)return Q(0);
 auto tail=[](int n){
   W l=image::mass(n,11*N)/N;
   W u=l+(n>=0?pdf[n]:2*pdf[0])/N+pdf[11*N]+(W(1)<<28);
   return Q((l>>40)*U/(W(1)<<56)-1,(u>>40)*U/(W(1)<<56)+2);
 };
 int a=-4*N,b=4*N;
 while(b-a>1){
  int h=(a+b)>>1;
  if(tail(h).a>=p.b)a=h;else b=h;
 }
 Q pp=tail(a);assert(pp.a>=p.b);
 Q ph((pdf[abs(a)]>>40)*U/(W(1)<<56)-2,(pdf[abs(a)]>>40)*U/(W(1)<<56)+2);
 Q angle=sig*(rat(1128,1000)-rat(14,100)*sq(sig));
 Q out=angle*rat(79788,100000)*ph/pp*(1-rat(105,100)*sq(rat(a,N)*angle)/24);
 return point(out.a);
}
constexpr int S=1024, M=128, D=256, POW=12;
constexpr I V=I(1)<<20;
constexpr I Lfine=I(1)<<28;
int tbl[S+1][S+1],Y[S+1][POW+1];
I ench[M+1][M+1];
int pl[M+1][D],pu[M+1][D];
void table(){
 for(int i=0;i<=S;i++){
  I x=V*(2*i-S)/S,y=abs(x);
  for(int n=2;n<=POW;n++){
   y=y*abs(x)/V;
   Y[i][n]=x<0?-y:y;
  }
 }
 for(int i=0;i<S;i++)for(int j=i+1;j<=S;j++){
  I sum=0;
  for(int n=2;n<=POW;n++){
   I w=max(0,Y[j][n]-Y[i][n]-2*n);
   sum+=w*w*(4*n-1)/(16*n*n*(2*n-1)*(V*V/Lfine));
  }
  tbl[i][j]=sum;
 }
}
void enhance(int lo,int hi,int L){
 auto floorv=[&](int u){
  return int((I(u)*(u>=0?lo:hi)*N)/(D*M*Z))-1;
 };
 auto ceilv=[&](int u){return -floorv(-u);};
 using image::mass;using image::A;
 for(int i=0;i<=M;i++)for(int j=0;j<D;j++){
  // H = 2z, x=2z*j/D, r=z*(1-i/M)
  int x=2*M*j,y=x+2*M,r=D*(M-i),h=2*D*M;
  W p=mass(ceilv(y-r),floorv(x+r));
  W a=mass(ceilv(r-x),floorv(2*h-y-r))+mass(ceilv(r+y),floorv(2*h+x-r));
  pl[i][j]=(p*S)/(A*N);
  pu[i][j]=S-(a*S)/(A*N);
  assert(0<=pl[i][j]&&pl[i][j]<=pu[i][j]&&pu[i][j]<=S);
 }
 for(int i=0;i<=M;i++)for(int j=0;j<=i;j++){
  I sum=0;
  for(int x=0;x<D;x++)sum+=tbl[pu[i][x]][pl[j][x]];
  ench[i][j]=W(sum)*2*lo*U/(W(Lfine)*D*Z);
 }
}

I lut[4*T+2],kl[4*T+2],ku[4*T+2];
I chi[T+2],d[T+2],g[T+2],b[T+2],a1[T+2],corr[T+2],val[T+2];

bool check(int lo,int hi,int L,int threshold,int alph,int quiet){
 Q sig=pi/2/rat(lo,Z),si=s/rat(hi,Z);
 Q q=rat(threshold,100000),alpha=rat(alph,1000),A=rat(lo,Z),B=rat(hi,Z),step=B/L;
 Q delta=rat(hi,Z*L);
 Q gamma=sq(si)*(1-sq(si)/2);
 assert(L==1024&&alph==180);
 int r=L/4,o=L*3/32;
 Q pclip=q/(sq(s/4)/2-sq(sq(s/4))/24);
 // Interpolation error for the two-variable kernel
 Q ep=point((rat(44,100)*sq(delta)).b);
 // DP lower approximation for beta on each interval, upper cost at vertices
 Q scale=s/L;
 Q H[2*T+2];
 int maxcur=L-1;
 while((A*rat(L-maxcur,L)).a<U/2)maxcur--;
 assert(maxcur>r);
 for(int i=0;i<maxcur;i++){
  Q left=A*rat(L-i-1,L), right=A*rat(L+i,L);
  H[i]=curv(left)+curv(right,left.a<3*U);
 }
 I slope=0,D=0;
 for(int j=0;j<=L;j++){
  if(j&&j<=maxcur){
   I J=(H[j-1]*sq(step)/2).b;
   D+=slope+J;slope+=2*J;
  }
  if(j>maxcur){assert(val[maxcur]<1814*U/1000);D=val[maxcur]+W(1814*U/1000-val[maxcur])*(j-maxcur)/(L-maxcur)+1;}
  val[j]=D;
  Q u=scale*min(j,r),f=scale*max(j-r,0);
  Q V=sq(u)-pclip*sq(f);
  Q gain=2*alpha*gamma*V/sig;
  // If V is negative use sigma_upper instead of sigma_lower
  if(V.a<0)gain=2*alpha*sig*V;
  I W0=D-gain.a;
  if(j>0&&j<=o && H[j-1].b>=(4*alpha*gamma/sig*sq(si)).a){
    if(!quiet)printf("center fails at %.3f %.5g %.5g\n",j*1./L,H[j-1].b*1./U,(4*alpha*gamma/sig*sq(si)).a*1./U);return false;
  }
  d[j]=W0;
  if(j>0&&j<=o&&W0>=0){if(!quiet)printf("initial %d %lld\n",j,W0);return false;}
  if(j>o){
   Q v=scale*(j-1);
   Q e=sq(v)/2-sq(sq(v))/24;
   Q p=q/e, pc=rat(247,100)*q/(sq(v)+rat(247,100)*q);
   chi[j]=beta(point(min(p.b,pc.b)),si).a;assert(chi[j]>=0&&chi[j]<2*U);
  }
 }
 for(int j=0;j<=2*L;j++){
  Q x=kernel(j*lo,Z*L),y=kernel(j*hi,Z*L);
  kl[j]=x.a;ku[j]=y.b;lut[j]=y.a;
 }
 I fac=sq(A/B).a;
 for(int j=0;j<=r;j++){
  Q h=alpha*sq(scale*j)/si;
  a1[j]=h.b;
 }
 enhance(lo,hi,L);
 auto k=[&](int i,int j){
   I refl=(lut[2*(L-i)]+lut[2*(L-j)])/2-ku[2*L-i-j];
   int a=max(0,(i-1)*M/L),b=j==0?0:min(M,(j+1)*M/L+1);
   I extra=a<=b?0:ench[a][b];
   return kl[i-j]+extra+I(W(max(0LL,refl))*fac/U)-(j==0?2:1)*a1[min(i,r)-min(j,r)];
 };
 I era=(sq(scale)*alpha*sig).b; // chord loss on positive gain
 for(int i=0;i<=o;i++)g[i]=b[i]=corr[i]=0;
 const I budget=(rat(15,100)*sq(delta)).b+era;
 if(-d[o]<budget){if(!quiet)printf("budget %.8g, gap %.8g\n",budget*1./U,-d[o]*1./U);return false;}
 if(k(o,0)<0)return false;
 for(int i=o+1;i<=L;i++){
  I best=10000*U;
  for(int j=0;j<i;j++){
   I t=g[j]+k(i,j)+(corr[j]>>1);
   if(t<best)best=t;
  }
  // corr = H - cost - interpolation budget
  I e=ep.b+era;
  if(i<r)e=budget;
  I h=b[i-1]-d[i]-e;
  I inc=(2*(best-g[i-1])+h)*W(U)/(2*U-chi[i])-4;
  
  g[i]=g[i-1]+inc;
  b[i]=b[i-1]+W(inc)*chi[i]/U-1;
  corr[i]=b[i]-d[i]-e;
  if(corr[i]<0||g[i]>best+(corr[i]>>1)){
   if(!quiet)printf("DP failed at %.4f residual %.7f rise %.7f b %.5f d %.5f err %.5f\n",i*1./L,corr[i]*1./U,inc*1./U,b[i]*1./U,d[i]*1./U,e*1./U);
   return false;
  }
 }

 for(int i=L-1;i>o;i--)g[i]=min(g[i],g[i+1]);
 assert(g[o+1]>=0);
 for(int i=o+1;i<=L;i++){
  I e=ep.b+era;
  if(i<r)e=budget;
  b[i]=b[i-1]+W(g[i]-g[i-1])*chi[i]/U;
  corr[i]=b[i]-d[i]-e;
  assert(corr[i]>0);
  assert(g[i]>=g[i-1]);
  for(int j=0;j<i;j++){
   if(g[i]-g[j]>k(i,j)+(corr[i]>>1)+(corr[j]>>1)){
    if(!quiet)printf("backward failure %d,%d\n",i,j);
    return false;
   }
  }
 }
 if(!quiet)printf("PASS z=%.3f..%.3f L=%d gap %.4f\n",lo*.001,hi*.001,L,corr[L]*1./U);
 return true;
}
}
int main(){
 using namespace dplocal;
 init();table();
 int blocks=0;
 for(int z=3730;z<26200;){
  int next=min(z+z/180,26200);
  while(!check(z,next,1024,1000,180,1)){
   if(next==z+1){check(z,next,1024,1000,180,0);fflush(stdout);assert(false);}
   next=(next+z)/2;
  }
  z=next;blocks++;
 }
 printf("Local moment 0.01, range [3.73,26.20], %d boxes\n",blocks);fflush(stdout);
}
