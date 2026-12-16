// Quantitative transfer between noise scales. No floating point arithmetic.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using namespace std;
using I=__int128;
using llong=long long;
constexpr int N=32768, M=2000, B=1000000;
constexpr I U=10000000000000000LL, V=100*U;
constexpr I pi0=31415926535897932LL, pi1=pi0+1;
I Q[9*N+1],q[9*N+1],C1[9*N+1],C2[9*N+1],D2[9*N+1],L[5*N+1],L2[5*N+1];
llong tab[3*B+1];
I pdf(int i){
 I t=V,v=t;
 for(int j=1;j<=28;j++){
   t=t*i*i/(I(128)*4*N*N*j);
   v+=j%2?-t:t;
 }
 for(int j=0;j<6;j++) v=v*v/V;
 return v*398942280401432677LL/V;
}
I nlog(I p){ // lower bound on -log(p)
 assert(0<p && p<=U);
 I a=0;
 while(2*p<U){p*=2; a+=6931471805599453LL;}
 I t=(U-p)*U/(U+p),v=t;
 for(int i=0;i<=16;i++){
   a+=2*v/(2*i+1);
   v=(v*t/U)*t/U;
 }
 return a;
}
void init(){
 I t=0,old=pdf(0);
 for(int i=0;i<=9*N;i++){
   I f=pdf(2*i);
   if(i) t+=old+4*pdf(2*i-1)+f;
   old=f;
   I p=U/2-t/(6*N*100);
   q[i]=max(I(0),p-1100);Q[i]=min(U/2,p+1100);
   I d=max(I(0),f/100-100),D=f/100+100;
   C1[i]=max(I(0),d-(i*Q[i])/N-1);
   C2[i]=max(I(0),((I(N)*N+I(i)*i)*q[i]/(N*N)-i*D/N-1)/2);
   D2[i]=max(I(0),((I(N)*N+I(i)*i)*Q[i]/(N*N)-i*d/N+2)/2);
   if(i<=5*N){
     I a=q[i];
     assert(a>0);
     I H=(a*nlog(a)+(U-a)*nlog(U-a))/U;
     I w=(D*D/a+1)*U/(U-a)+1;
     L[i]=max(I(0),187*H/100-w);
     L2[i]=max(I(0),2*H-w);
   }
 }
 tab[0]=(llong)U;
 for(int i=1;i<=3*B;i++) tab[i]=I(tab[i-1])*(B-1)/B;
}
I low(int j){ // lower bound on 2 times the normalized integral on [0,5]
 I d=(pi1*865*M*N/(U*10000*j))+1;
 assert(2*d<10*N);
 I a0=U*j*U/(pi1*M), a1=U*(j+1)*U/(pi0*M)+1;
 I ll=492*a0/100*a0/U; // lower end of k s^2/(2 pi^2)
 I mult=ll*(U-ll+ll*ll/U/2-(ll*ll/U+1)*ll/U/6-1)/U;
 I total=0; int k=0;
 for(int i=1;i<=5*N;i++){
   int l=max(I(i),2*d-i),c=min(I(9*N),2*d+i);
   I v=max(I(0),i-d);
   I add=l>9*N ? 0 : max(I(0),v*v*q[i]/(I(2)*N*N)+(C2[l]+(l-2*d+i)*C1[l]/N-D2[c])/4-1);
   I w=q[i]+mult*add/U;
   // Any k such that Q(k) <= w, or k=i by W >= q(i).
   while(k<i && Q[k]>w)k++;
   assert(k<=i);
   I y=max(I(0),i*a1/N+1-865*U/10000);
   int z=(492*y*y/(100*U)+1)*B/U+1;
   assert(z<=3*B);
   total+=(j<360?L2[k]:L[k])*tab[z]/U;
 }
 return 2*total/N;
}
int main(){
 init();
 I J=0;
 int lo=N*100*pi0/(42*U),hi=N*100*pi1/(42*U)+1;
 for(int i=1;i<=lo/2;i++){
   I a=q[i]+q[hi-i]-2*Q[lo];
   assert(0<a && a<=U/2);
   J+=(a*nlog(a)+(U-a)*nlog(U-a))/U;
 }
 printf("slab %lld\n",(llong)(2*J/N));
 for(int j=120;j<840;j++){
   auto r=low(j);
   printf("%d %lld\n",j,(llong)r);
 }
}
