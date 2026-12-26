// Integer certificate for the section-height table at the missing face.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>
#ifndef GENERATE
#include "height.hpp"
#endif
#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I B=100000000, P=314159265;
constexpr int N=5000,jump=500000,step=B/N;
I up(W a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
I rt(I a){
 assert(a>=0);
 I r=sqrt(double(a));
 while(r*r>a)--r;
 while((r+1)*(r+1)<=a)++r;
 return r;
}
I J(I x){
 I u=min(x,B-x);
 I y=min(B,rt(u*P));
 W c=W(9)*P*u*u/2;
 if(W(y)*y*y>c){y=cbrt(double(c));while(W(y)*y*y>c)--y;while(W(y+1)*(y+1)*(y+1)<=c)++y;}
 W f=W(8)*P*P/B*u*u*u;
 if(W(y)*y*y*y>f){y=sqrt(sqrt(double(f)));while(W(y)*y*y*y>f)--y;while(W(y+1)*(y+1)*(y+1)*(y+1)<=f)++y;}
 return y;
}
I G(I x,I a){
 if(a>=B/2)return B;
 if(W(B-a)*x*x>=W(B-2*a)*B*B)return rt(4*a*(B-a));
 return (B*B-up(W(B-a)*x*x,B))/(rt(B*B-x*x)+1);
}
I profiles[N+1],al[N+1],R[N+1],partial[N+1],tab[32][57];
void subbox(I q0,I q1,I *row){
 // Bound the upper range of u.
 int n=0;
 I mass=0;
 for(int j=1;j<=N;j++){
  I x=j*step;
  if(!profiles[j])break;
  I a=up(W(P+1)*q1*x,B*profiles[j]);
  if(a>=B)break;
  n=j;al[j]=a;R[j]=rt(B*B-a*a);
  assert(R[j]>0);
  mass+=step*R[j];
  partial[j]=partial[j-1]+step*up(a*a,R[j]);
 }
 I s=n*step;
 I S=rt((B-q0)*B)+1;
 for(I a:{0LL,50000LL,150000LL,500000LL,1000000LL,2000000LL,4000000LL,8000000LL,12000000LL,20000000LL,30000000LL}){
  I res=(B-q0)*B+q0*a;
  for(int j=1;j<=n;j++)res-=step*G(al[j],a);
  if(res<0)return;
  if(a)S=min(S,s+up(res,G(B,a)));
 }
 if(S<s)return;
 assert(S<=B);
 I bounds[57]={};
 for(I theta:{1000000LL,2000000LL,3000000LL,4000000LL,5000000LL,6000000LL,8000000LL,10000000LL,12000000LL,15000000LL,20000000LL,25000000LL,30000000LL,40000000LL,50000000LL,60000000LL,80000000LL,100000000LL,125000000LL,150000000LL,200000000LL,250000000LL,300000000LL,400000000LL,600000000LL,800000000LL,1200000000LL}){
  I tail=0;
  for(int j=n;j>=2000;j--){
   I x=j*step;
   if(x<=68000000&&x%jump==0){
    I a=al[j];
    if(W(theta)*(a*a+a*B-B*B)<=W(B)*(B*B-a*a)){
     W num=W(tail+mass-(B-q0)*B)*B+W(theta)*(q0*B-partial[j]);
     if(num>0 && W(tail+mass)*B>=W(theta)*partial[j]){
       I y=I(num*B/(W(theta)*(P+1)*q1*S/10000000+1));
       int k=(x-40000000)/jump;
       bounds[k]=max(bounds[k],y);
     }
    }
   }
   tail+=step*(G(al[j],theta*(S-x)/x)-R[j]);
  }
 }
 for(int k=55;k>=0;k--)bounds[k]=max(bounds[k],bounds[k+1]);
 for(int k=0;k<57;k++)row[k]=min(row[k],bounds[k]);
}
int main(){
 for(int j=0;j<=N;j++)profiles[j]=J(j*step);
 for(int i=0;i<32;i++){
   I q=33000000+jump*i;
   fill_n(tab[i],57,10000000);
   for(I l=q;l<q+jump;l+=25000)subbox(l,l+25000,tab[i]);
 }
#ifdef GENERATE
 puts("#pragma once\n#include <cassert>\ninline int lower_h(int q, int x){\n static const int h[32][57]={");
 for(int i=0;i<32;i++){
  printf("  {");for(I y: tab[i])printf("%lld,",y); puts("},");
 }
 puts(" };\n assert(q>=3300000 && q<=4850000 && q%50000==0 && x>=4000000 && x<=6800000 && x%50000==0);\n return h[(q-3300000)/50000][(x-4000000)/50000];\n}");
#else
 for(int i=0;i<32;i++)for(int j=0;j<57;j++){
   I z=lower_h(3300000+50000*i,4000000+50000*j);
   assert(z>=0 && z<=tab[i][j]);
 }
 puts("Verified lower heights on 32 x 57 cells.");
#endif
}
