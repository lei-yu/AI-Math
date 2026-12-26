#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <iostream>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <vector>
using namespace std;
using I=long long;
using W=__int128_t;
constexpr I B=100000000, V=31830988, Vp=V+1, TH=155000000;
I rt(I x){assert(x>=0);I y=sqrt((double)x);while(y*y>x)--y;while((y+1)*(y+1)<=x)++y;return y;}
I up(W n,W d){assert(n>=0&&d>0);return (n+d-1)/d;}
I J(I x){
 I y=min(B,rt(x*B));
 W c=W(9)*V*x*x/2;
 if(W(y)*y*y>c){
 I t=cbrt((double)c);while(W(t)*t*t>c)--t;while(W(t+1)*(t+1)*(t+1)<=c)++t;y=t;}
 W a=W(8)*V*x*x*x;
 if(W(y)*y*y*y>a){I t=sqrt(sqrt((double)a));while(W(t)*t*t*t>a)--t;while(W(t+1)*(t+1)*(t+1)*(t+1)<=a)++t;y=t;}
 return y;
}
struct Mesh{
 I n;vector<I> x,j,A,R,Q;
 Mesh(I N):n(N){
  for(I i=0;i<=n;i++) {I z=W(213000000)*i*i*i*i/(W(n)*n*n*n);
   x.push_back(z);j.push_back(max<I>(1,J(z)));}
  R=A=Q=x;
 }
 bool check(I q,I p,I d,I e,int debug=0){
    I t=B-q-d;
    I val=0;
    for(I i=0;i<=n;i++){
      I a=e+up(p*(x[i]+1),B);
      Q[i]=d+q*x[i]/B;
      A[i]=min(B,up(a*B,j[i]));
      R[i]=rt(B*B-A[i]*A[i]);
      if(i)val+=(x[i]-x[i-1])*min(R[i-1],R[i]);
    }
    I D=W(V)*val/(B*B);
    if(D>t)return true;
    if(!D)return false;
    I M=min<I>(212000000,(99000000-e)*B/p);
    if(M<140000000)return false;
    for(I cut:{135,120,150,165,110,180,100,195}){
      I U=d*cut/100,F=up(e*cut,100);
      if(F>50000000 || W(cut)*(up(B*B,2*rt((B-F)*B))-q)>=100*B)continue;
      I a=upper_bound(x.begin(),x.end(),U)-x.begin()-1;
      I b=lower_bound(x.begin(),x.end(),M)-x.begin();
      if(a<1||a>=b||b>n)continue;
      I S=0;bool ok=true;
      for(I i=a;i<b;i++){
        I r=min(R[i],R[i+1]), k=max(A[i],A[i+1]), h=B-x[i]*B/M;
        if(!r || W(TH)*h*(k*k+k*B-B*B)>W(Q[i])*r*r*B){ok=false;break;}
        I z=up(W(h)*k*k,W(Q[i])*r);
        if(z>60*B){ok=false;break;}
        S+=(x[i+1]-x[i])*z;
      }
      if(!ok)continue;
      I G=up(W(Vp)*S,B*B);
      I L=B-up(B*B,M)-max(up(t*G,D),G+up((t-D)*B,TH));
      if(L<=0)continue;
      I E=L*M/(M-U);
      if(E>B)continue;
      I y=up(F*E,B);
      I b0=up((B-rt((B-y)*B))*B-q*y,d);
      I G0=0;
      for(I i=1;i<=n&&x[i-1]<F;i++)G0+=(min(F,x[i])-x[i-1])*(B-min(R[i-1],R[i]));
      I K=up(W(Vp)*G0*t,W(B)*d*D);
      if(debug)cerr<<cut<<" "<<D<<" "<<M<<" "<<L<<" "<<E<<" "<<G<<" "<<K<<" "<<min(L,E-b0)-K<<endl;
      if(min(L,E-b0)>K)return true;
    }
    return false;
 }
};
Mesh m1(180),m2(600),m3(1800),m4(6000),m5(18000);
I counttotal;
void test(I q,I p,I d,I e,int depth=0){
 if(q+d>53500000&&(p<45000000||q+d>54300000)&&(p<47000000||q+d>54700000))return;
 ++counttotal;
 if(m1.check(q,p,d,e))return;
 if(depth>=5&&m2.check(q,p,d,e))return;
 if(depth>=10&&m3.check(q,p,d,e))return;
 if(depth>=15&&m4.check(q,p,d,e))return;
 if(depth>=21&&m5.check(q,p,d,e))return;
 if(depth>=30){cerr<<"fail "<<q<<" "<<p<<" "<<d<<" "<<e<<" "<<counttotal<<endl;
 m5.check(q,p,d,e,1);exit(1);}
 if(p-q>=e-d){I z=(q+p)/2;test(q,z,d,e,depth+1);test(z,p,d,e,depth+1);}
 else {I z=(d+e)/2;test(q,p,d,z,depth+1);test(q,p,z,e,depth+1);}
}
int main(){
 test(33000000,50000000,1500000,20500000);
 cout<<counttotal<<endl;
}
