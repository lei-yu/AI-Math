// Exact integer certificate for the lower part of the four-ball cylinder branch.
// Compile with GCC or Clang and -std=c++17 -O3.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using I=long long;using W=__int128;
constexpr I S=10000000, PI=31416000;
I up(W a,W b){assert(a>=0&&b>0);return I((a+b-1)/b);}
W sq(W x){return x*x;} W cb(W x){return x*x*x;} W fourth(W x){return sq(sq(x));}
I rt(W x){
 assert(x>=0);
 I k=sqrt((double)x);
 while(sq(k)>x)--k;
 while(sq(k+1)<=x)++k;
 return k;
}
I root3(W x){
 assert(x>=0);
 I k=cbrt((double)x);
 while(cb(k)>x)--k;
 while(cb(k+1)<=x)++k;
 return k;
}
I root4(W x){
 assert(x>=0);
 I k=sqrt(sqrt((double)x));
 while(fourth(k)>x)--k;
 while(fourth(k+1)<=x)++k;
 return k;
}
I R(I alpha){return alpha>=S?0:rt(sq(S)-sq(alpha));}
struct Interval{
 I x,X,q,Q,t,T;  // bounds on moment, exponent and scaled volume
 I dl()const{return S-X-Q;}
 I dh()const{return S-x-q;}
};
I angle(const Interval& b,I i,I N,I &ratio){
 W n=fourth(N),z=fourth(i);
 ratio=max({S,1+root3(W(16)*PI*b.T*S*i/(9*N)),1+rt(W(8)*PI*b.T*b.T*i*i/(S*N*N))});
 // Q_b(z)*ratio/y^3
 W numer=(S-b.x)*n+(z-n)*(z<n?b.q:b.Q);
 return up(numer*ratio,W(S)*N*cb(i));
}
I Dlower(const Interval& b,I N){
 I prev=0;
 W ans=0;
 for(I i=1;i<=4*N/3;i++){
  I ratio;
  I cur=R(angle(b,i,N,ratio));
  if(prev && cur){
   W L=10*cb(i)-20*i*i+15*i-4;
   W H=10*cb(i)-10*i*i+5*i-1;
   ans+=L*prev+H*cur;
  }
  prev=cur;
 }
 return I(ans*b.t/(5*fourth(N)*S));
}
I Tupper(const Interval& b,I N){
 // left sum on z in [0,3/2]
 I c=1+root4(W(b.dh())*S*S*S);
 I acc=3*N*S/2;
 for(I i=1;i<3*N/2;i++){
  // For i/N<1/100 use the trivial upper bound one.
  if(i*100<N)continue;
  I w;
  // Upper bound on 10^28 (N/i)^3 by repeated ceiling divisions.
  W y=fourth(S);
  for(int j=0;j<3;j++) y=(y*N+i-1)/i;
  w=1+root4(y);
  I alpha=up(W(c)*w*(S*N+b.Q*i),W(N)*S*S);
  acc-=R(alpha);
 }
 return up(W(b.T)*acc,N*S);
}
I Gupper(const Interval& b,I N,I M,I theta){
 W sum=0,n=fourth(N);I prev=S;
 for(I i=1;i<=4*N/3;i++){
  W lo=fourth(i-1),hi=fourth(i);
  if(S*lo>=M*n)break;
  I ratio;
  I next=angle(b,i,N,ratio);
  I a=max(prev,next);prev=next;
  if(2*S*hi<3*b.dl()*n)continue;
  if(i<=N)a=min(a,up(W(i)*(2*S+3*b.Q),3*N));
  if(a>=S)return -1;
  I h=S-I(sq(S)*lo/(M*n));
  I Qlo=b.dl()+I(b.q*lo/n);
  if(W(theta)*h*(sq(a)+S*a-sq(S))>W(S)*Qlo*(sq(S)-sq(a)))return -1;
  sum+=up(W(h)*ratio*a,S*R(a));
 }
 return up(4*b.T*sum,N*S);
}
I visits=0,bycost=0,byheight=0,maxcost=0,maxheight=0,largest=-1;
bool exclude(const Interval& b,I N,bool cut){
 I D=Dlower(b,N);
 if(D>b.X){++bycost;maxcost=max(maxcost,N);return true;}
 if(!cut || b.x<1750000||b.q<7300000|| b.dh()>700000)return false;
 I M=22500000,theta=1100000;
 I G=Gupper(b,N,M,theta);
 if(G<0)return false;
 I T=Tupper(b,N);
 I num=2*S-I(W(3)*b.dl()*S/M);
 I den=2*S-3*(8100000-b.q);
 I total=up(sq(S),M)+G+up(W(b.X-D)*S,theta)+max(T,up(W(T)*num,den));
 if(total<S-1000){++byheight;maxheight=max(maxheight,N);largest=max(largest,total);return true;}
 return false;
}
void solve(Interval b){
 ++visits;
 I dx=b.X-b.x,dq=b.Q-b.q,dt=b.T-b.t;
 bool cut=dx+dq+dt<5000;
 if(exclude(b,b.x<10000?600:180,cut))return;
 if(dx+dq+dt<5000 && exclude(b,600,true))return;
 if(dx+dq+dt<1300 && exclude(b,1800,true))return;
 Interval l=b,r=b;
 if(dx>1 && 2*dx>=dq && dx>=2*dt)l.X=r.x=(b.X+b.x)/2;
 else if(dq>1 && dq>=4*dt)l.Q=r.q=(b.Q+b.q)/2;
 else if(dt>1)l.T=r.t=(b.T+b.t)/2;
 else if(dx>1)l.X=r.x=(b.X+b.x)/2;
 else if(dq>1)l.Q=r.q=(b.Q+b.q)/2;
 else{
  cerr<<"FAIL "<<b.x<<" "<<b.X<<" "<<b.q<<" "<<b.Q<<" "<<b.t<<" "<<b.T<<" D "<<Dlower(b,1800)<<" G "<<Gupper(b,1800,22500000,1100000)<<" T "<<Tupper(b,1800)<<endl;
  exit(1);
 }
 solve(l);solve(r);
}
void logline(){
 cout<<"visits "<<visits<<", mass "<<bycost<<" (N<="<<maxcost<<"), cut "<<byheight<<" (N<="<<maxheight<<"), largest sum "<<largest<<"/"<<S<<endl;
}
int main(){
 solve({1250000,2500000,7500000,7500000,1536000,1700000});
 logline();
}
