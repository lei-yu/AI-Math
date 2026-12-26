#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <cstdint>
#ifdef NDEBUG
#error "Use assertions"
#endif
using namespace std;
using I=long long;using W=__int128_t;
constexpr I S=10000000; // scale
constexpr I C[]={0,0,31415926,141371669,789568352};
W sq(W x){return x*x;}W cb(W x){return x*x*x;}W pw(W x,I k){W r=1;while(k-->0)r*=x;return r;}
I rt(W x,I n){
    assert(x>=0);
    I m=n==2?sqrt(double(x)):n==3?cbrt(double(x)):sqrt(sqrt(double(x)));
    while(pw(m,n)>x)--m;
    while(pw(m+1,n)<=x)++m;
    return m;
}
I k,lambda,nodes;
struct Box{
 I t,T,x,X,q,Q;
 I coeff(I i){
    I h=i<k?T:t;
    if(i==k)return S;
    // floor S^i C_i/C_k * (h/S)^(i-k)
    W numerator=pw(S,k)*C[i],den=C[k]+1;
    if(i>=k)numerator*=pw(h,i-k);else den*=pw(h,k-i);
    return rt(numerator/den,i);
 }
 bool check(I N){
    I a=coeff(2),b=coeff(3),c=coeff(4);
    I maxp=I(pw(S,k+1)/((C[k]+1)*pw(T,k-1))); // floor S/A
    W n=pw(N,4),sum=0;
    I prev=0,hi=min(Q,S-x);
    for(I i=1;i<= (k==2?5*N/4:4*N/3);++i){
       W z=pw(i,4);
       I u=min({c,rt(cb(b)*N/i,3),a*N/i});
       W den=min(n*maxp,cb(i)*N*u);
       W num=((S-x)*n+(z-n)*(z<=n?q:hi))*lambda;
       I al=I((num+den-1)/den);
       I cur=al>=S?0:rt(sq(S)-sq(al),2);
       if(cur&&prev){
          W l=10*cb(i)-20*sq(i)+15*i-4,r=10*cb(i)-10*sq(i)+5*i-1;
          sum+=l*prev+r*cur;
       }
       prev=cur;
    }
    return sum*t>5*n*lambda*X;
 }
 bool run(int depth=0){
   ++nodes;
   if(q+x>S)return true;
   I N=depth<=7?72:depth<=13?156:depth<=17?408:depth<=21?900:1800;
   if(x<4000&&lambda==S)N=max(I(900),N);
   if(check(N))return true;
   if(depth>39 || (T-t<=1&&Q-q<=1&&X-x<=1)){
      cerr<<"failed "<<t<<" "<<T<<" "<<x<<" "<<X<<" "<<q<<" "<<Q<<" "<<nodes<<endl;
      return false;
   }
   if(T-t>1 && (T-t)*2>=X-x && (T-t)*5>=Q-q){
      I u=(t+T)/2;
      return Box{t,u,x,X,q,Q}.run(depth+1)&&Box{u,T,x,X,q,Q}.run(depth+1);
   }
   if(Q-q>1 && ((Q-q)>=2*(X-x)||X-x<=1)){
      I u=(q+Q)/2;
      return Box{t,T,x,X,q,u}.run(depth+1)&&Box{t,T,x,X,u,Q}.run(depth+1);
   }
   if(X-x>1){
      I u=(x+X)/2;
      return Box{t,T,x,u,q,Q}.run(depth+1)&&Box{t,T,u,X,q,Q}.run(depth+1);
   }
   I u=(t+T)/2;
   return Box{t,u,x,X,q,Q}.run(depth+1)&&Box{u,T,x,X,q,Q}.run(depth+1);
 }
};
void check(I branch,I ratio,I l,I h,I x,I y,I q,I Q){
 k=branch;lambda=ratio;nodes=0;
 if(!Box{l,h,x,y,q,Q}.run())exit(1);
 cout<<"PASS k="<<k<<" cap="<<lambda<<" tau "<<l<<" "<<h<<" moment "<<x<<" "<<y<<" q "<<q<<" "<<Q<<" nodes "<<nodes<<endl;
}
int main(){
 check(4,9930000,1700000,1790494,0,2000000,7500000,7500000);
 check(4,9930000,1790493,1790494,0,2000000,0,8000000);
}
