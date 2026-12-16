// Integer certificate for the nonexceptional case at volume 1/pi.
// Build with GCC or Clang (C++17 and __int128_t).
// Example: g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all endpoint_trace.cpp -o endpoint_trace
// Run ./endpoint_trace without arguments to perform every check. The counts are cumulative.
// The mesh step for the outer endpoints is 1/100000. Every grid value
// uses scale B, every accepted comparison is an integer inequality.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <cmath>
#include <cassert>
#ifdef NDEBUG
#error "Compile without -DNDEBUG"
#endif
using namespace std;
using Z=int64_t;
using Wide=__int128_t;
constexpr Z B=100000000, pi=314159265;
constexpr Z V=31830988, Vs=31831000;
Z L,U,H,P,T,TL,H0,P0;
Z root(Z x) {
    Z y=(Z)std::sqrt((double)x);
    while(y*y>x)--y;
    while((y+1)*(y+1)<=x)++y;
    return y;
}
Z J(Z x, int dim=3) {
    Z z=min(x,B-x);
    Z a=min(B,root(pi*z));
    if(dim==2) return a;
    Wide c=(Wide)9*pi*z*z/2;
    if((Wide)a*a*a<=c)return a;
    Z b=0;
    while(a-b>1){
        Z m=(a+b)/2;
        if((Wide)m*m*m<=c)b=m;else a=m;
    }
    return b;
}
// multiplier lambda=1-a/B, a/B in [0,1/2]. 
Z G(Z t,Z a) { // t upper bound B*phi/J
    Z l=B-a;
    if(a==0)return t>=B?0:root(B*B-t*t);
    if((Wide)l*t*t >= (Wide)(B-2*a)*B*B) return root(4*l*a);
    Z u=root(B*B-t*t)+1;
    return (B*B-((Wide)l*t*t+B-1)/B)/u;
}
struct box {Z i,j,k,l;};
Z total=0;
struct node {Z x,j;};
vector<node> nodes;
void init(){
    for(int i=0;i<=100000;i++){Z x=i*(B/100000);nodes.push_back({x,J(x)});}
}
Z Jat(Z x){return nodes[x/(B/100000)].j;}
Z ph(Z x,Z q,Z Q,Z t){Z y=((pi+1)*x+B-1)/B-B;return B-t+y*(y>0?Q:q)/B+1;}
// For stages 0,1,2 the box in (q,t) is [q,u] x [t,v].
// r and s are the inner endpoints. sl is an upper bound for
// the total missing length outside the inner interval.
bool check(box c,int type,int n){
    auto [q,u,t,v]=c;
    if(q+t>B)return true;


    if(type==1 && V-root(v*B)>L)return true;

    Z r=0,s=B;
    // use grid of 100,000 for endpoints
    auto pos=[&](Z x){return Jat(x)>ph(x,q,u,t);};
    Z i=0,j=Vs;
    while(j-i>B/100000){Z m=((i+j)/2)/(B/100000)*(B/100000);
        if(pos(m))j=m;else i=m;}
    r=j;
    i=Vs;j=B;
    while(j-i>B/100000){Z m=((i+j)/2)/(B/100000)*(B/100000);
        if(pos(m))i=m;else j=m;}
    s=i;
    if(r>=s)return false;
    assert(pos(Vs));
    assert(r==Vs || pos(r));
    assert(s==Vs || pos(s));
    if(s-r>root(B*v))return true;
    Z sl=root(B*v)+1-(s-r);
    auto ok=[&](Z slack){
        if(slack<0)return true;
        if(type==0)return false;
        if(type==1)return r-slack>=L;
        if(s<U || s+slack>H || ph(s+slack,q,u,t)>(s+slack<=H0?P0:P))return false;
        return true;
    };
    if(ok(sl))return true;
    Z M=(s-r)/(B/100000);
    n=min<Z>(M,n);
    vector<Z> ys(n+1),xs(n+1);
    for(int b=0;b<=n;b++){
       Z x=r+M*b/n*(B/100000);
       Z f=ph(x,q,u,t);
       assert(f>=0 && f<=Jat(x) && Jat(x)>0);
       Z y=f*B/Jat(x)+1;
       xs[b]=x;ys[b]=y;
    }
    for(Z a: {0LL, 1000000LL, 3000000LL, 7000000LL, 200000LL, 10000000LL, 40000LL, 18000000LL, 500000LL, 1500000LL, 5000000LL, 5000LL, 100000LL}){

        Z sum=0;
        for(int b=0;b<n;b++)
            sum+=(xs[b+1]-xs[b])*G(max(ys[b],ys[b+1]),a);
        Z gap=a*B+v*(B-a)-sum;
        if(gap<0)return true;
        if(a==0)continue;
        sl=min(sl,gap/root(4*(B-a)*a)+1);
        if(ok(sl))return true;
    }
    if(type==1 && L<r){
        Z diff=type==1?r-L:0;
        Z top=s+sl-diff;
        if(top<s)return true;
        for(Z b:{2000000LL,4000000LL,8000000LL,12000000LL,20000000LL,30000000LL,50000000LL,80000000LL,130000000LL,180000000LL}){
            Z sum=0;
            for(int k=0;k<n;k++){
                 Z den=ph(xs[k+1],q,u,t);
                 Z a=min(B/2,b*(top-xs[k+1])/den);
                 sum+=(xs[k+1]-xs[k])*G(max(ys[k],ys[k+1]),a);
            }
            if(diff>0){
                Z den=ph(r,q,u,t);
                Z a=min(B/2,b*(top-r)/den);
                sum+=diff*G(B,a);
            }
            if(sum>v*B+b*(top-V))return true;
        }
    }
    return false;
}
void run(box c,int type,int depth=0){
    auto [q,u,t,v]=c;
    ++total;
    int n=100;
    if(depth>9)n=250;
    if(depth>12)n=500;
    if(depth>15)n=1000;
    if(depth>18)n=2500;
    if(depth>21)n=5000;
    if(depth>24)n=20000;
    if(depth>30)n=100000;
    if(check(c,type,n))return;
    if(depth>38){
       cerr<<"Failed: "<<q<<" "<<u<<" "<<t<<" "<<v<<" stage "<<type<<" nodes "<<total<<endl;exit(1);
    }
    if(u-q>=v-t){
        Z m=(q+u)/2;run({q,m,t,v},type,depth+1);run({m,u,t,v},type,depth+1);
    }else{
        Z m=(t+v)/2;run({q,u,t,m},type,depth+1);run({q,u,m,v},type,depth+1);
    }
}
// The planar certificate uses the outer interval [a,y] for the
// chord at the volume and the inner interval [b,x] for the integral.
bool plane(box c,int n){
    auto [a,b,x,y]=c;  // [a,b] (minimum), [x,y] (maximum)
    Z lo=max(U,a),hi=min(H,y);
    if(lo>hi||3*(y-a)<B)return true;
    Z f=J(a,2),g=J(y,2);
    Z z=f<=g?lo:hi;
    Z Lmin=((y-z)*f+(z-a)*g)/(y-a);
    if(3*Lmin*Lmin>2*P*P)return true;
    if(x<=b)return false;
    Z left=J(b,2)+1,right=J(x,2)+1;
    Z d=0,prev=b,old=0;
    for(int i=1;i<=n;i++){
        Z t=b+(x-b)*i/n;
        Z ell=((x-t)*left+(t-b)*right)/(x-b)+1,j=J(t,2);
        Z height=0;
        if(j>ell) {Z r=ell*B/j+1;height=root(B*B-r*r);}
        d+=(t-prev)*min(height,old);
        prev=t;old=height;
    }
    Z Dd=d/B, gap=max<Z>(0,P-3*Dd);return 6*P*(Lmin+Dd-P)+gap*gap>0;
}
void runplane(box c,int depth=0){
    ++total;
    auto [a,b,x,y]=c;
    int n=depth<10?64:depth<16?256:depth<22?1024:4096;
    if(plane(c,n))return;
    if(depth>38){
        cerr<<"Failed plane: "<<a<<" "<<b<<" "<<x<<" "<<y<<endl;exit(1);
    }
    if(b-a>=y-x){
        Z m=(a+b)/2;runplane({a,m,x,y},depth+1);runplane({m,b,x,y},depth+1);
    }else{
        Z m=(x+y)/2;runplane({a,b,x,m},depth+1);runplane({a,b,m,y},depth+1);
    }
}
int main(int argc,char**argv){
 init();
 int test=argc>1?atoi(argv[1]):-1;
 if(test==0||test<0){run({0,33000000,43000000,99000000},0);cout<<"0 "<<total<<endl;}
 for(int j=0;j<5;j++){
   Z moments[6]={25000000,30000000,35000000,39000000,41000000,43000000};
   Z traces[5]={3000000,1600000,800000,500000,200000};
   Z upper[5]={63000000,63000000,63000000,64000000,64000000};
   Z perim[5]={104500000,103400000,103200000,102400000,101800000};
   TL=moments[j];T=moments[j+1];L=traces[j];U=47000000;H=upper[j];P=perim[j];
   Z S0[5]={58500000,60000000,0,0,0},A0[5]={105900000,104700000,0,0,0};
   H0=S0[j];P0=A0[j];
   if(test==1||test<0){run({0,B/2,0,T},1);cout<<"1."<<j<<" "<<total<<endl;}
   if(test==2||test<0){run({0,B/2,TL,T},2);cout<<"2."<<j<<" "<<total<<endl;}
   if(test==3||test<0){
      runplane({L,H,U,B});
      if(H0){H=H0;P=P0;runplane({L,H,U,B});}
      cout<<"3."<<j<<" "<<total<<endl;
   }
 }
}
