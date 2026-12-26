#include <algorithm>
#include "threshold.hpp"
#include <array>
// Projection lower bounds on the nonempty upper traces at V=1/pi.
// Compile with g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <iostream>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Run with assertions enabled
#endif
using I=long long;
using W=__int128_t;
constexpr I B=100000000, P=314159265, V=31830988, step=100;
I up(I a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
I root(I x){
    assert(x>=0);I r=std::sqrt(double(x));
    while(r*r>x)--r;
    while((r+1)*(r+1)<=x)++r;
    return r;
}
I J(I x){
    I u=std::min(x,B-x),y=std::min(B,root(P*u));
    W four=W(8)*P*P/B*u*u*u;
    if(W(y)*y*y*y>four) {
        I t=std::sqrt(std::sqrt(double(four)));
        while(W(t)*t*t*t>four)--t;
        while(W(t+1)*(t+1)*(t+1)*(t+1)<=four)++t;
        y=t;
    }
    /* overflow fix */
    W cube=W(9)*P*u*u/2;
    if(W(y)*y*y<=cube)return y;
    I t=std::cbrt(double(cube));
    while(W(t)*t*t>cube)--t;
    while(W(t+1)*(t+1)*(t+1)<=cube)++t;
    return t;
}
std::vector<I> j;
I G(I x,I a){
    I l=B-a;
    if(W(l)*x*x>=W(B-2*a)*B*B)return root(4*l*a);
    I y=root(B*B-x*x)+1;
    return I((B*B-(W(l)*x*x+B-1)/B)/y);
}
I nodes=0;
struct box {
    I q,Q,t,T,m;
    I F(I x) const{
        I z=up((P+1)*x,B)-B;
        return B-t+1+z*(z>0?Q:q)/B;
    }
    bool prove(I n)const{
        I L=m;
        if(t+q>B)return true;if(m && V-root(T*B)>L)return true;
        auto ok=[&](I x){return j[x/step]>F(x);};
        I r=31831000,s=r;
        if(!ok(r))return false;
        for(I a=0;r-a>step;){
            I z=(a+r)/2/step*step;
            if(ok(z))r=z;else a=z;
        }
        for(I b=B;b-s>step;){
            I z=(b+s)/2/step*step;
            if(ok(z))s=z;else b=z;
        }
        assert(r<s&&ok(r)&&ok(s));
        I D=root(T*B)+1-(s-r);
        if(D<0 || (m && r-D>=L))return true;
        I size=(s-r)/step;
        n=std::min(n,size);
        std::vector<I>ratio(n+1),f(n+1),x(n+1),Z(n+1);
        for(I i=0;i<=n;++i){
            x[i]=r+size*i/n*step;
            f[i]=F(x[i]);
            I h=j[x[i]/step];
            assert(f[i]>0 && f[i]<=h);
            ratio[i]=up(f[i]*B,h);
            if(i){
                I h0=j[x[i-1]/step];
                I l=G(ratio[i-1],0),r0=G(ratio[i],0);
                I z=std::min(l,r0)+std::abs(l-r0)*std::min(h,h0)/(2*(std::max(h,h0)+1));
                Z[i]=root(B*B-z*z)+1;
            }
        }
        I diff=m?std::max(I(0),r-L):0;
        for(I b:{0,5000000,10000000,20000000,40000000,80000000,120000000,180000000,2000000,500000,1000000,30000000,15000000,7000000,60000000}){
            auto a=[&](I u,I z){return std::min(B/2,b*u/z);};
            I A=diff*G(B,a(s-r,f[0])),E=A;
            for(I i=1;i<=n;++i){
                I h=Z[i];
                I length=x[i]-x[i-1];
                A+=length*G(h,a(s-x[i],f[i]));
                if(b) E+=length*G(h,a(s+D-x[i],f[i]));
            }
            I l=A/B-T-up(b*(s-V),B);
            if(l<=0)continue;
            if(!b||!D)return true;
            I e=E/B-T-up(b*(s+D-V),B);
            if(e>0)return true;
            I c=2*D*G(B,a(D,F(s+D)))/(3*B),v=l-e;
            if(2*v>=3*c){
                if(e+c>0)return true;
            }else if(W(27)*l*c*c>W(4)*v*v*v)return true;
        }
        return false;
    }
    void run(int depth=0)const{
        ++nodes;
        I n=depth<7?100:depth<12?220:depth<17?500:depth<21?1000:2400;
        if(prove(n))return;
        if(depth>=28||(T-t<=1&&Q-q<=1)){
            std::cerr<<"failed "<<q<<" "<<Q<<" "<<t<<" "<<T<<" "<<m<<" depth "<<depth<<" nodes "<<nodes<<std::endl;
            std::exit(1);
        }
        if(Q-q>=T-t){
            I a=(Q+q)/2;
            box{q,a,t,T,m}.run(depth+1); box{a,Q,t,T,m}.run(depth+1);
        }else{
            I a=(T+t)/2;
            box{q,Q,t,a,m}.run(depth+1); box{q,Q,a,T,m}.run(depth+1);
        }
    }
};

int main(){
 for(I z=0;z<=B;z+=step)j.push_back(J(z));

 box{0,33000000,46500000,99000000,0}.run();std::cout<<"high "<<nodes<<std::endl;
 for(auto [q,Q,l,r,l0] : qrows){
   assert(2*(q<470?457:453)+3*l<1000);
   box{q*K,Q*K,l*K,r*K,0}.run();
   std::cout<<q<<" "<<nodes<<std::endl;
   I a=0;
   for(I t=310;t<=445;t+=5){
    I m=boundR(t,l0);if(!m)break;
    box{q*K,Q*K,a*K,t*K,m}.run();
    a=t;
   }
   std::cout<<"low "<<q<<" "<<nodes<<std::endl;
 }
 box{475*K,480*K,7*K,170*K,0}.run();
 std::cout<<"combined including refined .475--.480 exclusion "<<nodes<<std::endl;
}
