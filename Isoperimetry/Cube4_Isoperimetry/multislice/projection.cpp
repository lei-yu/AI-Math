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
using I=int64_t;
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
    I goal() const{
        // Needed lower bound for r, in order to force the projection to exceed m.
        I c=root(P*m)*B/m,d=up((P+1)*Q,B);
        return std::max(up(4*B*m,3*c),up((B-q-t-2*m/3)*B,c-d));
    }
    bool prove(I n)const{
        I L=m?goal():0;
        if(m && V-root(T*B)>L)return true;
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
        std::vector<I>ratio(n+1),f(n+1),x(n+1);
        for(I i=0;i<=n;++i){
            x[i]=r+size*i/n*step;
            f[i]=F(x[i]);
            I h=j[x[i]/step];
            assert(f[i]>0 && f[i]<=h);
            ratio[i]=up(f[i]*B,h);
        }
        I diff=m?std::max(I(0),r-L):0;
        for(I b:{0,5000000,10000000,20000000,40000000,80000000,120000000,180000000,2000000,500000,1000000,30000000,15000000,7000000,60000000}){
            auto a=[&](I u,I z){return std::min(B/2,b*u/z);};
            I A=diff*G(B,a(s-r,f[0])),E=A;
            for(I i=1;i<=n;++i){
                I h=std::max(ratio[i-1],ratio[i]);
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
        I n=depth<6?120:depth<10?300:depth<15?1000:depth<20?4000:depth<24?12000:60000;
        if(prove(n))return;
        if(depth>=36||(T-t<=1&&Q-q<=1)){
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
int main(int argc,char**argv){
    for(I z=0;z<=B;z+=step)j.push_back(J(z));
    constexpr I rows[][5]={
        {450,464,0,0,10},
        {464,472,17,138,50},
        {472,474,11,166,70},
        {474,476,11,171,70},
        {476,480,9,179,70},
        {480,482,6,196,90},
        {482,485,5,203,90},
        {485,489,4,219,110},
        {489,492,4,231,110},
        {492,500,10,251,0}
    };
    constexpr I K=B/1000;
    for(auto [q,Q,a,b,m]:rows){
        if(argc>1 && q!=std::atoi(argv[1]))continue;
        I T=427;
        if(b){
            assert(q>427+2*a);
            box{q*K,Q*K,a*K,b*K,0}.run();
            T=Q-b;
        }
        std::cout<<"row "<<q<<", exclusion nodes "<<nodes<<std::flush;
        if(m)box{q*K,Q*K,0,T*K,m*K}.run();
        else assert(2*b>Q);
        std::cout<<", cumulative "<<nodes<<std::endl;
    }
}
