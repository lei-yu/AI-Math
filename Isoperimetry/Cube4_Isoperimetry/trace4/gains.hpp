// Nested section estimate. All fixed point inputs and outputs use 10^7.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cassert>
#include <vector>
namespace nested {
using I=int64_t;
using W=__int128_t;
constexpr I B=10000000, pi=31415926, width=500, n=192;
I root(I i){
    I a=std::sqrt((double)i);
    while(a*a>i)--a;
    while((a+1)*(a+1)<=i)++a;
    return a;
}
I J(I x){return std::min(B,root(pi*std::min(x,B-x)));}
I ceilrat(I a,I b){assert(a>=0 && b>0);return (a+b-1)/b;}
I val(I x,I j,I slope,I shift){
    I numer=ceilrat(slope*x,B)-shift;
    if(numer<=0)return B;
    if(numer>=j)return 0;
    I r=ceilrat(numer*B,j);
    return root(B*B-r*r);
}
// Lower sum over an interval of sqrt(1-(a/J)^2) with affine a.
// At a zero endpoint with a=0 use the limiting value 1.
// Ignore the adjacent cell there, unless the integrand is decreasing
// from that endpoint, in which case the far value is a lower bound.
I integral(I a,I b,I slope,I shift){
    if(a>=b)return 0;
    I j=J(a),t=val(a,j,slope,shift),l=a, sum=0;
    for(I i=1;i<=n;i++){
        I x=2*i<n?a+2*(b-a)*i*i/(n*n):b-2*(b-a)*(n-i)*(n-i)/(n*n);
        I h=J(x), r=val(x,h,slope,shift);
        I lower=std::min(t,r);
        if(j&&h)lower+=std::abs(t-r)*std::min(j,h)/(2*(std::max(j,h)+1));
        sum+=(x-l)*lower;
        t=r;l=x;j=h;
    }
    return sum/B;
}
struct line{I slope, offset;};
struct option{
    I b,theta;
    std::vector<line> hull;
    void add(line L){
        while(!hull.empty()&&L.slope==hull.back().slope){
            if(L.offset>=hull.back().offset)return;
            hull.pop_back();
        }
        if(!hull.empty()) assert(L.slope<hull.back().slope);
        while(hull.size()>1){
            auto a=hull[hull.size()-2],c=hull.back();
            if(W(c.offset-a.offset)*(c.slope-L.slope)<W(L.offset-c.offset)*(a.slope-c.slope))break;
            hull.pop_back();
        }
        hull.push_back(L);
    }
    I cost(I U)const{
        auto f=[&](int j){return hull[j].slope*U+hull[j].offset;};
        int l=0,r=int(hull.size())-1;
        while(l<r){int m=(l+r)/2;if(f(m)<f(m+1))r=m;else l=m+1;}
        return f(l);
    }
};
struct group{
    I lo,hi;
    std::vector<option> opts;
    void make(){
        for(I b=0;b<=14*B/10;b+=B/10){
            if(b*(B-lo)>B*J(lo)) continue;
            for(I theta:{B/4,B/2,3*B/4,B,3*B/2,2*B,5*B/2}){
                option o{b,theta,{}};
                for(I l=lo;l<hi;l+=width){
                    I h=std::min(l+width,hi);
                    // k h + max(0,(b+k) h - b)/theta <= J(h).
                    I k=I(W(theta*J(h)+b*(B-h))*B/((B+theta)*h));
                    k=std::min(k,J(h)*B/h);
                    I R=k+b?b*B/(k+b):0;
                    if(R>=B || R>h || k*R>J(R)*B || b*(B-R-1)>J(R+1)*B){
                        o.hull.clear();break;
                    }
                    I iy=integral(0,R,k,0);
                    I ia=iy+integral(0,B-R-1,b,0);
                    I id=integral(0,std::min(R,l),k,0);
                    if(l>R+1) id+=integral(R+1,l,k+ceilrat((k+b)*B,theta),b*B/theta);
                    I slope=(B+theta)*k/B+b;
                    o.add({slope,ia*B+theta*id});
                }
                if(!o.hull.empty())opts.push_back(std::move(o));
            }
        }
    }
};
std::vector<group> groups;
void init(){
    if(!groups.empty())return;
    for(I l=2*B/10;l<B;){
        I h=(l<4*B/10?l+B/10:l<5*B/10?l+B/20:l<8*B/10?l+B/50:l+B/100);
        groups.push_back({l,h,{}});
        groups.back().make();
        l=h;
    }
}
// Inputs U,x lower bounds, p upper bound, Mmax upper bound.
// Caller takes min with .04 and .97(.675-x_upper).
I gain(I U,I p,I x,I Mmax=B){
    if(Mmax<=B/5||U<B/5||x<B/2||x>675*B/1000)return 0;
    assert(!groups.empty());
    // Cache the last triple. For each group and fixed b retain only the
    // best intercept among theta choices. No rounding is needed here.
    static thread_local I oldU=-1, oldP=-1, oldM=-1;
    static thread_local std::vector<std::vector<line>> rows;
    if(U!=oldU || p!=oldP || Mmax!=oldM){
        rows.clear();oldU=U;oldP=p;oldM=Mmax;
        for(const auto &gr:groups){
            if(gr.lo>=Mmax || gr.hi<U)continue;
            std::vector<line> row;
            for(const auto &op:gr.opts){
                I intercept=op.cost(U)-op.b*B-op.theta*p-B*B;
                if(!row.empty()&&row.back().slope==op.b)
                    row.back().offset=std::max(row.back().offset,intercept);
                else row.push_back({op.b,intercept});
            }
            rows.push_back(std::move(row));
        }
    }
    I f=4*B/100, bound=B*f+11*f*f;
    for(const auto &row:rows){
        I best=0;
        for(const auto &a:row)best=std::max(best,a.slope*x+a.offset);
        bound=std::min(bound,best);
        if(!bound)return 0;
    }
    I g=0,r=f+1;
    while(g+1<r){
        I m=(g+r)/2;
        if(B*m+(m<=300000?7:m<=350000?8:9)*m*m<=bound)g=m;else r=m;
    }
    return g;
}
}
