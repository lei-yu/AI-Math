#ifdef NDEBUG
#error "Enable assertions"
#endif
#include "gains.hpp"
#include <cstdio>
#include <array>
#include <cstdlib>
using namespace std;
using nested::I;using nested::W;using nested::B;using nested::root;using nested::ceilrat;
constexpr I piup=31415927,half=B/2,cap=6650000;
constexpr I A[]={0,20000,50000,90000,140000,210000,300000,410000,560000,750000,100000,1150000,1400000,1650000,1950000};
constexpr int N=sizeof(A)/sizeof(I);
I J(I x){
  I z=min(x,B-x), a=nested::J(x);
  W c=(W(8)*nested::pi*nested::pi/B)*z*z*z;
  if(W(a)*a*a*a<=c)return a;
  a=sqrt(sqrt(double(c)));
  while(W(a)*a*a*a>c)--a;
  while(W(a+1)*(a+1)*(a+1)*(a+1)<=c)++a;
  return a;
}
#include "../pde/height.hpp"
I G(I t,I a) {
    I l=B-a;
    if(!a)return t>=B?0:root(B*B-t*t);
    if(W(l)*t*t>=W(B-2*a)*B*B)return root(4*l*a);
    I u=root(B*B-t*t)+1;
    return (B*B-I((W(l)*t*t+B-1)/B))/u;
}
constexpr I mesh=250;
I values[B/mesh+1];
I Mmax(I q) {
    if(q>=4500000)return 9800000;
    return B;
}
struct Family{
    I q,Q,H,s0,st,gs,ds,lim;
    I e[N],base[N],all[N];
    int n=0,leaves=0;
    I bad=0,miss=0;
    void setup(){
        H=ceilrat(piup*Q,B);
        I l=half,r=B;
        while(r-l>1){I x=(l+r)/2;if(J(x)*B>H*x)l=x;else r=x;}
        s0=l;
        assert(s0>half && J(s0)*B>H*s0);
        for(int i=0;i<N;i++){
           e[i]=G(B,A[i]);
           base[i]=q*(B-A[i])-B*B;
           all[i]=0;
        }
        for(I x=0;x<s0;x+=st){
            I y=min(x+st,s0);
            I t=ceilrat(H*y,y%mesh?J(y):values[y/mesh]);
            for(int i=0;i<N;i++){
                I u=(y-x)*G(t,A[i]);
                if(x<half||x>=cap)base[i]+=u;
                else all[i]+=u;
            }
        }
        assert(half%st==0&&cap%st==0);
        lim=B;
        for(int i=0;i<N;i++){
            all[i]+=base[i];
            if(all[i]>0)lim=s0;
            else if(e[i])lim=min(lim,s0+(-all[i])/e[i]+1);
        }
    }
    bool batch(I l,I r){
        n++;
        I a[N];
        for(int i=0;i<N;i++)a[i]=base[i]+e[i]*(l-max(s0,min(l,cap)));
        I U=B-r,p=ceilrat(H*r,B);
        I end=min(cap,l);
        for(I x=half;x<end;x+=gs){
            I y=min(x+gs,end);
            I g=nested::gain(U,p,x,Mmax(q),lower_h(q/50000*50000,(y+49999)/50000*50000));
            for(I z=x;z<y;z+=st){
                I w=min(z+st,y);
                I t=ceilrat(H*w,B+min(g,75*(cap-w)/100));
                for(int i=0;i<N;i++)a[i]+=(w-z)*G(t,A[i]);
            }
        }
        I mx=*max_element(a,a+N);
        if(mx>0){leaves++;return true;}
        if(r-l<=ds){bad=l;miss=mx;return false;}
        I m=(l+r)/2;
        return batch(l,m)&&batch(m,r);
    }
    bool check(){
        setup();
        return s0>=lim||batch(s0,lim);
    }
};
struct Stats{
    I boxes=0,ns=0,good=0,failed=0;
    void run(I q,I Q){
        Family f{};
        f.q=q;f.Q=Q;f.gs=2500;f.st=500;f.ds=max<I>(500,2*(Q-q));
        if(Q-q<=500) {f.gs=1000;f.st=250;f.ds=max<I>(250,2*(Q-q));}
        bool ok=f.check();boxes++;ns+=f.n;
        if(ok){good+=f.leaves;return;}
        if(Q-q<=250){
            printf("FAIL q=[%lld,%lld] s0=%lld bad=%lld miss=%lld\n",q,Q,f.s0,f.bad,f.miss);fflush(stdout);
            failed++;
            return;
        }
        I m=(q+Q)/2;run(q,m);run(m,Q);
    }
};
int main(){
    nested::init();
    for(I x=0;x<=B;x+=mesh)values[x/mesh]=J(x);
    I lo=3300000,hi=4750000;
    I jump=2500;
    I boxes=0,ns=0,good=0,failed=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:boxes,ns,good,failed)
    for(I q=lo;q<hi;q+=jump){
        Stats s;s.run(q,min(q+jump,hi));
        boxes+=s.boxes;ns+=s.ns;good+=s.good;failed+=s.failed;
    }
    printf("q-boxes %lld, s-boxes %lld, accepted s-leaves %lld, failures %lld\n",boxes,ns,good,failed);
    return failed?1:0;
}
