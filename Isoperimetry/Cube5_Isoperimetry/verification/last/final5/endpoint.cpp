#ifdef NDEBUG
#error "Enable assertions"
#endif
#include "faces.hpp"
#include "threshold.hpp"
constexpr Z V=31830988, Vhi=V+1;
Z totals=0,hit=0,boost=0;
struct Box{
 Z q,Q,t,T,minface;
 Z F(Z x)const{
   Z h=up((P+1)*x,B)-B;
   return B-t+1+h*(h<0?q:Q)/B;
 }
 Z L()const{
   for(auto [l,u,a,b,m]:qrows)if(q>=l*K&&Q<=u*K){
    Z m0=up(B-t-b*K,K);
    return boundR(max<Z>(310,up(m0,5)*5),m);
   }
   return 0;
 }
 bool prove(int depth,bool debug=false)const{
   if(q+t>B)return true;
   if(t>=465*K||(t>=457*K&&q>=450*K)||(t>=453*K&&q>=470*K))return true;
   // minface=0 implies smallest r<=.05. Else use largest t and r>=.05 for all.
   Z w=rt(T*B)+1;
   if(!minface&&T<B/5&&V-w>50*K)return true;
   auto pos=[&](Z x){return low(x)>F(x);};
   Z r=31831000,s=r;
   if(!pos(r))return false;
   for(Z a=0;r-a>step;){
    Z m=(a+r)/2/step*step;
    if(pos(m))r=m;else a=m;
   }
   for(Z b=B;b-s>step;){
    Z m=(b+s)/2/step*step;
    if(pos(m))s=m;else b=m;
   }
   if(r>=s)return false;
   assert(pos(r)&&pos(s));
   if(minface&&r<minface)return true;
   Z e=w-(s-r);
   Z need=minface?0:max<Z>(0,r-50*K);
   if(e<need)return true;
   Z n=min<Z>((s-r)/step,depth<7?72:depth<12?110:depth<16?160:depth<20?240:depth<24?360:depth<28?600:depth<31?950:depth<34?1500:3500);
   vector<Z> x(n+1),z(n+1),f(n+1),a(n+1),p(n+1),Y(n+1);
   for(Z i=0;i<=n;i++){
     Z m=r+(s-r)/step*i/n*step;
     x[i]=m;f[i]=F(m);z[i]=up(f[i]*B,low(m));
     assert(f[i]>0);Y[i]=G(z[i],0);
   }
   for(int i=1;i<=n;i++){
        Z l=low(x[i-1]),h=low(x[i]),u=min(Y[i-1],Y[i])+abs(Y[i]-Y[i-1])*min(l,h)/(2*(max(l,h)+1));
        a[i]=rt(B*B-u*u)+1;
    }
   auto slack=[&](Z k,Z fl,Z S){
     Z d=0;
     for(int i=1;i<=n;i++){
       Z u=a[i];
       if(fl&&x[i-1]>=420*K&&x[i]<=610*K){
          Z t0=p[i];
          if(t0<B){
             Z l=max<Z>(0,fl*B-t0*S)/(B-t0);
             Z J0=min(cap(x[i-1],x[i]),require(x[i],l));
             if(J0>B)u=min(u,up(f[i]*B,J0));
          }
       }
       d+=(x[i]-x[i-1])*G(u,k);
     }
     Z loss=T*B+k*(B-T)-d;
     if(loss<0)return Z(-1);
     // This is an upper bound on a real endpoint displacement.
     return k?up(loss,G(B,k)):e;
   };
   for(Z k:{0LL,1*K,5*K,20*K,40*K,80*K,10*K,150*K,2*K,15*K,30*K,60*K,100*K,250*K}){
       e=min(e,slack(k,0,0));
       if(e<need)return true;
   }
   Z self=minface;for(auto [l,u,a0,b,m]:qrows)if(q>=l*K&&Q<=u*K)self=max(self,boundR(max<Z>(310,up(T,5*K)*5),m));Z lo=need,hi=min(e,r-self);
   if(hi<lo)return true;
   auto done=[&](Z low0,Z high0,Z E){
      if(E<low0)return true;
      Z bottom=s+E-low0,price=F(bottom);
      Z other=max(L(),minface?minface:max<Z>(0,r-min(high0,E)));
      if(s<400*K||bottom>660*K)return false;
      return price<min(cap(s,bottom),require(bottom,other));
   };
   if(done(lo,hi,e))return true;
   if(depth<4)return false;
   if(debug)cerr<<"r s e need rmin "<<r<<" "<<s<<" "<<e<<" "<<need<<" "<<L()<<endl;
   for(int i=1;i<=n;i++)p[i]=B;
   bool times=false;
   auto timeTest=[&](){
     times=true;
     for(Z k:{50*K,100*K,200*K,350*K,500*K,800*K,1500*K,3000*K}){
       Z W0=0;
       for(int i=1;i<=n;i++) W0+=(x[i]-x[i-1])*G(a[i],0);
       for(int i=1;i<=n;i++){
          Z u=a[i];
          Z m=min(k*x[i-1]/f[i-1],k*x[i]/f[i]);
          if(x[i-1]>=420*K&&x[i]<=610*K){
             Z gap=T*B+k*Vhi-W0;
             if(gap<0)return false;
             p[i]=min(p[i],up(up(gap,k)*B,x[i-1]));
          }
          W0+=(x[i]-x[i-1])*(G(u,m)-G(u,0));
       }
     }
     return true;
   };
   int parts=depth<10?3:depth<17?7:depth<21?13:depth<26?24:depth<31?48:128;
   if(minface)parts=1;
   for(int h=0;h<parts;h++){
      Z l=lo+(hi-lo)*h/parts,H=lo+(hi-lo)*(h+1)/parts;
      Z E=e;
      if(done(l,H,E))continue;
      if(!times&&!timeTest())return true;
      Z last=2*B;
      for(int rep=0;rep<6;rep++){
         Z bottom=s+E-l,price=F(bottom);
         if(s<400*K||bottom>660*K)break;
         Z other=max(L(),minface?minface:max<Z>(0,r-min(H,E)));
         Z lim=smallL(bottom,price);
         if(lim>=last)break;
         last=lim;
         for(Z k:{0LL,5*K,20*K,40*K,10*K,2*K,15*K,30*K,60*K}){
            E=min(E,slack(k,other,lim));
            if(done(l,H,E))break;
         }
         if(done(l,H,E))break;
      }
      if(!done(l,H,E)){
        if(debug)cerr<<"failed parts "<<h<<" "<<parts<<" "<<l<<" "<<H<<" E "<<E<<" upper s "<<s+E-l<<" price "<<F(s+E-l)<<" lim "<<last<<endl;
        return false;
      }
   }
   if(times)++boost;
   return true;
 }
 bool run(int depth=0)const{
   totals++;
   if(prove(depth))return true;
   if(depth>22){
     cerr<<"failed "<<q<<" "<<Q<<" "<<t<<" "<<T<<" minface "<<minface<<" "<<totals<<endl;
     prove(depth,true);return false;
   }
   if(Q-q>=T-t){Z m=(Q+q)/2;return Box{q,m,t,T,minface}.run(depth+1)&&Box{m,Q,t,T,minface}.run(depth+1);}
   Z m=(T+t)/2;return Box{q,Q,t,m,minface}.run(depth+1)&&Box{q,Q,m,T,minface}.run(depth+1);
 }
};

int main(){
 init(true);
 // For counterexamples every axis has t below the large-moment threshold.
 // Case 1. min_i r_i >= .05. Use an axis with largest t.
 // Case 2. min_i r_i <= .05. Use an axis attaining this minimum.
 if(!Box{0,500*K,200*K,465*K,50*K}.run())return 1;
 cout<<"Case 1 "<<totals<<" "<<boost<<endl;
 if(!Box{0,500*K,0,200*K,0}.run())return 1;
 cout<<"Case 2 small moments "<<totals<<" "<<boost<<endl;
 for(auto row: {array<Z,3>{0,410,465},{410,450,465},{450,456,457}}){
    auto [a,b,h]=row;
    if(!Box{a*K,b*K,200*K,h*K,0}.run())return 1;
    cout<<"Case 2 "<<a<<" "<<totals<<" "<<boost<<endl;
 }
 for(auto [l,u,a,b,m]:qrows){
    if(!Box{l*K,u*K,200*K,(l<470?457:453)*K,0}.run())return 1;
    cout<<"Case 2 "<<l<<" "<<totals<<" "<<boost<<endl;
 }
}
