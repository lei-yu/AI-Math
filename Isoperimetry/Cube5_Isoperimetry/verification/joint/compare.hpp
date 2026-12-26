#pragma once
#include "low_setup.hpp"
#include "coupling.hpp"
#include <memory>
struct TiltStats{
 I nodes=0,loss=Q,maxdepth=0,leaves=0,cells=0,tries=0,jets=0;
 I count[32]={};
 void combine(const TiltStats &s){
  nodes+=s.nodes;leaves+=s.leaves;loss=min(loss,s.loss);maxdepth=max(maxdepth,s.maxdepth);
  cells+=s.cells;tries+=s.tries;jets+=s.jets;
  for(int k=0;k<32;k++)count[k]+=s.count[k];
 }
};
// Piecewise chord lower bound on the maximal right side of the tilted
// linear inequalities. The same branch is used on a whole elementary segment.

inline I smallF(const Box &b,I x){
 auto low=[&](I q){return (2*ALO*(Q-q-b.t)+9*q*x)/(2*Q);};
 return min(low(b.q),low(b.r));
}
struct SliceY{
 I l,m,f,g;
 struct End{
  I mu,u,v;
 };
 vector<End> ends;
 void set(I x,I y,const TiltSet &T,const Box &b,I offset){
  l=x;m=y;f=b.upperX(l);g=b.upperX(m);
  I p=-100*Q,r=p;I f0=smallF(b,x),g0=smallF(b,y);
  for(auto &s:T.cuts){
   I w=offset-s.sig;
   I u=s.y[x/ST]+lo(w*(w<0?f:f0),Q),v=s.y[y/ST]+lo(w*(w<0?g:g0),Q);
   if(u>p||v>r){
    ends.push_back({s.mu,u,v});p=max(p,u);r=max(r,v);
   }
  }
  assert(ends.size()>0);
 }
 I height(I x,I u)const{
  assert(l<=x&&x<=m);
  I high=-100*Q;
  for(auto e:ends){
   if(e.mu>u)break;
   high=max(high,lo(e.u*(m-x)+e.v*(x-l),m-l));
  }
  return high;
 }
};
inline I Glo(I A,I e,I f){
 assert(A>=0&&A<=4*Q&&e>=0&&f>0);
 if(B(e)*2*Q>=B(A)*f)return A;
 I x=e*Q/f;
 return 2*root(x*(A-x));
}
struct YDepth{
 const TiltSet &db;
 const Box& b;
 I low,high,price;
 vector<SliceY> cells;
 YDepth(const TiltSet &t,const Box&b0,I l,I m,I pi,I offset):db(t),b(b0),low(l/ST),high(m/ST),price(pi){
  assert(high<MT0-1);
  cells.resize(high-low+1);
  for(int i=low;i<=high;i++)cells[i-low].set(i*ST,(i+1)*ST,t,b,offset);
 }
 const SliceY &get(I x)const{return cells[x/ST-low];}
};
struct TiltSearch{
 Box b;
 const LowBook& tables;
 TiltStats&st;
 I offset;
 I maxdep=18,eps=15000;
 I width,low,hi;
 struct Choice{int k; I tau,extra;};
 Choice cached{-1,0,0};
 vector<unique_ptr<YDepth>> data;
 I witness[11]{};
 I highest=-100*Q;
 vector<vector<I>> Delta;
 Choice mem[32]{};
 int nseq=0;
 Choice seq[32];
 I hot=-1;
 vector<Coupling::Tail> pairs;
 YDepth& look(int k){
  if(!data[k]){
   st.jets++;
   const auto&t=tables.book[k];
   I pi=100*Q;
   assert(pairs.empty()!=b.legs.empty());
   if(!pairs.empty()){
    auto [w,v]=tables.jprice[k];pi=Coupling::minCost(pairs,t.a,t.b,w,v);
    if(Delta.empty())Delta.resize(tables.book.size());
    for(const auto &x:pairs)Delta[k].push_back(Coupling::minCost({x},t.a,t.b,w,v)-pi);
   }
   for(auto &y:b.legs){
    auto [w,v]=tables.jprice[k];I p=lo(t.a*y.V-t.b*y.T+w*y.W-v*y.U,Q);
    pi=min(pi,p);
   }
   assert(pi<INF);
   data[k]=make_unique<YDepth>(t,b,low,hi,pi,offset);
  }
  return *data[k];
 }
 struct Elem{I x,y,base,rise,f,g; const SliceY* s;};
 I check(int k,I tau,I extra,I l,I L,I m,I M){
  auto &e=look(k);st.tries++;
  const I a=e.get(l).height(l,tau)-max(I(0),-extra),d=e.get(M).height(M,tau)-max(I(0),extra);
  if(min(a,d)<=-50*Q)return -100*Q;
  I span=M-l;if(span<=0)return -100*Q;
  auto base=[&](I x,bool high=true){
   I t=a*(M-x)+d*(x-l);
   return high?up(t,span):lo(t,span);
  };
  I bar=min(base(VLO,false),base(VHI,false));
  // Every segment of the clipped polygonal domain has a majorant at both ends.
  I drop=0;
  for(I x=l;x<M;){
   const auto &r=e.get(x);
   I y=min(M,r.m);
   I ax=base(r.l),ay=base(r.m);
   I last=100*Q;
   for(auto &t:r.ends){
    if(t.mu>tau)break;
    I c=ax-t.u,d=ay-t.v;
    if(x!=r.l||y!=r.m){
     I f=mixup(c,d,x-r.l,ST),g=mixup(c,d,y-r.l,ST);c=f;d=g;
    }
    last=min(last,max(c,d));
    if(last<=drop)break;
   }
   drop=max(drop,last);x=y;
  }
  if(drop>5*Q)return -100*Q;
  I ext=offset*Q+(tau-offset)*(tau>=offset?b.t:b.z)-e.db.rho*(Q-b.r);
  I rhs=up(B(ext)*(ext>=0?AUP:69300000),Q*Q);
  I net=rhs-bar+drop;I diff=e.price-(net>=0?net:up(987*net,1000));
  if(diff>15)return diff;
  I sum=0;
  st.cells+=max(I(0),m-L)/ST;
  for(I x=L;x<m;){
   const auto &r=e.get(x);I y=min(m,r.m);
   I x0=base(r.l)-drop,x1=base(r.m)-drop;
   I gain=0;
   for(auto &t:r.ends){
    I A=tau-t.mu;if(A<0||A<=gain)break;
    I u=t.u-x0,v=t.v-x1;
    if(min(u,v)<0)continue;

    I D=Glo(A,u,r.f),E=Glo(A,v,r.g);
    if(max(D,E)<=gain)continue;
    if(x==r.l&&y==r.m)gain=max(gain,meanLower(D,E,r.f,r.g));
    else gain=max(gain,min(D,E));
   }
   // If L or m truncates the segment, the original comparison still gives zero.
   sum+=(y-x)*gain;x=y;
  }
  return diff+sum/Q;
 }
 bool prove(I l,I L,I m,I M,int dep=0){
  if(m-L>width)return true;
  assert(0<=l&&l<=L&&L<=VHI&&m>=VLO&&m<=M&&M<MT0*ST);
  st.nodes++;st.maxdepth=max(st.maxdepth,I(dep));
  bool tiny=dep>=maxdep||max(L-l,M-m)<=eps;
  I best=-100*Q;
  I gaps[32];fill(gaps,gaps+32,-100*Q);
  int active[32],seen=0;
  auto joint=[&]{
   int len=pairs.size();
   if(seen<=1||len<1)return false;
   for(int iter=-1;iter<len;iter++){
    int i=(iter==-1?(hot>=0?int(hot):len-1):iter);
    I g=-100*Q;
    for(int j=0;j<seen;j++){
     int k=active[j];g=max(g,gaps[k]+Delta[k][i]);
     if(g>15)break;
    }
    if(g<=15){hot=i;return false;}
   }
   return true;
  };
  Choice opt{-1,0,0};Choice leaders[32];
  auto test=[&](Choice c){
   if(c.k<0||c.k>=int(tables.book.size()))return false;
   I g=check(c.k,c.tau,c.extra,l,L,m,M);
   if(g>best)best=g,opt=c;
   bool ok=g>15;
   if(!ok&&g>gaps[c.k]){
    if(gaps[c.k]==-100*Q){assert(seen<32);active[seen++]=c.k;}
    gaps[c.k]=g;leaders[c.k]=c;
    ok=joint();
    if(ok)g=16;
   }
   if(ok){
    st.leaves++;st.loss=min(st.loss,g);st.count[c.k]++;
    cached=c;nseq=0;
    for(int j=0;j<seen;j++){
     int k=active[j];mem[k]=leaders[k];
     if(nseq<10&&gaps[k]>-3000000)seq[nseq++]=leaders[k];
    }
    return true;
   }
   return false;
  };
  auto run=[&]{
   if(nseq>0)for(int i=0;i<nseq;i++)if(test(seq[i]))return true;
   if(test(cached))return true;
   if(pairs.empty()){
    for(auto v:vector<array<int,2>>{{155,0},{160,3},{120,3},{200,6},{120,0},{150,6},{200,12},{260,18},{90,0}}){
     if(test({0,v[0]*1000000,v[1]*1000000}))return true;
     if(dep<4&&v[0]==160)break;
    }
    if(dep<6&&!tiny)return false;
   }
   if(!tiny&&dep<2)return false;
   int nk=int(tables.book.size());
   int limit=dep<4?6:dep<8?9:12;if(tiny)limit=nk;
   for(int k=0;k<min(limit,nk);k++){
    Choice w=mem[k];
    if(w.tau&&test(w))return true;
    const I u0=b.z<3600000?65:78;
    if(test({k,u0*1000000,0}))return true;
   }
   if(!tiny&&dep<5)return false;
   for(int k=0;k<min(limit,nk);k++){
    if(gaps[k]<-2500000&&!tiny)continue;
    for(auto v:vector<array<int,2>>{{90,0},{55,0},{75,0},{115,0},{70,1},{100,2},{75,-1},{140,0},{90,-2},{145,-3},{165,0},{180,0},{215,0},{110,-3}}){
     if(test({k,v[0]*1000000,v[1]*1000000}))return true;
     if(!tiny&&v[0]==(dep<9?55:115))break;
    }
   }
   if(tiny&&opt.k>=0){
    for(int k=0;k<int(tables.book.size());k++)if(gaps[k]>-1500000){
    for(int da:{18,12,6,3}){
     Choice w=leaders[k];
     for(I u:{-1,0,1})for(I v:{-1,0,1}){
      if(u==0&&v==0)continue;
      I y=w.tau+u*da*1000000,add=w.extra+v*da*100000;
      if(y<20000000||y>380000000)continue;
      if(test({k,y,add}))return true;
     }
    }
    }
   }
   return false;
  };
  if(run())return true;
  cached=opt;
  if(tiny){
   I vals[]={l,L,m,M,best,opt.k,opt.tau,opt.extra,dep};
   copy(vals,vals+9,witness);
   return false;
  }
  if(2*(L-l)>=M-m){I v=(l+L)/2;return prove(v,L,m,M,dep+1)&&prove(l,v,m,M,dep+1);}
  I v=(m+M)/2;return prove(l,L,m,v,dep+1)&&prove(l,L,v,M,dep+1);
 }
 bool start(){
  data.resize(tables.book.size());
  auto [l,m]=rails(b.q,b.r,b.z);
  width=up(AUP*(root(b.t*Q)+1),Q);
  if(m-l>width)return true;
  low=max(I(0),m-width);hi=l+width;
  assert(hi>low);
  return prove(low,l,m,hi);
 }
};
