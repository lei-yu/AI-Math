#pragma once
#include "support.hpp"
struct ChargePair{
 I C=INF,C2=INF,T=0; 
 void add(I a,I b){C=min(C,a);C2=min(C2,a-b);T=max(T,b);}
};
struct Coupling:SupportLayer{
 using SupportLayer::SupportLayer;
 vector<vector<ChargePair>> diagonals;
 struct Try{int i,j;I price;};
 vector<Try> permits;
 void prepare(I mesh){
  generate(mesh);
  const int n=Bn.n,m=Bn.m;
  // For every support perimeter bin and direction of the first projection,
  // also test the largest compatible second projection.
  for(int p=0;p<n;p++){
   I top=Bn.p[p+1];
   for(int i=0;i<m;i++){
    I h=i?Bn.d[i-1]:0;
    if(h>top)break;
    I d=top;
    d=min(top,root(top*top-h*h)+1);
    int j=lower_bound(Bn.d.begin(),Bn.d.end(),d)-Bn.d.begin();
    assert(j<m);
    if(i+1<m&&Bn.d[i]*Bn.d[i]+Bn.d[j]*Bn.d[j]<=top*top)continue;
    permits.push_back({p*m+i,p*m+j,Bn.p[p]*Q/H});
   }
  }
  diagonals.resize(2*count-1);
  for(int sum=0;sum<=2*count-2;sum++){
   auto &row=diagonals[sum];row.resize(sum/2+1);
   ChargePair now;
   for(int v=sum/2;v>=0;--v){
    int w=sum-v;
    if(w<count){
     const auto &x=moment[v],&y=moment[w];
     I c=INF;
     const auto&xc=x.alt[peerIndex(y.g)];const auto&yc=y.alt[peerIndex(x.g)];
     const auto&xx=xc.empty()?x.cost:xc;
     const auto&yy=yc.empty()?y.cost:yc;
     for(auto e:permits)c=min(c,xx[e.i]+yy[e.j]+e.price);
     if(c<INF)now.add(c,x.R+y.R);
    }
    row[v]=now;
   }
  }
 }
 struct Tail{ChargePair c;I r,d,s;};
 vector<Tail> choices(I z,I t,I upper)const{
  vector<Tail> rows;
  for(int s=0;s<int(diagonals.size());s++){
   I u=max(z,q-t-(s+2)*dx);
   if(u>upper||u>cap||u>(s/2+1)*dx)continue;
   int v=int(max(I(0),(u+dx-1)/dx-1));
   assert(v<=s/2);
   const auto &cost=diagonals[s][v];if(cost.C>=INF)continue;
   auto h=rails(q,r,u);
   rows.push_back({cost,h.top,h.d(),s*dx});
  }
  return rows;
 }
 static I minCost(const vector<Tail>&rows,I a,I b,I w,I v){
  assert(b>=a);
  I best=INF;
  for(const auto &t:rows){
   I c=max(a*t.c.C-(b-a)*t.c.T,(b>=2*a?a*t.c.C2-(b-2*a)*t.c.T:-Q*Q*3));
   best=min(best,lo(c+w*t.d-v*t.r,Q));
  }
  return best;
 }
};
