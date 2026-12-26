#pragma once
#include "arith.hpp"
// Lower certificate for c P(B) - a V(B) + b T(B), B in Q3.
// Levels are rational and sorted by the magnitude of both charges.
constexpr int N3=400;
constexpr I spacing=Q/N3;
struct Poly{
 I a,b;
 array<I,N3+1> y;
 void load(int fam,int k,string dir="poly/"){
  assert(2<=fam&&fam<=4&&k>0);
  a=((fam==2?32LL:fam==3?24LL:0)*k*1000000+12)/24;
  b=((fam==2?32LL:fam==3?48LL:72LL)*k*1000000+12)/24;
  ifstream f(dir+to_string(fam)+"_"+to_string(k));
  for(int j=0;j<=N3;j++){f>>y[j];assert(f&&y[j]>=0&&y[j]<=3*Q);
   if(j>=2)assert(y[j]+y[j-2]<=2*y[j-1]);}
  assert(y[0]==0);
 }
 I at(I x)const{
  assert(0<=x&&x<=Q);if(x==Q)return y[N3];
  int i=x/spacing;I r=x%spacing;
  return (y[i]*(spacing-r)+y[i+1]*r)/spacing;
 }
};
struct Layer3{
 vector<Poly> data;
 vector<I> cp; // coefficient for applying each lower polygon
 I a,b,cap;
 void setup(int fam,int k,string dir="poly/"){
  assert(data.empty());
  for(int j:{2,4,6,8,10,12,14,16,20,24})if(j>=k){
   Poly p;p.load(fam,j,dir);data.push_back(p);
  }
  a=data[0].a;b=data[0].b;
  cap=root(3*a*a)+1;
  for(auto &p:data){
   // if c a_j >=a and c b_j <=b, no correction needed. Correct tiny discrepancy in b later.
   I c=up((a?a:b)*Q,a?p.a:p.b);
   assert(c>=cap&&c<=Q&&(cp.empty()||c<cp.back()));
   cp.push_back(c);
  }
  cp.push_back(cap);
 }
 struct Point{
  I x,L; int j;
 };
 I at(int j,I x)const{
  if(j==int(data.size()))return 0;
  I c=cp[j];
  return lo(c*data[j].at(x)-3*max(I(0),c*data[j].b-b*Q),Q);
 }
 Point point(I x,I L)const{
  int l=0,r=(int)data.size();
  while(l+1<r){int m=(l+r)/2;
    if(at(m,x)>=L)l=m;else r=m;
  }
  return {x,L,l};
 }
 I cell(const Point&l,const Point&r)const{
  int j=min(l.j,r.j),k=max(l.j,r.j)+1;
  I u=at(j,l.x),v=at(j,r.x);
  if(u<l.L||v<r.L)return 0;
  I base=proj(cp[j]);
  I y=at(k,l.x),z=at(k,r.x);
  if(y>=u||z>=v)return base;
  I a0=cp[k]+up((cp[j]-cp[k])*max(I(0),l.L-y),u-y);
  I a1=cp[k]+up((cp[j]-cp[k])*max(I(0),r.L-z),v-z);
  return max(base,meanLower(proj(a0),proj(a1),u-y,v-z));
 }
 I integral(I l,I L,I m,I M,I p,I q,int n)const{
  if(L>=m)return 0;
  I t=0;
  auto u=point(L,mixup(p,q,L-l,M-l));
  for(int i=1;i<=n;i++){
   I x=cubicgrid(L,m,i,n);
   auto v=point(x,mixup(p,q,x-l,M-l));
   t+=(x-u.x)*cell(u,v);u=v;
  }
  return t/Q;
 }
};
