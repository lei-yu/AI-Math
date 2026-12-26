#pragma once
#include "geometry.hpp"
using std::vector;
constexpr int NT=400;
constexpr I ST=Q/NT;
constexpr int MT0=180;
struct Minorant{
 I mu,sig;
 array<I,MT0+1> y;
 I J(I x,I f)const{
  assert(0<=x&&x<MT0*ST);
  I j=x/ST,t=x-j*ST;
  return lo(y[j]*(ST-t)+y[j+1]*t,ST)-up(sig*f,Q);
 }
};
const int kset[]={24,20,16,14,12,10,8,6,4,2};
struct TableY{
 int id;
 I a,b;
 struct Chord{I slope,inter;};
 vector<Chord> lines;
 void load(int fam,int k,string dir){
  id=100*fam+k;
  ifstream fin(dir+"/"+to_string(fam)+"_"+to_string(k));I m,n;
  fin>>a>>b>>m>>n;assert(fin&&m>200&&m<=50000&&a>=0&&b>0);
  for(I i=1;i<=m;i++){
   I r,x,y;fin>>r>>x>>y;
   assert(fin&&r==i*Q/m&&x>=0&&x<=4*Q&&y>=0&&y<=r);
   lines.push_back({x*Q/r,y});
  }
 }
 array<I,MT0+1> sample(I h)const{
  assert(h>0&&h<=Q);
  array<I,MT0+1> y;
  for(int i=0;i<=MT0;i++){
   I x=i*ST;
   I u=500*Q*Q;
   for(auto t:lines){
    assert(t.slope<500*Q);
    u=min(u,t.slope*x+h*t.inter);
   }
   y[i]=u/Q;
  }
  return y;
 }
};
struct TiltSet{
 I a,b,rho;
 int fam;
 vector<Minorant> cuts;
 void append(I h,const TableY& f,const TableY& g,
             const array<I,MT0+1>&p,const array<I,MT0+1>&q,I mix,I den){
  I k=f.id%100,l=g.id%100;
  assert(k>=l&&den>=1&&mix>=0&&mix<=den);
  // coefficients = 12*(den-mix)/(den*k) and 12*mix/(den*l)
  I p0=12*(den-mix)*l,p1=12*mix*k,d=den*k*l;
  assert(p0*f.a+p1*g.a>=a*d&&p0*f.b+p1*g.b<=b*d);
  I nu=up(B(rho)*Q*Q,Q*Q-h*h);
  I mu=up(B(p0+p1)*(p0+p1)*Q*Q,4*d*d*nu);
  if(mu<8000000||mu>400000000||mu*6<nu||nu*4<mu||nu>550000000)return;
  Minorant t{mu,nu+mu};
  for(int j=0;j<=MT0;j++)t.y[j]=(p0*p[j]+p1*q[j])/d;
  cuts.push_back(t);
 }
};
struct TiltConfig{int fam;vector<int> rhos;};
struct TiltBook{
 vector<TiltSet> book;
 void add(TiltConfig Z,string dir,int step=25,int den=2){
  int i=Z.fam;
  assert(i>=2&&i<=4&&den>0&&den<=8);
  I a=i==2?15999980:i==3?12000000:0;
  I b=i==2?16000020:i==3?24000000:36000000;
  vector<TableY> tab;
  for(int k:kset){TableY t;t.load(i,k,dir);tab.push_back(std::move(t));}
  int first=book.size();
  for(int v:Z.rhos)book.push_back({a,b,I(v)*1000000,i,{}});
  vector<array<I,MT0+1>> val(tab.size());
  for(I h=45000000;h<=97500000;h+=step*100000){
   for(int j=0;j<int(tab.size());j++)val[j]=tab[j].sample(h);
   for(int k=first;k<int(book.size());k++){
    for(int j=0;j+1<int(tab.size());j++){
     for(int l=0;l<den;l++)book[k].append(h,tab[j],tab[j+1],val[j],val[j+1],l,den);
    }
   }
  }
  for(int k=first;k<int(book.size());k++){
   auto&v=book[k].cuts;
   sort(v.begin(),v.end(),[](const auto&a,const auto&b){return a.mu<b.mu;});
   assert(v.size()>0);
  }
 }
};
