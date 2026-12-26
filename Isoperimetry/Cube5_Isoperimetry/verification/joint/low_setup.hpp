#pragma once
#include "tilt_setup.hpp"
#include "outer.hpp"
struct LowBook: TiltBook{
 struct Pair{
  Cost4 r;
  int k;
 };
 vector<Cost4> raw;
 vector<array<I,2>> jprice;
 vector<int> keys;
 void addSel(vector<int> list,string file="prod.tab",int den=4){
  if(raw.empty()){
   ifstream f(file);Cost4 r;
   while(r.read(f))raw.push_back(r);assert(f.eof());
  }
  for(int key:list){
   int fam=key/100;
   string end=string("_L_")+to_string(key/10%10)+to_string(key%10);
   vector<Pair> s;
   for(auto &t:raw)if(t.name.substr(3)==end&&t.name[0]==char('0'+fam)){
    int k=stoi(t.name.substr(1,2));s.push_back({t,k});
   }
   assert(!s.empty());
   sort(s.begin(),s.end(),[](auto&a,auto&b){return a.k<b.k;});
   I a=Q,b=0,w=Q,v=0;
   for(auto&t:s){
    a=min(a,6*t.r.a/t.k);b=max(b,up(6*t.r.b,t.k));
    w=min(w,6*t.r.w/t.k);v=max(v,up(6*t.r.v,t.k));
   }
   TiltSet e{a,b,0,fam,{}};
   for(int i=0;i<int(s.size());i++){
    const auto&t=s[i];const auto&u=s[min(i+1,int(s.size())-1)];
    for(int j=0;j<(t.k==u.k?1:den);j++){
     I d=den*t.k*u.k,p0=6*(den-j)*u.k,p1=6*j*t.k;
     assert(p0*t.r.a+p1*u.r.a>=d*a&&p0*t.r.b+p1*u.r.b<=d*b);
     assert(p0*t.r.w+p1*u.r.w>=d*w&&p0*t.r.v+p1*u.r.v<=d*v);
     for(int f=100;f>=58;f-=2){
      I mu=up((p0+p1)*Q*f,d*200),nu=up((p0+p1)*Q*50,d*f);
      Minorant c{mu,mu+nu,{}};
      for(int k=0;k<=MT0;k++)c.y[k]=(p0*t.r.K[k]+p1*u.r.K[k])/d;
      e.cuts.push_back(c);
     }
    }
   }
   sort(e.cuts.begin(),e.cuts.end(),[](auto&a,auto&b){return a.mu<b.mu;});
   book.push_back(std::move(e));
   jprice.push_back({w,v});keys.push_back(key);
  }
 }
};
