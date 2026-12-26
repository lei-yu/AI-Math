#pragma once
#include "arith.hpp"
#include "planar.hpp"
#include "layers.hpp"
#include <memory>
struct PlanarLayer{
 vector<Planar> co;
 I a,b,cap;
 PlanarLayer(I a0,I b0):a(a0),b(b0){
  cap=root(2*a*a)+1;
  for(I r=0;r<=50;r++){
   I c=Q-r*(Q-cap)/50;
   if(c>=cap)co.emplace_back(c,a,b);
  }
 }
 I at(int j,I x)const{return co[j].at(x);}
 struct Point{I x,L;int pos;};
 Point point(I x,I L)const{
  int l=0,r=(int)co.size();
  while(l+1<r){int m=(l+r)/2;if(co[m].at(x)>=L)l=m;else r=m;}
  return {x,L,l};
 }
 I cell(const Point &l,const Point &r)const{
  int k=min(l.pos,r.pos),j=max(l.pos,r.pos)+1;
  I y=co[k].at(l.x),z=co[k].at(r.x);
  if(y<l.L||z<r.L)return 0;
  I base=proj(co[k].c);
  if(j==(int)co.size())return base;
  I u=co[j].at(l.x),v=co[j].at(r.x);
  if(u>=y||v>=z)return base;
  I x=co[j].c, len=co[k].c-x;
  I top0=x+up(len*max(I(0),l.L-u),y-u);
  I top1=x+up(len*max(I(0),r.L-v),z-v);
  return max(base,meanLower(proj(top0),proj(top1),y-u,z-v));
 }
 I integral(I l,I L,I m,I M,I p,I q,int n)const{
  if(L>=m)return 0;
  auto u=point(L,mixup(p,q,L-l,M-l));
  I sum=0;
  for(I i=1;i<=n;i++){
   I v=cubicgrid(L,m,i,n);auto e=point(v,mixup(p,q,v-l,M-l));
   sum+=(v-u.x)*cell(u,e);u=e;
  }
  return sum/Q;
 }
};
constexpr int NN0=400;
constexpr I unit=Q/NN0;
struct Stats{
 I nodes=0,cut=0,quads=0,depth=0,checks=0;
};
template<int d,class Input>
struct Verify{
 int mode; // +1 if the distinguished axis is longest; -1 if shortest
 I a,b,w,v,width;
 vector<Input> aux;
 int first=0,limit=NN0;
 array<I,NN0+1> tgt;
 Stats st{};
 I slabLow=Q,slabHigh=0;
 void window(){
  if constexpr(d!=3)return;
  const int n=256;
  I H=0;
  for(int i=0;i<=NN0;i++)H=max(H,tgt[i]-lo((b+v)*i*unit,Q));
  I cmin=proj(w+v);
  if(cmin*cmin<2*a*a)return;
  vector<Planar> layers;
  for(int k=1;k<=n;k++)layers.emplace_back(proj(w+up(v*k,n)),a,b);
  auto fits=[&](I l,I m){
   I c=0;
   for(auto &e:layers)c+=min(e.at(l)-up(b*l,Q),e.at(m)-up(b*m,Q));
   return c>=n*H;
  };
  for(int i=0;i<=NN0;i++)if(fits(i*unit,i*unit)){slabLow=i*unit;break;}
  if(slabLow>=Q)return;
  for(int i=NN0;i>=0;i--)if(fits(slabLow,i*unit)){slabHigh=i*unit;break;}
  if(slabLow>=slabHigh)return;
  I l=0,r=slabLow;
  while(l+1<r){I m=(l+r)/2;if(fits(m,slabHigh))r=m;else l=m;}
  slabLow=r;
  l=slabHigh;r=Q;
  while(l+1<r){I m=(l+r)/2;if(fits(slabLow,m))l=m;else r=m;}
  slabHigh=l;assert(fits(slabLow,slabHigh));
 }

 struct Pick{int k=0;int delta=0;};
 Pick good[40]={},recent{};

 void rec(I l,I L,I m,I M,int depth=0){
  if(l>=M||M<=first*unit||l>=limit*unit)return;
  if(l>=slabLow&&M<=slabHigh)return;
  st.depth=max(st.depth,I(depth));st.nodes++;
  I size=max(L-l,M-m);bool last=size<=width;
  assert(depth<39);

  I gap=max(I(0),m-L);
  const I R=d==3?173205080:2*Q;
  I k0=mode==1?R-(d-1)*a-w:Q-up((d==3?141421357:173205081)*a,Q)-w;
  I cheap=(max(I(0),k0)*gap+v*l)/Q;
  int start=max(first,int(l/unit)),end=min(limit,int((M+unit-1)/unit));
  while(start<end&&max(tgt[start],tgt[start+1])<=cheap)++start;
  while(start<end&&max(tgt[end-1],tgt[end])<=cheap)--end;
  if(start>=end)return;
  bool ok[NN0];I left[NN0],right[NN0];
  for(int i=start;i<end;i++){
   ok[i]=max(tgt[i],tgt[i+1])<=cheap;
   if(last)left[i]=right[i]=cheap;
  }
  bool resolved=false;
  auto trial=[&](const Input &e,I p,I q,I n){
   I c1=v+(d-1)*(b-e.b), c2=(d-1)*(e.a-a)-w;
   I C=lo((c1-c2)*(c1>=c2?l:L)+c2*(c2>=0?m:M),Q);
   I D=e.integral(l,L,m,M,p,q,int(n))+C;
   st.quads+=n;st.checks++;
   bool done=true;
   const I den=M-l;
   for(int i=start;i<end;i++)if(!ok[i]){
    I x=lo(p*(M-i*unit)+q*(i*unit-l),den)+D;
    I y=lo(p*(M-(i+1)*unit)+q*((i+1)*unit-l),den)+D;
    if(x>=tgt[i]&&y>=tgt[i+1]){ok[i]=true;continue;}
    done=false;
    if(last&&min(x-tgt[i],y-tgt[i+1])>min(left[i]-tgt[i],right[i]-tgt[i+1])){
     left[i]=x;right[i]=y;
    }
    if(!last)return false;
   }
   return done;
  };
  I n=size>1000000?6:size>200000?13:size>73000?20:size>32000?29:size>14000?42:size>7000?57:80;
  array<Pick,96> done{};
  int tried=0;
  auto go=[&](int index,int f=0){
   if(index<0||index>=int(aux.size()))return false;
   if((m<=L)&&index)return false;
   auto&e=aux[index];
   assert((e.a-a)*mode>=0&&(e.b-b)*mode>=0);
   if((f>0&&!l)||(f&&(m<=L)))return false;
   for(int j=0;j<tried;j++)if(done[j].k==index&&done[j].delta==f)return false;
   assert(tried<(int)done.size());done[tried++]={index,f};
   I p0=e.at(0,l),q0=e.at(0,M);
   I p=f>0?p0*(1000-f)/1000:p0,q=f<0?q0*(1000+f)/1000:q0;
   if(trial(e,p,q,n)){
    good[depth]=recent={index,f};return true;
   }
   return false;
  };
  auto run=[&](Pick u){return go(u.k,u.delta);};
  if(size<=350000&&run(recent))return;
  if(go(0))return;
  if(size<=1300000&&(run(good[depth])||go(1)||go(0,55)))return;
  if(size<=200000&&(go(0,12)||go(0,160)||go(2)||go(3)||run(good[depth+1])))return;
  if(last){
    for(int i=0;i<(int)aux.size();i++){
     if(go(i)||go(i,60)||go(i,200))return;
     if(i<=4&&(go(i,18)||go(i,400)||go(i,-20)||go(i,105)))return;
    }
  }
  if(last){
   st.cut++;
   for(int i=start;i<end;i++)if(!ok[i]){
    tgt[i]=min(tgt[i],left[i]);tgt[i+1]=min(tgt[i+1],right[i]);
   }
   return;
  }
  if(L-l>=M-m){I u=(l+L)/2;rec(l,u,m,M,depth+1);rec(u,L,m,M,depth+1);}
  else{I u=(m+M)/2;rec(l,L,m,u,depth+1);rec(l,L,u,M,depth+1);}
 }
 void run(string in,string out){
  assert(mode==1||mode==-1);
  assert((a-w)*mode>=0&&(a+b-w-v)*mode>=0);
  assert(min({a,b,w,v})>=0&&a<=Q/2&&v<=Q);
  assert((d-1)*a*a+w*w<=Q*Q&&width>=1000&&width<=2000000);
  ifstream f(in);
  for(int i=0;i<=NN0;i++){
   f>>tgt[i];assert(f&&0<=tgt[i]&&tgt[i]<=4*Q);
   if(i<first||i>limit)tgt[i]=0;
  }
  tgt[0]=0;tgt[NN0]=min(tgt[NN0],(d-1)*b+v);
  window();
  rec(0,Q,0,Q);
  ofstream g(out);
  for(auto x:tgt)g<<x<<"\n";
  assert(g.good());
  cout<<d<<" "<<a<<" "<<b<<" "<<w<<" "<<v<<" "<<mode<<" boxes "<<st.nodes<<" cut "<<st.cut<<" depth "<<st.depth<<" window "<<slabLow<<".."<<slabHigh<<" checks "<<st.checks<<" cells "<<st.quads<<endl;
 }
};
