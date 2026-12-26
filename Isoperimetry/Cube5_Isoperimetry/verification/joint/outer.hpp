#pragma once
#include "geometry.hpp"
struct Cost4{
 string name;
 I a,b,w,v;
 static constexpr int N=400;
 static constexpr I step=Q/N;
 array<I,N+1> K;
 bool read(istream&f){
  if(!(f>>name))return false;
  f>>a>>b>>w>>v;
  assert(f&&0<=min({a,b,w,v})&&max({a,b,w,v})<Q);
  for(auto &t:K){f>>t;assert(f&&t>=-Q&&t<=3*Q);}
  if(K[0]<0){
    assert(K[1]<=(Q-root(3*a*a+w*w)-1)*profile(step)/Q);
    K[0]=0;
  }
  for(auto u:K)assert(u>=0);
  return true;
 }
 I at(I u)const{
  int i=int(u/step);assert(0<=i&&i<N);
  I t=u%step;
  return (K[i]*(step-t)+K[i+1]*t)/step;
 }
 I charge(const Box&b0)const{
  I ret=10*Q;
  for(auto y:b0.legs)ret=min(ret,y.value(a,b,w,v));
  return ret;
 }
};
struct AngleTable{
 I c;
 static constexpr int R=1400;
 array<I,R+1>D;
 explicit AngleTable(I u):c(u){
  for(I i=0;i<=R;i++)D[i]=radial(c+i*i*50,c);
 }
 I at(I inc)const{
  if(inc<=0)return 0;
  if(inc>=50*R*R)return D[R];
  int i=int(root(inc/50));
  I w=inc-i*i*50;
  return D[i]+(D[i+1]-D[i])*w/((2*i+1)*50);
 }
};
struct OutDB{
 vector<Cost4> all;
 vector<AngleTable> angles;
 I read(string file){
  ifstream f(file);Cost4 x;
  while(x.read(f))all.push_back(x);
  assert(f.eof()&&all.size()>0&&all.size()<=128);
  for(int i:{125,105,145,85,165,65,185,45,115,135,155,175,195,95,75,55,35,25})angles.emplace_back(i*1000000);
  return all.size();
 }
};
constexpr int MT=128;
struct OuterStats{
 I calls=0,cells=0,leaves=0,margin=Q,deepest=0,split=0;
 I best=0,tableUse[MT]={};
};
struct OuterTest{
 Box box;
 const OutDB &db;
 OuterStats &st;
 I charge[MT],wd;
 int pref=-1,angle=0;
 I witness[8]{};
 int maxdepth=26,minWidth=60;
 struct Node{I x,f,m;};
 Node points[2049];
 I gs[2049];
 int n;
 bool prove(I l,I L,I m,I M,int depth=0){
  if(m-L>wd)return true;
  assert(0<=l&&l<=L&&m<=M&&M<Q/2&&l<=VHI&&M>=VLO);
  st.calls++;st.deepest=max(st.deepest,I(depth));
  I span=M-l;
  if(!span)return false;
  const I step=Cost4::step;
  auto point=[&](I x){I f=box.upperX(x);return Node{x,f,Smax(x,f)};};
  bool tiny=max(L-l,M-m)<=minWidth||depth>=maxdepth;
  int parts=tiny?6:depth>14?2:1;
  n=0;
  if(L<m){
   I u=L;points[n++]=point(L);
   while(u<m){
    I v=min(m,(u/step+1)*step);
    for(int i=1;i<=parts;i++)if(mixlo(u,v,i,parts)>points[n-1].x)points[n++]=point(mixlo(u,v,i,parts));
    u=v;
   }
  }
  assert(n<=2048);
  I best=-100*Q;int bestj=0,bi=0;
  auto check=[&](int k){
   const auto&w=db.all[k];
   I p=w.at(l),e=w.at(M);
   auto upper=[&](I x){return up(p*(M-x)+e*(x-l),span);};
   auto lower=[&](I x){return lo(p*(M-x)+e*(x-l),span);};
   I sub=0;
   for(int j=int(l/step)+1;j*step<M;++j)sub=max(sub,upper(j*step)-w.K[j]);
   I center=min(lower(VLO),lower(VHI))-sub;
   for(int j=0;j<n;j++)gs[j]=max(I(0),w.at(points[j].x)-upper(points[j].x)+sub);
   auto eval=[&](int i,bool rem){
    const auto &a=db.angles[i];I c=a.c;
    I rhs=up(B(AUP)*(c*Q+(Q-c)*(c>Q?box.z:box.t)),Q*Q);
    I score=lo(c*(center+charge[k]),Q)-rhs;
    I g=0,sum=0;
    st.cells+=n;
    for(int j=0;j<n;j++){
     auto z=points[j];I add=c*gs[j]/z.f;
     I value=rem?add:a.at(add);
     if(j){
      auto r=points[j-1];I h;
      if(rem){
       I maxs=max(r.m,z.m);
       I p0=radial(c+g,c,maxs),p1=radial(c+value,c,maxs);
       h=meanLower(p0,p1,r.f,z.f);
      }else h=meanLower(g,value,r.f,z.f);
      sum+=h*(z.x-r.x);
     }
     g=value;
    }
    score+=sum/Q;
    if(score>best)best=score,bi=i,bestj=k;
    return score>12;
   };
   if(eval(angle,false))return true;
   for(int i=0;i<(tiny?int(db.angles.size()):depth<6?4:8);i++)if(i!=angle&&eval(i,false))return true;
   if(tiny||depth>13){
    for(int i=0;i<(tiny?int(db.angles.size()):7);i++)if(eval(i,true))return true;
   }
   return false;
  };
  bool ok=pref>=0&&check(pref);
  if(!ok)for(int k=0;k<int(db.all.size());k++){
   if(k==pref)continue;
   if(!tiny&&depth<=4&&k>=6)break;
   if(check(k)){ok=true;break;}
  }
  pref=bestj;angle=bi;
  if(ok){st.leaves++;st.margin=min(st.margin,best);st.tableUse[pref]++;return true;}
  if(tiny){
    I vals[]={l,L,m,M,best,bestj,bi,depth};
    copy(vals,vals+8,witness);return false;
  }
  if(L-l>=M-m){I u=(l+L)/2;return prove(l,u,m,M,depth+1)&&prove(u,L,m,M,depth+1);}
  I u=(m+M)/2;return prove(l,L,m,u,depth+1)&&prove(l,L,u,M,depth+1);
 }
 bool run(int mode,I p=Q,I second=-1,I extra=0){
  auto [q,r,z,t,M,ignore]=box;
  if(!box.fill(mode,p,second,extra))return true;
  for(int i=0;i<int(db.all.size());i++)charge[i]=db.all[i].charge(box);
  auto [l,m]=rails(q,r,z);
  wd=up(AUP*(root(t*Q)+1),Q);
  if(m-l>wd)return true;
  return prove(max(I(0),m-wd),l,m,l+wd);
 }
};
