#pragma once
#include "geometry.hpp"
#include <numeric>
#include <memory>
// Projection estimates on bottom/top and on the support of the missing graph.
inline I radicalP(I u,I v){assert(u>=0&&u<=v);return u<=0?Q:u>=v?0:proj(up(u*Q,v));}
constexpr I INF=4*Q;
struct SeamLine{I k,d;};
struct PairPlane{I x,m;I a,delta,area;};
struct ProjectionDB{
 I step;
 int first,last,mlow,n;
 vector<vector<SeamLine>> face;
 vector<vector<PairPlane>> planes;
 void make(I mesh=100000,int resolution=84){
  assert(Q%mesh==0&&mesh<=200000&&mesh>=10000);
  step=mesh;n=Q/step;first=1000000/step;last=32000000/step;mlow=33000000/step;
  face.resize(n);planes.resize(n);
  atomic<int>next(first);vector<thread> pool;
  for(int z=0;z<5;z++)pool.emplace_back([&]{
   for(;;){
    int j=next++;if(j>=n)break;
    I m=step*j,M=m+step;
    for(I factor:{1000,999,995,988,980,965,945,920,890,850,800,750,700,640,580,520,460,400,340,280,220,150,80,0}){
     I k=(profile(M,3)*Q/M)*factor/1000;
     constexpr int nc=188;
     I D=0;
     I x=0;
     for(int t=1;t<=nc;t++){
      I y=cubicgrid(0,m,t,nc);
      if(x>0){
       I f=profile(x,3),g=profile(y,3);
       I a=radicalP(up(x*k,Q),f),b=radicalP(up(y*k,Q),g);
       D+=(y-x)*meanLower(a,b,f,g);
      }
      x=y;
     }
     face[j].push_back({k,D/Q});
    }
    if(j<mlow)continue;
    auto &grid=planes[j];grid.resize(last+1);
    for(int e=first;e<=last;e++){
     I l=e*step,L=l+step;
     I a=profile(l,3),b=profile(M,3);
     I x=L;
     auto at=[&](I x){return mixup(a,b,x-l,M-l);};
     I s=profile(x,3),r=radicalP(at(x),s),D=0;
     for(int u=1;u<=resolution;u++){
      I y=cubicgrid(L,m,u,resolution);
      I f=profile(y,3),v=radicalP(at(y),f);
      D+=(y-x)*meanLower(r,v,s,f);
      x=y;r=v;s=f;
     }
     grid[e]={l,M,a,b-a,D/Q};
    }
   }
  });
  for(auto&t:pool)t.join();
 }
};
static constexpr I iu=100000;
struct Bands{
 vector<I> p,d;
 int n=0,m=0;
 explicit Bands(int dense=0){
  for(I x=1000;x<1211;x+=dense?3:6)p.push_back(x*iu);
  p.push_back(1211*iu);
  for(I x: {420,460,475,485,495,505,515,525,535,545,555,570,590,615,645,675,710,750,785,820,855,885,915,935,950,965,975,983,990,997,1005,1015,1030,1050,1107,1211})d.push_back(x*iu);
  n=p.size()-1;m=d.size();
 }
};
struct SupportLayer{
 const ProjectionDB &db;
 Bands Bn;
 I q,r,H,Hlo,cap;
 int firstM;
 struct TiltPoint{int p,i,l;};
 vector<vector<TiltPoint>> events;
 vector<vector<I>> floorP;  // indexed by m,l
 vector<vector<int>> top; // indexed by m,p,l. prefix of admissible upper cells
 struct MomentSlice{
  I g,h,R,S;
  static constexpr int npeer=6;
  vector<I> alt[npeer];
  vector<I> cost; // S_0 - 2 r_0
 };
 struct One{
  I floor,cap;
 };
 vector<MomentSlice> moment;
 int count;
 I dx;
 SupportLayer(const ProjectionDB&basis,I q0,I q1,I c,int dense=0):db(basis),Bn(dense),q(q0),r(q1),cap(c){
  H=9*r/2+(r&1);Hlo=9*q*987/2000;
  assert(q>=50000000&&q<r&&r<=66700000&&c<=28000000);
  
  assert((Q*Q/H)/db.step>=db.mlow);
  firstM=(Q*Q/H)/db.step;
 }
 I lowerP(const PairPlane&f)const{
  // p >= a+delta*(p/H - l)/(M-l)+D.
  I span=f.m-f.x;
  I T=f.delta<0?Hlo:H;
  I num=(f.a+f.area)*span-f.delta*f.x;
  I den=T*span-f.delta*Q;
  if(den<=0){
   if(num>0)return INF;
   return Q;
  }
  if(num<=0)return Q;
  return max(Q,I(min(B(INF),B(T)*num/den)));
 }
 void initP(){
  const int Z=db.last+1;
  floorP.resize(db.n);top.resize(db.n);events.resize(db.n);
  for(int j=firstM;j<db.n;j++){
   auto &v=floorP[j];v.resize(Z);
   auto &w=top[j];w.resize(Bn.n*Z);
   for(int i=db.first;i<Z;i++)v[i]=lowerP(db.planes[j][i]);
   for(int k=0;k<Bn.n;k++){
    int e=-1;
    bool extreme=(j+1)*db.step>85000000;
    I p=Bn.p[k+1];
    if(extreme){
     vector<int> pr(Bn.m,-1);
     for(int i=db.first;i<Z;i++)if(v[i]<=p){
      const auto& o=db.planes[j][i];I span=o.m-o.x;
      I t=o.delta<0?Hlo:H;
      I d=(j-i-1)*db.step;
      // L(p/H)/p is decreasing, because the chord intercept is nonnegative.
      I v0=lo(B(o.delta)*(p*Q-t*o.x),t*span)+o.a;
      if(o.delta*o.x<=o.a*span){
       for(I h:{104,108,113,120,130,145,170,220}){
        I v1=v0+h*o.area/100;
        if(v1>p)d=max(d,root(I(B(v1*v1-p*p)*10000/(h*h-10000))));
       }
      }
      int ix=lower_bound(Bn.d.begin(),Bn.d.end(),d)-Bn.d.begin();
      if(ix<Bn.m)pr[ix]=max(pr[ix],i);
     }
     int best=-1;
     for(int ii=0;ii<Bn.m;ii++)if(pr[ii]>best){
      best=pr[ii];events[j].push_back({k,ii,best});
     }
     continue;
    }
    for(int i=db.first;i<Z;i++){
     if(v[i]<=Bn.p[k+1])e=i;
     w[k*Z+i]=e;
    }
   }
  }
 }
 static constexpr I peers[]={0,16500000,19000000,21000000,23000000,25000000};
 static int peerIndex(I g){int i=0;while(i+1<MomentSlice::npeer&&peers[i+1]<=g)i++;return i;}
 void makeMoment(int idx){
  auto &v=moment[idx];v.g=idx*dx;v.h=min(cap,(idx+1)*dx);
  const auto [R,S]=rails(q,r,v.g);v.R=R;v.S=S;
  int D=Bn.m,P=Bn.n;
  v.cost.assign(D*P,INF);
  I base=S-2*R;
  if(v.g<16500000||fup(q,v.g,R)>=(db.last+1)*db.step-5){fill(v.cost.begin(),v.cost.end(),base);return;}
  const I fq=up(AUP*(Q-q-v.g),Q),fr=up(AUP*(Q-r-v.g),Q);
  const I Dmin=ALO*(Q-r-v.h)/Q;
  const I Hq=(9*q+1)/2;
  assert(987*Dmin>2713*(db.first*db.step));
  int emax=-1;
  for(int e=db.first;e<=db.last;e++){
   bool ok=true;
   for(auto [k,d]:db.face[e]){
    if(d>fq+up(max(I(0),Hq-k)*R,Q)){ok=false;break;}
   }
   if(ok)emax=e;
  }
  // Cells above db.last are ruled out by the ray k=0.
  assert(fq+up(Hq*R,Q)<(db.last+1)*db.step);
  if(emax<0)return;
  vector<I> maxTop(emax+1);
  for(int i=db.first;i<=emax;i++){
   I e=(i+1)*db.step;
   I x=up(2713*e,987)-Dmin;
   maxTop[i]=min(R,up(x*2*Q,9*q));
  }
  I cross[MomentSlice::npeer]={};
  for(int h=1;h<MomentSlice::npeer;h++){
   auto m=rails(q,r,peers[h]);
   cross[h]=root(up(B(4)*m.top*Q*Q,PI))+1;
  }
  int Z=db.last+1;
  vector<array<I,3>> high;
  for(int j=firstM;j<db.n;j++){
   I ss=S;
   for(auto [k,d]:db.face[j]){
    if(k>=H){
     if(d>fr||B(k-H)*S>B(fr-d)*Q){ss=INF;break;}
    }else if(d>fr){
     ss=max(ss,min(INF,(d-fr)*Q/(H-k)));
    }
   }
   if(ss>R+up(AUP*(1+root(v.h*Q)),Q))continue;
   if((j+1)*db.step>85000000){
    for(auto [p,b,a]:events[j]){
     a=min(a,emax);
     if(maxTop[a]<0)continue;
     high.push_back({p*D+b,ss-2*maxTop[a],j*db.step-fr-up(2*maxTop[a]*(H-Q/2),Q)});
    }
    continue;
   }
   for(int b=0;b<P;b++){
    if(Bn.p[b]*Q>H*((j+1)*db.step))break;
    int a=top[j][b*Z+emax];
    if(a<0||maxTop[a]<0)continue;
    I delta=(j-a-1)*db.step;
    int u=int(lower_bound(Bn.d.begin(),Bn.d.end(),delta)-Bn.d.begin());
    if(u>=D)continue;
    auto &t=v.cost[b*D+u];t=min(t,ss-2*maxTop[a]);
   }
  }
  auto finish=[&](vector<I>&c,int index){
   for(auto [k,y,z]:high){
    // Integral of sqrt(1-x^2/4) on [0,1] exceeds .9566
    if(index) y=max(y,lo((z-4340000-up(cross[index],2))*Q,H-Q/2));
    c[k]=min(c[k],y);
   }
   for(int b=0;b<P;b++)for(int i=1;i<D;i++){
    auto& u=c[b*D+i];u=min(u,c[b*D+i-1]);
   }
  };
  if(v.g>=16500000){
   for(int i=1;i<MomentSlice::npeer;i++){
    v.alt[i]=v.cost;finish(v.alt[i],i);
   }
  }
  finish(v.cost,0);
 }
 void generate(I grid){
  assert(grid>=10000&&grid<=200000);
  dx=grid;count=(cap+dx-1)/dx;
  initP();
  moment.resize(count);
  for(int j=0;j<count;j++)makeMoment(j);
 }
};
