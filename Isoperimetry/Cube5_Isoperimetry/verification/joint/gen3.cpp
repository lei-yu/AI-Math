#include "planar.hpp"
// Generates lower bounds for P-a sum(V_i)+b sum(T_i) in the three-cube.
// Trial targets only guide branching. Output segments are certified even when trials fail.
constexpr int N=400;constexpr I S=Q/N;
using Table=array<I,N+1>;
struct Make{
 I a,b,width,capmin;
 Table tgt;
 vector<Planar> costs;
 long nodes=0,clips=0,cells=0;
 I deepest=0;
 struct Point{I x,L;int pos;};
 Point point(I x,I L,int last)const{
  // any ceiling index is valid when checked in the quadrature
  int l=-1,r=last;
  while(l+1<r){int m=(l+r)/2;if(costs[m].at(x)>=L)r=m;else l=m;}
  return {x,L,r};
 }
 I cell(const Point &l,const Point &r,const int last)const{
  I cap=costs[last].c;
  int k=max(l.pos,r.pos),j=min(l.pos,r.pos)-1;
  I y=costs[k].at(l.x),z=costs[k].at(r.x);
  if(y<l.L||z<r.L)return 0;
  I base=proj(costs[k].c,cap);
  I u=j<0?0:costs[j].at(l.x),v=j<0?0:costs[j].at(r.x);
  if(u>=y||v>=z)return base;
  // chord between two calibrations, clipped below at the lesser coefficient
  I x=j<0?capmin:costs[j].c, len=costs[k].c-x;
  I top0=x+up(len*max(I(0),l.L-u),y-u);
  I top1=x+up(len*max(I(0),r.L-v),z-v);
  return max(base,meanLower(proj(top0,cap),proj(top1,cap),y-u,z-v));
 }
 I integral(I l,I L,I m,I M,I p,I q,int last,int n){
  if(L>=m)return 0;
  cells+=n;
  Point u=point(L,mixup(p,q,L-l,M-l),last);
  I sum=0;
  for(I i=1;i<=n;i++){
   I v=cubicgrid(L,m,i,n);Point e=point(v,mixup(p,q,v-l,M-l),last);
   sum+=(v-u.x)*cell(u,e,last);u=e;
  }
  const I c=costs[last].c;
  return I(B(sum)*root(3*Q*Q-2*c*c)/(c*Q));
 }
 void rec(I l,I L,I m,I M,int depth=0){
  if(l>=M)return;
  nodes++;deepest=max(deepest,I(depth));
  I size=max(L-l,M-m);bool last=size<=width;
  I lv=max(I(0),m-L), cheap=((173205080-3*a)*lv+b*l)/Q;
  int st=int(l/S),end=int((M+S-1)/S);
  while(st<end&&max(tgt[st],tgt[st+1])<=cheap)++st;
  while(st<end&&max(tgt[end-1],tgt[end])<=cheap)--end;
  if(st>=end)return;
  I charge=lo(b*l-a*(M-l),Q);
  int n=size>1000000?5:size>200000?10:size>70000?16:size>30000?24:size>5000?38:58;
  bool ok[N];
  I low[N],high[N];
  for(int i=st;i<end;i++){
    ok[i]=max(tgt[i],tgt[i+1])<=cheap;
    if(last)low[i]=high[i]=cheap;
  }
  bool br=false;
  for(int delta:{0,20,60,5,150}){
   if(delta&&(size>1000000||m<=L))break;
   I c=Q-I(delta)*(Q/1000);
   auto it=lower_bound(costs.begin(),costs.end(),c,[](const Planar &k,I val){return k.c<val;});
   assert(it!=costs.end()&&it->c==c);
   int j=it-costs.begin();
   I p0=it->at(l),q0=it->at(M);
   for(int adj:{0,20,110,-30,400}){
    if(adj&&(size>160000||delta>0||m<=L))break;
    if(adj>0&&!p0&&q0==0)break;
    if(adj<0&&(!p0||!q0))break;
    I p=p0,q=q0;
    if(adj>0){if(p0)p=p0*(1000-adj)/1000;else q=q0*(1000-adj)/1000;}
    if(adj<0)q=q0*(1000+adj)/1000;
    I D=integral(l,L,m,M,p,q,j,n)+charge;
    bool done=true;
    for(int i=st;i<end;i++)if(!ok[i]){
      I u=mixlo(p,q,i*S-l,M-l)+D,v=mixlo(p,q,(i+1)*S-l,M-l)+D;
      if(u>=tgt[i]&&v>=tgt[i+1]){ok[i]=true;continue;}
      done=false;
      if(last&&min(u-tgt[i],v-tgt[i+1])>min(low[i]-tgt[i],high[i]-tgt[i+1])){low[i]=u;high[i]=v;}
      if(!last)break;
    }
    if(done)return;
   }
  }
  if(last){
   ++clips;
   for(int i=st;i<end;i++)if(!ok[i]){
    tgt[i]=min(tgt[i],low[i]);tgt[i+1]=min(tgt[i+1],high[i]);
   }
   return;
  }
  if(L-l>=M-m){I x=(l+L)/2;rec(l,x,m,M,depth+1);rec(x,L,m,M,depth+1);}
  else{I x=(m+M)/2;rec(l,L,m,x,depth+1);rec(l,L,x,M,depth+1);}
 }
 void run(I a0,I b0,I tol,string in,string out){
  a=a0;b=b0;width=tol;
  assert(0<=a&&a<=45000000&&0<=b&&b<=80000000&&width>0);
  capmin=root(2*a*a)+1;
  for(int i=1;i<=1000;i++)if(i*(Q/1000)>=capmin && (i%25==0||i==990||i==995||i==980||i==940))
   costs.emplace_back(i*(Q/1000),a,b);
  ifstream f(in);for(I &x:tgt){f>>x;assert(f&&x>=0&&x<=3*Q);}
  tgt[0]=0;tgt[N]=min(tgt[N],3*b);
  rec(0,Q,0,Q);
  // Independent bound from reflection or the three-dimensional profile.
  // P>=J3, T>=B3-P by reflection, V<=sqrt(3) P.
  // Both supplemental bounds are concave and apply segmentwise.
  I diff=0;auto prev=tgt;
  for(int i=0;i<N;i++){
   auto val=[&](I x){
    I alpha=Q-up(173205081*a,Q),t=min(alpha,b);
    return ((alpha-t)*profile(x,3)+t*cubic(B(9)*PI*x*x/2))/Q;
   };
   I u=val(i*S),v=val((i+1)*S);
   if(u+v<prev[i]+prev[i+1])u=prev[i],v=prev[i+1];
   tgt[i]=i?min(tgt[i],u):u;tgt[i+1]=v;
  }
  ofstream g(out);
  for(auto x:tgt)g<<x<<"\n";
  assert(g.good());
  cout<<a<<" "<<b<<" boxes "<<nodes<<" depth "<<deepest<<" adjusted "<<clips<<" quadrature "<<cells<<"\n";
 }
};
int main(int argc,char**argv){assert(argc==6); Make{}.run(stoll(argv[1]),stoll(argv[2]),stoll(argv[3]),argv[4],argv[5]);}
