#include "compare.hpp"
int main(int ac,char**av){
 assert(ac>=9);
 I q0=atol(av[1])*iu,q1=atol(av[2])*iu,dq=atol(av[3]);
 I z0=atol(av[4])*iu,z1=atol(av[5])*iu,dz=atol(av[6]);
 I mesh=atol(av[7]),jump=atol(av[8]),eps=ac>9?atol(av[9]):20000;
 int dense=ac>10?atoi(av[10]):0;
 assert(q0<q1&&z0<z1&&min(dq,dz)>0);
 LowBook all;
 all.addSel({224,203,232,344,324,225,242,214,304,213,303,315},"prices.tab");
 TiltStats total;mutex m;atomic<int> next(0),fail(0),count(0);
 ProjectionDB db;db.make(mesh,95);
 vector<array<I,3>> jobs;
 for(I q=q0;q<q1;q+=dq){
  I r=min(q+dq,q1);I cap=r<=590*iu?270*iu:r<=595*iu?275*iu:280*iu;
  static int caps[]={262,263,264,265,266,267,267,268,269,270,270,271,271,272,273,273,274,274,274,275,275,276,276,276,277,277,278,278,279};
  assert(100000%dq==0&&q/iu==(r-1)/iu);
  if(q<58600000)cap=(r<=51000000?150:r<=52000000?160:r<=53000000?166:r<=53800000?170:r<=54500000?174:r<=55000000?199:r<=56100000?233:r<=56500000?240:r<=57000000?250:r<=57500000?255:r<=58000000?262:r<=58300000?260:262)*iu;
  else if(q<61500000)cap=min(cap,caps[q/iu-586]*iu);
  jobs.push_back({q,r,cap});
 }
 vector<thread> pool;
 for(int j=0;j<5;j++)pool.emplace_back([&]{
  TiltStats t;
  for(;;){
   int i=next++;if(i>=int(jobs.size()))break;
   auto [q,r,cap]=jobs[i];
   Coupling c(db,q,r,cap,dense);c.prepare(jump);
   TiltSearch::Choice cached{-1,0,0};
   for(I z=z0;z<z1;z+=dz){
    I h=min(z+dz,z1);count++;
    if(h<=q-3*cap)continue;
    TiltSearch test{{q,r,z,h,cap},all,t,86000000};
    I upper=z>=6500000&&q>=58000000&&r<=61500000?9000000:cap;
    test.pairs=c.choices(z,h,upper);
    if(test.pairs.empty())continue;
    test.eps=eps;test.cached=cached;test.maxdep=23;
    if(!test.start()){
     lock_guard lock(m);fail++;
     cout<<"FAIL "<<q<<" "<<r<<" "<<z<<" "<<h;
     for(int k=0;k<9;k++)cout<<" "<<test.witness[k];cout<<endl;
    }
    cached=test.cached;
   }

  }
  lock_guard guard(m);total.combine(t);
 });
 for(auto&t:pool)t.join();
 for(int i=0;i<int(all.book.size());i++)cout<<"set "<<i<<" "<<all.keys[i]<<" win "<<total.count[i]<<endl;
 cout<<"range "<<q0<<" "<<q1<<" "<<z0<<" "<<z1<<" count "<<count<<" strips "<<jobs.size()<<" endpoints "<<total.nodes<<" leaves "<<total.leaves<<" margins "<<total.loss<<" depth "<<total.maxdepth<<" jets "<<total.jets<<" trials "<<total.tries<<" cells "<<total.cells<<" fail "<<fail<<endl;
 return fail?1:0;
}
