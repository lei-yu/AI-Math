#include "compare.hpp"
int main(int ac,char**av){
 assert(ac>=7);
 I unit=100000;
 I q0=atol(av[1])*unit,q1=atol(av[2])*unit,dq=atol(av[3]);
 I z0=atol(av[4])*unit,z1=atol(av[5])*unit,dz=atol(av[6]);
 I minT=ac>7?atol(av[7])*unit:75*unit;
 assert(q0<q1&&z0<z1&&min(dq,dz)>0);
 I minU=ac>9?atol(av[9])*unit:minT;
 LowBook all;
 all.add({3,{33}},"ldy",15,4);
 all.keys.push_back(3);all.jprice.push_back({all.book[0].a,all.book[0].b});
 for(auto &t:all.book)cerr<<"db "<<t.fam<<" rho "<<t.rho<<" # "<<t.cuts.size()<<endl;
 TiltStats total;mutex m;atomic<int> next(0),fail(0);
 vector<array<I,4>> jobs;
 for(I q=q0;q<q1;q+=dq)for(I z=max(q/4,z0);z<z1;z+=dz)jobs.push_back({q,min(q1,q+dq),z,min(z1,z+dz)});
 vector<thread> pool;
 for(int j=0;j<5;j++)pool.emplace_back([&]{
  TiltStats t;
  for(;;){
   int i=next++;if(i>=int(jobs.size()))break;
   auto [q,r,z,h]=jobs[i];
   TiltSearch test{{q,r,z,h,h},all,t,153000000};
   // Smallest admissible other moments in increasing prefix sums.
   I x=max(minT,q-3*h),y=max({x,minU,q-2*h-x}),v=max(y,q-h-x-y);
   if(v>h)continue;
   Leg leg{};
   for(I a:{x,y,v}){
    auto u=rails(q,r,a);leg.V+=u.d();leg.T+=u.top;
   }
   test.b.legs.push_back(leg);
   if(ac>8)test.eps=atol(av[8]);
   if(!test.start()){
    lock_guard lock(m);fail++;
    cout<<"FAIL "<<q<<" "<<r<<" "<<z<<" "<<h;for(int k=0;k<9;k++)cout<<" "<<test.witness[k];cout<<endl;
   }
  }
  lock_guard guard(m);total.combine(t);
 });
 for(auto&t:pool)t.join();
 for(int i=0;i<int(all.book.size());i++)cout<<"set "<<i<<" win "<<total.count[i]<<endl;
 cout<<"range "<<q0<<" "<<q1<<" "<<z0<<" "<<z1<<" min "<<minT<<" minU "<<minU<<" boxes "<<jobs.size()<<" endpoints "<<total.nodes<<" leaves "<<total.leaves<<" margins "<<total.loss<<" depth "<<total.maxdepth<<" jets "<<total.jets<<" trials "<<total.tries<<" cells "<<total.cells<<" fail "<<fail<<endl;
 return fail?1:0;
}
