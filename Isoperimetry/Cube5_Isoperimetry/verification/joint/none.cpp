#include "outer.hpp"
struct Zone{I q,r,M;};
const Zone zones[]={{550,561,233},{561,565,240},{565,570,250},{570,575,255},{575,580,262},{580,585,265},{585,590,270},{590,595,275},{595,600,280},{600,615,280},{615,667,280}};
int main(int ac,char **av){
 assert(ac==6&&atol(av[2])==550&&atol(av[3])==667);
 OutDB db;db.read(av[1]);
 I lo=atol(av[2]),hi=atol(av[3]),unit=100000;
 I dq=atol(av[4]),dz=atol(av[5]);assert(dq>=1000&&dz>=1000);
 struct Job{I q,r,z,t,M;};
 vector<Job> jobs;
 for(auto g:zones)for(I q=max(g.q,lo)*unit;q<min(g.r,hi)*unit;q+=dq){
  I r=min(q+dq,min(g.r,hi)*unit);
  for(I z=max(I(0),Q-4*g.M*unit);z<Q/5;z+=dz)jobs.push_back({q,r,z,min(z+dz,Q/5),g.M*unit});
 }
 atomic<int> next(0),failed(0);
 vector<thread> runs;
 mutex m;OuterStats total;
 for(int j=0;j<4;++j)runs.emplace_back([&]{
  OuterStats t;
  for(;;){
   int i=next++;if(i>=int(jobs.size()))break;
   auto g=jobs[i];
   OuterTest a{{g.q,g.r,g.z,g.t,g.M},db,t};
   a.minWidth=480;
   if(!a.run(0)){
    lock_guard lock(m);failed++;
    cout<<"FAIL "<<g.q<<" "<<g.r<<" "<<g.z<<" "<<g.t<<" "<<g.M;
    for(auto v:a.witness)cout<<" "<<v;cout<<endl;
   }
  }
  lock_guard guard(m);
  total.calls+=t.calls;total.leaves+=t.leaves;total.cells+=t.cells;
  total.margin=min(total.margin,t.margin);total.deepest=max(total.deepest,t.deepest);
  for(int i=0;i<MT;i++)total.tableUse[i]+=t.tableUse[i];
 });
 for(auto &t:runs)t.join();
 for(int i=0;i<int(db.all.size());i++)cout<<db.all[i].name<<" "<<total.tableUse[i]<<"\n";
 cout<<"q "<<lo<<" "<<hi<<" jobs "<<jobs.size()<<" calls "<<total.calls<<" leaves "<<total.leaves<<" cells "<<total.cells<<" margin "<<total.margin<<" depth "<<total.deepest<<" failed "<<failed<<endl;
 return failed?1:0;
}
