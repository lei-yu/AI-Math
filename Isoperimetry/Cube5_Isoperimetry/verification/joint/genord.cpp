#include "ordered.hpp"
int main(int argc,char**argv){
 assert(argc==7);
 Verify<3,PlanarLayer> V;
 I a=V.w=V.a=stoll(argv[1]),b=V.v=V.b=stoll(argv[2]);
 int mode=V.mode=stoi(argv[3]);
 V.width=stoll(argv[4]);
 auto add=[&](I da,I db){
  I aa=a+mode*da,bb=b+mode*db;
  if(aa<0||bb<0||aa>46000000||bb>80000000)return;
  for(auto&e:V.aux)if(e.a==aa&&e.b==bb)return;
  V.aux.emplace_back(aa,bb);
 };
 add(0,0);
 if(mode==1){
  add(0,40000000);add(0,14000000);add(2500000,0);
  add(7000000,0);add(0,6000000);add(2500000,14000000);add(0,23000000);
  add(12500000,0);add(2500000,6000000);add(7000000,14000000);
  add(7000000,23000000);add(7000000,6000000);
  add(21000000,0);add(2500000,23000000);add(12500000,14000000);
  add(0,3000000);add(0,9000000);
 }else{
  add(a,0);add(0,b);add(a,b);add(0,b/2);add(a/2,0);add(a/2,b/2);
  add(min(a,I(2500000)),0);add(0,min(b,I(6000000)));
  add(a,6000000);add(a,b/2);add(a/2,b);add(2500000,6000000);
 }
 V.run(argv[5],argv[6]);
}
