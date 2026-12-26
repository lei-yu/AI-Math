#include "ordered.hpp"
// Use a designated weakly priced direction. Auxiliary prices may be increased after polarization.
int main(int argc,char**argv){
 assert(argc==10);
 int fam=stoi(argv[1]),j=stoi(argv[2]),mode=stoi(argv[5]);string path=string(argv[7])+"/";
 Verify<4,Layer3> V;
 V.mode=mode;V.width=stoll(argv[6]);
 auto make=[&](int k,int l){
  Layer3 s;s.setup(k,l,path);
  if(V.aux.empty()){V.a=s.a;V.b=s.b;}
  if((s.a-V.a)*mode<0||(s.b-V.b)*mode<0)return;
  for(auto &t:V.aux)if(s.a==t.a&&s.b==t.b)return;
  V.aux.push_back(std::move(s));
 };
 make(fam,j);V.w=stoll(argv[3]);V.v=stoll(argv[4]);
 const int ix[]={2,4,6,8,10,12,14,16,20,24};
 int jj=0;while(jj<10&&ix[jj]!=j)jj++;assert(jj<10);
 auto next=[&](int r){int k=jj+r*mode;if(k>=0&&k<10)make(fam,ix[k]);};
 next(1);
 if(fam==2&&mode==1)make(3,min(24,2*j<=16?2*j:20));
 next(2);next(3);
 if(fam==4&&mode==1){
  for(int k:ix)if(k<=16&&k*2>=j*3)make(3,k);
 }
 for(int i=1;i<=6;i++)next(i);
 if(fam==2&&mode==1){for(int k:ix)if(k<=16)make(3,k);}
 if(fam==3&&mode==1){for(int k:ix)if(k<=16)make(2,k);}
 if(mode==-1){for(int k:{2,4,6,8})make(4,k);}
 if(V.aux.size()>17)V.aux.resize(17);
 V.run(argv[8],argv[9]);
}
