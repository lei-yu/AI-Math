#include "../final5/faces.hpp"
#ifdef NDEBUG
#error Use assertions
#endif
constexpr Z slack=3000; // 3e-5
constexpr Z cutoff=66500000;
constexpr Z maxg=4000000;
Z tree;
bool certify(Z a,Z b,Z c,Z d,int depth,Z lo,Z hi,Z C){
 ++tree;
 if(a+c>3*B/4)return true;
 lo=max(lo,c);hi=min(hi,B-a);
 if(hi<lo)return true;
 Z u=15*b+2*d-2*slack;
 if(u<=0)return true;
 // M is upper bound for g
 W X=W(u)*u*B/(4*C*C);
 Z m=cbrt((double)X)+1;while(W(m)*m*m<=X)m++;
 m=min(m,maxg);
 Z aa=J(a,3),cc=J(c,3),D=0;
 auto chk=[&](Z x){
  Z g=min(m,up(3*(cutoff-x),4));
  Z L=((x-c)*aa+(B-x-a)*cc)/(B-a-c);
  return L+D>=B+g+2;
 };
 auto check=[&](){
   Z h=cutoff-4*m/3;
   return chk(lo)&&chk(hi)&&(h<=lo||h>hi||(chk(h)&&chk(h-1)));
 };
 if(check())return true;
 if(b+d<B){
   D=integ(b,B-d,depth<16?24:depth<24?64:depth<29?192:depth<35?500:depth<43?2000:6000);
   Z e=max(Z(0),B-4*D);
   D+=e*e/(8*B);
   if(check())return true;
 }
 if(depth>48){
   cerr<<"possible "<<a<<" "<<b<<" "<<c<<" "<<d<<" at "<<lo<<" "<<hi<<" g "<<m<<endl;
   return false;
 }
 if(b-a>=d-c){
  Z r=(a+b)/2;return certify(a,r,c,d,depth+1,lo,hi,C)&&certify(r,b,c,d,depth+1,lo,hi,C);
 }
 Z r=(c+d)/2;return certify(a,b,c,r,depth+1,lo,hi,C)&&certify(a,b,r,d,depth+1,lo,hi,C);
}
int main(){
 for(auto [l,h,k]:vector<array<Z,3>>{{500,550,13},{550,600,9},{600,665,8}}){
   tree=0;
   if(!certify(0,B-l*unit,0,h*unit,0,l*unit,h*unit,k))return 1;
   cout<<l<<" "<<h<<" "<<k<<" nodes "<<tree<<endl;
 }
}
