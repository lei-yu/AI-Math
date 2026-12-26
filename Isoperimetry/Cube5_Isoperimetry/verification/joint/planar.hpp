#pragma once
#include "arith.hpp"
// Costs c P - a V + b T on the square. All stored constants are lower bounds.
struct Planar{
 I c,a,b,left,right,add,inter,slope;
 static constexpr I U=1000000000000LL;
 static I asinlo(I t){ // t in [0,.71] in units 1/U
  assert(t>=0 && t<=71*U/100);I z=t,sum=0;
  for(int j=0;j<53;j++){
   sum+=z/(2*j+1);
   z=I(B(z)*(2*j+1)*t*t/((2*j+2)*B(U)*U));
  }
  return sum;
 }
 // within 300 units. Rounding errors of the series are bounded by a geometric sum.
 static I wulff(I a,I c){
  assert(a>=0&&c>=0);
  if(c==0||2*a*a>=c*c)return 0;
  I t=up(B(a)*U,c);
  return max(I(0),lo(B(c)*c*(785398163397LL-asinlo(t)-300),U)-
               a*(proj(a,c)+1)+a*a);
 }
 static I primitive(I a,I c,bool upper){
  I t=I(B(a)*U/c);
  I z=asinlo(t)+(upper?300:0);
  I w=proj(a,c)+(upper?1:0);
  return a*w+(upper?up(B(c)*c*z,U):lo(B(c)*c*z,U));
 }
 Planar()=default;
 Planar(I c,I a,I b):c(c),a(a),b(b){
  assert(0<=a&&0<=b&&c<=Q&&c*c>=2*a*a);
  left=wulff(a,c);
  I addb=min(b,max(I(0),c*68/100-a));add=2*addb;
  right=wulff(a+addb,c);left=4*left/Q;right=4*right/Q;
  slope=min(b,max(I(0),c*70/100-a));
  if(slope<Q/10000)slope=0;
  inter=(slope?lo(primitive(a+slope,c,false)-primitive(a,c,true),2*slope):proj(a,c))-a;
  assert(inter>=0);
 }
 I at(I x)const{
  assert(0<=x&&x<=Q);
  I z=inter+slope*x/Q;
  if(left*x<z*z)z=root(left*x);
  if(z>add&&right*(Q-x)<(z-add)*(z-add))z=add+root(right*(Q-x));
  return z;
 }
};
