#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <iostream>
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
using namespace std;
using I=long long; using W=__int128_t;
constexpr I S=10000000, PI=31416000;
I up(I a,I b){assert(a>=0&&b>0);return (a+b-1)/b;}
I isq(I a){
 I y=sqrt((double)a);
 while(y*y>a)--y;
 while((y+1)*(y+1)<=a)++y;
 return y;
}
I icb(W a){
 I y=cbrt((double)a);
 while(W(y)*y*y>a)--y;
 while(W(y+1)*(y+1)*(y+1)<=a)++y;
 return y;
}
I i4(W a){
 I y=sqrt(sqrt((double)a));
 while(W(y)*y*y*y>a)--y;
 while(W(y+1)*(y+1)*(y+1)*(y+1)<=a)++y;
 return y;
}
I G(I r,I t){
 if(t>=S/2)return S;
 if(W(r)*r*(S-t)<=W(S)*S*t) return 2*isq(t*(S-t));
 return (r*(S-t)+I(W(S)*S*t/r))/S;
}
int ambient;
I nodes=0,leaves=0,via[6]={};
struct box {
 I u,v,x,y;
 I J(I z)const{
   I value=min(isq(S*z),S*S/v);
   if(ambient>=4)value=min(value,icb(W(S)*u*z*z/6982000));
   if(ambient>=5)value=min(value,i4(W(8)*u*u*z*z*z/PI));
   return value;
 }
 I Q(I z)const{return (S+z+1)/2-x;}
 bool ok(I z)const{return J(z)>Q(z);}
 I density(I z)const{
  I m=J(z),q=Q(z);
  I t=up(q*S,m);
  return isq(S*S-t*t);
 }
 I h,l,D;
 bool range(){
  if(!ok(S))return false;
  l=S;h=S;I a=0,b=min(I(3*S),I(W(21415000)*S*S/(v*v)));
  while(l-a>1){I m=(l+a)/2;if(ok(m))l=m;else a=m;}
  while(b-h>1){I m=(b+h)/2;if(ok(m))h=m;else b=m;}
  D=up(PI*(isq(y*S)+1),u)-(h-l);
  return true;
 }
 bool prove(I n, int sign, I k){
   I d=sign==1?min(l,D):D;
   I A=0,B=0, m=l,R=density(l);
   for(I i=1;i<=n;i++){
    I z=l+(h-l)*i/n,r=density(z),r0=min(R,r);
    if(!k) A+=(z-m)*r0;
    else {
     I c=sign==1?m-l:h-z;
     I a1=k*c/Q(z),a2=k*(c+d)/Q(z);
     A+=(z-m)*G(r0,a1);B+=(z-m)*G(r0,a2);
    }
    R=r;m=z;
   }
   I E=sign==1?S-l:h-S;
   I L=I(W(A)*u/(S*PI))-y-up(k*E,S);
   if(L<=0)return false;
   if(k==0||!d)return true;
   I T=I(W(B)*u/(S*PI))-y-up(k*(E+d),S);
   return T>0;
 }
 void run(int depth=0){
   ++nodes;
   if(range()){
    int sign=(u+v<17000000)?1:-1;
    I k=sign==-1?(x>=2000000?600000:x>=1450000?900000:x>=850000?1250000:1600000): (x>=550000?800000:950000);
    if(D<0){via[0]++;++leaves;return;}
    I n=64;
    if((v-u)<160000 && (y-x)<90000)n=256;
    if((v-u)<55000 && (y-x)<23000)n=512;
    if((v-u)<26000 && (y-x)<11500)n=1024;
    if((v-u)<10000 && (y-x)<5000)n=2048;
    if(prove(n,sign,0)){via[1]++;++leaves;return;}
    if(prove(n,sign,k)){via[2]++;++leaves;return;}
    if((v-u)<5000 && (y-x)<2500)for(I a=1;a<=40;a++)if(prove(2048,sign,a*100000)){via[3]++;++leaves;return;}
   }
   if(depth>=35){cerr<<"unsolved "<<u<<" "<<v<<" "<<x<<" "<<y<<" "<<l<<" "<<h<<" "<<D<<endl;exit(1);}
   if(v-u>2*(y-x)){I m=(v+u)/2;box{u,m,x,y}.run(depth+1);box{m,v,x,y}.run(depth+1);}
   else{I m=(x+y)/2;box{u,v,x,m}.run(depth+1);box{u,v,m,y}.run(depth+1);}
 }
};
int main(){
 for(ambient=3;ambient<=5;ambient++){
   nodes=0;leaves=0;for(I& x:via)x=0;
   box{6981000,S,100000,(S+ambient-1)/ambient}.run();
   cout<<"dimension "<<ambient<<" nodes "<<nodes<<" leaves "<<leaves<<endl;
   for(I x:via)cout<<x<<" ";
   cout<<endl;
 }
}
