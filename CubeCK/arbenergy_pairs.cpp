// g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all fnew_pairs.cpp -o pairs
#if defined(NDEBUG)
#error "Keep assertions enabled"
#endif
#include <cassert>
#include <cstdio>
#include <algorithm>
#include <cstdint>
using I=std::int64_t;
using W=__int128;
using std::max;using std::min;
constexpr I U=10000000000LL;
struct R{
 I a,b;
 constexpr R(I l,I r):a(l),b(r){}
 constexpr R(I x):a(x*U),b(x*U){}
};
R c(I x){return {x*(U/10000),x*(U/10000)};}
R operator+(R x,R y){return {x.a+y.a,x.b+y.b};}
R operator-(R x,R y){return {x.a-y.b,x.b-y.a};}
I narrow(W v){assert(v>-W(U)*100000000&&v<W(U)*100000000);return I(v);}
R operator*(R x,R y){
 W a=W(x.a)*y.a,b=W(x.a)*y.b,c=W(x.b)*y.a,d=W(x.b)*y.b;
 return {narrow(min(min(a,b),min(c,d))/U)-1,narrow(max(max(a,b),max(c,d))/U)+1};
}
R operator/(R x,R y){
 assert(y.a>0);
 return {narrow(W(x.a)*U/(x.a<0?y.a:y.b))-1,narrow(W(x.b)*U/(x.b>0?y.a:y.b))+1};
}
R sq(R x){
 W a=W(x.a)*x.a,b=W(x.b)*x.b;
 return {x.a<=0&&x.b>=0?0:narrow(min(a,b)/U),narrow(max(a,b)/U)+1};
}
const R pi(31415926535LL,31415926536LL),K=8/sq(pi);
R trig(R x,bool sinc){
 // sinc(pi x) or cosine(pi x). |x| <= 2.0001
 assert(x.a>=-20001*(U/10000)&&x.b<=20001*(U/10000));
 R z=sq(pi*x/4),s=1,t=1,v=1,w=1;
 for(int i=1;i<=9;i++){
  w=w*z/((2*i-1)*(2*i));v=i%2?v-w:v+w;
  if(sinc){t=t*z/((2*i)*(2*i+1));s=i%2?s-t:s+t;}
 }
 s=s+R(-1,1);v=v+R(-1,1);
 for(int i=0;i<2;i++){
  if(sinc){s=s*v;s.a=max(s.a,-U);s.b=min(s.b,U);}
  v=2*sq(v)-1;
  v.a=max(v.a,-U);v.b=min(v.b,U);
 }
 return sinc?s:v;
}
R P(R T,R x2,R d,R b){
 // Upper bound on sup_r (2rT-d r^2-b x^2 r^4).
 assert(d.a>0);
 R a=sq(T),u=b*x2;
 I l=0,h=10*U;
 for(int i=0;i<18;i++){
  I m=(l+h)/2;R z(m,m);
  if((z*sq(d+2*u*z)).a<a.b)l=m;else h=m;
 }
 R z(l,l);return a/(d+2*u*z)+u*sq(z);
}
struct Spec{I q,u,r,h9,h17,h25,T;};
struct Duel{I lo,hi,b,bg,a,h;};
constexpr Spec rows[]={{5680,2920,1150,1390,890,390,7842},
                        {5740,2980,1180,1550,1080,490,7821},
                        {5760,3010,1200,1660,1220,580,7804}};
constexpr Duel params[]={{300,340,16000,120000,900,2260},
                         {340,440,13000,90000,800,2570},
                         {440,670,8500,60000,600,3180},
                         {670,1000,5000,20000,300,3880}};
int boxes=0;
void test(Spec s,Duel a,R x,R y){
 R q=c(s.q),u=c(s.u),r=c(s.r),l=c(s.h9),m=c(s.h17),n=c(s.h25),T=c(s.T);
 R p=c(a.hi),b=c(a.b),bg=c(a.bg),alpha=c(a.a),h=c(a.h);
 assert(sq(h).a>=(c(15000)*p).b);
 R d=1-3*b*p,dg=1-3*bg*p*h,F=1-(1-u)*sq(alpha)/(2*m);
 R mu=c(8800),nu=c(7300);
 R z=1-y,e=x*z,o=x*y,w=1-2*y,X=sq(x);
 auto G=[&](int k){
  return sq(k*pi)/16*(sq(trig(k*x/4,true))+sq(w*trig(k*x*w/4,true)));
 };
 R g=G(1),gg=G(3),ggg=G(5);
 g.a=max(g.a,I(0)); gg.a=max(gg.a,I(0)); ggg.a=max(ggg.a,I(0));
 R j=sq(pi)/4*x*z*y*trig(e/2,true)*trig(o/2,true);
 R v=y*(1-alpha*trig(2*e,false)*trig(2*o,true));
 R S=(1-u)/F*P(v,X,d,b)+u*sq(y)+q*sq(z)
       +K*((q-r)*P(j,X,dg,bg)+r*sq(j)+u*X*sq(g))
       +2*mu*l*K/9*gg+2*nu*n*K/25*ggg;
 bool ok=g.a>0;
 for(R p0:{c(a.lo),p}){
  R C=K*sq(1-p0)+(2*r*q/(q-2*r)-K*u)*sq(p0)-l*K/9*(2*mu-sq(mu))-n*K/25*(2*nu-sq(nu));
  ok=ok&&((T-C)*g-p0*S).a>0;
 }
 if(ok){boxes++;return;}
 if(x.b-x.a<=2&&y.b-y.a<=2){
   printf("Failure p %lld x %.10f y %.10f\n",(long long)a.lo,double(x.a)/U,double(y.a)/U);fflush(stdout);assert(false);
 }
 if(x.b-x.a>=y.b-y.a){
  I mid=(x.a+x.b)/2;test(s,a,{x.a,mid},y);test(s,a,{mid,x.b},y);
 }else{
  I mid=(y.a+y.b)/2;test(s,a,x,{y.a,mid});test(s,a,x,{mid,y.b});
 }
}
int main(){
 for(auto s:rows)for(auto a:params){
  boxes=0;test(s,a,{0,U},{0,U});
  printf("Spectral pair T=%d pmin=%d (/10000), %d boxes\n",int(s.T),int(a.lo),boxes);fflush(stdout);
 }
 return 0;
}
