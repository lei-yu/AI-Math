#include "layers.hpp"
int main(int argc,char**argv){
 assert(argc==6);
 int fam=atoi(argv[1]),k=atoi(argv[2]),w=atoi(argv[3]),n=atoi(argv[4]);
 assert(w>0&&w<=100000&&n>=8&&n<=2000);
 Layer3 layer;layer.setup(fam,k,"p3/");
 ofstream g(argv[5]);g<<layer.a<<" "<<layer.b<<" "<<w<<" "<<n<<"\n";
 for(int i=1;i<=w;i++){
  I L=Q*(i-1)/w,M=Q*i/w;
  I q=layer.at(0,M);
  I D=layer.integral(0,0,L,M,0,q,n);
  g<<M<<" "<<q<<" "<<D<<"\n";
 }
 assert(g);
}
