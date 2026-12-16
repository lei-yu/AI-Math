// Supplement for two fixed times. Keep alongside arbenergy_pairs.cpp.
#define main extended_main
#include "arbenergy_pairs.cpp"
#undef main
constexpr Spec fixed[]={{5681,2924,1146,1559,1090,499,7808},
                        {5612,2855,1106,1431,940,412,7818}};
int main(){
 for(auto s:fixed)for(auto a:params){
  boxes=0;test(s,a,{0,U},{0,U});
  printf("Fixed pair T=%d pmin=%d (/10000), %d boxes\n",int(s.T),int(a.lo),boxes);fflush(stdout);
 }
 return 0;
}
