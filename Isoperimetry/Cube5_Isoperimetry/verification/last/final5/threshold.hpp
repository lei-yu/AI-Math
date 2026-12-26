#ifdef NDEBUG
#error "Enable assertions"
#endif
constexpr long long K=100000;
constexpr long long qrows[][5]={
 {456,460,27,112,11000},
 {460,465,21,125,8500},
 {465,470,16,138,9300},
 {470,475,14,150,8500},
 {475,480,11,170,8000},
 {480,485,8,187,7600},
 {485,490,6,198,6900},
 {490,495,5,209,6500},
 {495,500,3,221,6000}
};
long long boundR(long long t,long long l0){
  if(t>445)return 0;if(t>435)return (l0==11000||l0==8500||l0==9300)?120000:0;if(t>410)return l0>=8000?200000:0;long long w=400-t;
  return std::max(0LL,(l0*100+w*(w<0?15500:18200)+std::max(0LL,w-35)*1500));
}
