"""A uniform KL gap for the endpoint-randomized test. Uses exact fractions."""
from fractions import Fraction as F
from udcp_endpoints import W_ENDPOINTS,M,lg,U,E,SUB

def check():
    assert __debug__ and SUB==4 and len(W_ENDPOINTS)==61
    assert all(len(row)==8 and min(row)>=2*U and max(row)<=3*U
               for row in W_ENDPOINTS)
    total=0
    for j in range(12):
        for b in range(4):
            k=5*j+b
            a,d=W_ENDPOINTS[k:k+2]
            total+=min(max(0,abs(lg(x,U)//2-lg(y,U)//2)-2*E)**2
                       for x,y in zip(a,d))
    gap=F(38,1000)*F(2,192)*F(1,6)*F(total,M*M)
    assert gap>F(43,10**10)
    print("Endpoint divergence lower bound in units of 10^-12:",int(gap*10**12))
    upper=F(1457678324239,10**12)-F(43,10**10)*F(18000000,26224273)
    assert upper<F(1457678321288,10**12)
    print("Final upper bound < 1.457678321288")
if __name__=='__main__':
    check()
