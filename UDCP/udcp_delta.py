"""Uniform lower bound for the specific divergence of Corollary 5.2.
Requires the original table, node probabilities and integer logarithms.
The input constants are exact rationals. No optimization is used.
"""
from fractions import Fraction as F
from udcp_upper import TABLE, X, U, M, E, G, lg

def response(w):
    return F((w-2*U)*(w+U),(w+2*U)*(w-U))

def check():
    assert __debug__ and G==500 and len(X)==501
    assert all(2*U<=w<=3*U for ws,_ in TABLE for w in ws)
    for ws,_ in TABLE[:10]:
        for b,w in enumerate(ws):
            assert response(w)+F(45,100)*F(b,7)>=F(237,1000)
    print("All 80 response inequalities verified.")
    # A,B are in hundredths of a micro-unit.
    total=F(0)
    for row,A,B,cap in [(6,274,316,F(140,100)), (9,243,284,F(161,100))]:
        ws=TABLE[row][0]
        assert all(213*U<=100*w<=284*U and response(w)>=F(87,1000)
                   for w in ws)
        theta=[lg(w,U)//2 for w in ws]
        assert min(abs(t-theta[0])-2*E for t in theta[1:])*10000>=84*M
        for x in X:
            y=min(7*M,max(0,7*x))
            if 20*y<=M:
                continue
            b=min(6,y//M)
            r=y-b*M
            low=max(0,abs(theta[b+1]-theta[b])-2*E)
            # Lower variance at this node is r*(M-r)*low**2 / M**4.
            assert 10**8*r*(M-r)*low**2 >= M**3*(A*M-B*(x-E))
        print("Row",row,"verified at all",len(X),"nodes.")
        # With Delta < 10^-9 the integrated error is below 1/10000.
        u=F(row+1,48)
        assert 9*2*u*F(14,10)*F(1,10**9)<F(1,10000)**2
        assert 1+2*(u*(F(1458,1000)-F(32,100))+F(1,10000))/(1-u)<cap
        total+=(2*A-B*cap)*F(1,10**8)*F(1,48)
    assert F(95,100)*F(2,1000)**2>F(274,10**8)
    assert F(64,10000)**2*(F(7,100)-F(1,100000))>F(274,10**8)
    assert F(2,100)*F(6,1000)**2/F(14,10)>F(98,100)*F(4,100)*F(274,10**8)
    forced=F(98,100)*F(4,100)*total
    assert forced>F(1,10**9)
    print("Under Delta < 10^-9 the lower bound would be",forced)
    print("Uniform conclusion: Delta >= 10^-9.")
    cap=F(1457822219752,10**12)-F(1,10**9)*F(18000000,26224273)
    assert cap<F(1457822219066,10**12)
    print("Sum rate from Corollary 5.2 alone < 1.457822219066")
if __name__=='__main__':
    check()
