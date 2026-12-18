"""Check the rate-sensitive KL inequalities using the Section 4.5 arithmetic."""
from fractions import Fraction as F
from udcp_upper import M,E,U,N,G,lg,f,TABLE,WIDTH

def psi_lower(w):
    # a=1-12w^2/((w^2-1)(w+2)^2) with w in real units.
    # Round a upward before evaluating F, which is increasing.
    assert 2*U<=w<=2837000
    a=M-(12*w*w*U*U*M)//((w*w-U*U)*(w+2*U)**2)
    assert 0<=a<=M
    return F(lg(w+2*U,U)-lg(w,U)//2-E-f(w,a)-E,M)

def check():
    assert __debug__
    assert lg(2837000,U)+2*E < 1506*M//1000
    assert psi_lower(2837000)>F(144939,100000)
    assert F(753,1000)**2*F(14,10)<F(9,10)**2
    print("Fixed-order constant > 1.44939.")
    slopes=[32,33,36,37,41,35,33,32,30,24,16,0,0]
    assert len(slopes)==len(TABLE)==len(WIDTH)
    result=F(0)
    for m,(ws,_) in enumerate(TABLE):
        slope=F(slopes[m],1000)
        out=[]
        for b,w in enumerate(ws):
            v=F((w-2*U)*(w+U),(w+2*U)*(w-U))
            out.append(psi_lower(w)-slope*(F(b,7)-v))
        result+=F(2*WIDTH[m],N)*(min(out)-slope*F(1,10**5))
    assert (F(753,1000)+3*F(max(slopes),1000))**2*F(14,10)<F(104,100)**2
    print("Averaged constant in units of 10^-9:",int(result*10**9))
    assert result>F(1453314,10**6)
    assert F(145,100)+F(1,10**5)+F(104,100)*F(3163,10**6)<F(1453314,10**6)
    assert F(3163,10**6)**2>F(1,10**5)
    print("Delta > 10^-5 for R <= 1.45.")
if __name__=='__main__':
    check()
