"""One-sided integral of the positive curvature, in integer arithmetic."""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from math import factorial

N = 1024
S = 10**160
D = 10**26
norm = 39894228040143267793994605
degree = 80
series = [(-1)**k*S//(2**k*factorial(k)) for k in range(degree+1)]
primitive = [a//(2*k+1) for k,a in enumerate(series)]

def poly(x,coef):
    lo = hi = 0
    for k in range(degree,-1,-1):
        hi = hi*x*x//(N*N)+coef[k]+2
        if k < degree:
            lo = lo*x*x//(N*N)+coef[k]
    return lo,hi

def normal(x):
    lo,hi = poly(x,series)
    f = lo*norm*D//(S*10**26)
    F = hi*(norm+1)*D//(S*10**26)+1
    lo,hi = poly(x,primitive)
    p = D//2 - hi*(norm+1)*x*D//(N*S*10**26)-1
    P = D//2 - lo*norm*x*D//(N*S*10**26)
    assert 0<f<=F and 0<p<=P<=D//2
    return f,F,p,P

def check():
    total = 0
    f,F,p,P = normal(0)
    for i in range(5*N):
        g,G,q,Q = normal(i+1)
        d = max(0, f*D//P - F*D//(D-P) - 1 - (i+1)*D//N)
        w = 2*(d*d//D+g*g*D//(P*(D-P)))
        if i < 3*N: assert w >= 13*D//100
        total += max(0,13*D//100-w)*F//(D-P)+1
        f,F,p,P = g,G,q,Q
    upper = total//N+1+(13*P*D)//(100*(D-P))+1
    print("Positive curvature integral at most",upper,"/",D)
    assert upper*10**9 < 3290*D

if __name__ == "__main__":
    check()
