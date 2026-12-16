"""Two rigorous heat-flow bounds. Python 3, mpmath 1.3.0, assertions enabled."""
from functools import lru_cache
from math import factorial
from mpmath import iv

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
iv.dps = 40
R, pi, exp, ln, sqrt = iv.mpf, iv.pi, iv.exp, iv.ln, iv.sqrt
K, d = R('9.84'), R('.0865')
N = 4096
scale, order = 10**330, 160
# Integrated Taylor coefficients of exp(-x*x/2).
coeff = [(-1)**i*scale//(2**i*factorial(i)*(2*i+1)) for i in range(order+1)]
norm = 1/sqrt(2*pi)

@lru_cache(None)
def Q(j):
    """Normal upper tail at j/N, for 0 <= j <= 7N."""
    assert 0 <= j <= 7*N
    lo = hi = 0
    for i in range(order, -1, -1):
        hi = coeff[i] + 2 + (hi*j*j)//(N*N)
        if i < order:
            lo = coeff[i] + (lo*j*j)//(N*N)
    assert 0 < lo <= hi
    return R('.5') - norm*(R(j)/N)*R([lo, hi])/scale

def tail_moments(j):
    v = R(j)/N
    p, q = norm*exp(-v*v/2), Q(j)
    return p-v*q, ((1+v*v)*q-v*p)/2

def certify(t, entropy):
    sigma = sqrt(2*t)/pi
    lam = K*t/(pi*pi)
    b = d/sigma
    # The normal integrals need only be evaluated at grid points.
    # Raise the hinge of the drift, lower the hinge in the volume weight.
    m = int((N*b).a)
    assert R(m)/N <= b and b <= R(m+1)/N
    b_hi, b_lo = m+1, m
    factor = lam*exp(-lam)
    total = R(0)
    for i in range(1, 5*N+1):
        a, c = 2*b_hi-i, 2*b_hi+i
        ell = max(a, i)
        C, D = tail_moments(ell)
        _, Dc = tail_moments(c)
        w = Q(i) + factor*((R(max(i-b_hi, 0))/N)**2*Q(i)/2
                            + (D + R(ell-a)/N*C - Dc)/4)
        assert w > 0 and w < R('.5')
        j = exp(-lam*(R(max(i-b_lo, 0))/N)**2)
        value = -w*ln(w)-(1-w)*ln(1-w) if entropy else 4*w*(1-w)
        total += value*j
    return (ln(R(2)) if entropy else 1)-2*sigma*total/N

if __name__ == '__main__':
    j0 = certify(R('.061'), True)
    print('Upper bound for J(.061)',j0,flush=True)
    assert j0 < R('.49378')
    q0 = certify(R('.105'), False)
    print('Upper bound for Q(.105)',q0,flush=True)
    assert q0 < R('.67361')
    print('Both comparisons passed.')
