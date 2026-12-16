"""Exact-rational certificates for Exact Gaussian Isoperimetry in Product Spaces.

Run: python cube_calibration_certificate.py
Requires SymPy. All verification decisions use exact rational arithmetic.
Displayed decimal lower bounds are approximate representations only.
Checks Lemma 17.2, Table 1 and the barrier inequalities in Section 17.4,
including the independent rational Mills-ratio bounds.
Does not verify the analytic or BV portions of the paper.
"""
from math import comb, isqrt, factorial
from fractions import Fraction as Fr
import sympy as sp

if not __debug__:
    raise RuntimeError('Run without -O: assertions must be enabled.')

x = sp.symbols('x')
q = 1-x
Q = sp.Rational
# Bernstein coefficients: the first entry of P is 1, the first entry of R is
# 1/3; the entries listed below are all integers divided by 10000.
# beta, lambda_min^2, lambda_max^2, P[1:], R[1:]
DATA = [
 ('0.90', 22, 27, [12852,-4190,12739,1156,102,5044,805],
                    [8539,-4894,9434,-3324,2489,458,447]),
 ('0.93', 27, 30, [13328,-4663,10189,2075,1462,2490],
                    [7543,-3820,6004,-820,979,372]),
 ('0.95', 30, 34, [13328,-4565,10939,1219,2027,2490],
                    [7102,-3453,5819,-924,1028,336]),
 ('0.97', 34, 36, [13330,-4484,11653,346,2702,2462],
                    [6649,-3025,5546,-917,1056,306]),
 ('0.98', 36, 38, [12856,-1849,12134,-879,4014,3176,1928],
                    [6174,-1718,5719,-1561,1931,367,314]),
 ('0.99', 38, 40, [12856,-714,10921,-621,4426,2823,2038],
                    [5836,-845,4635,-989,1740,356,297]),
 ('1', 40, None, [12221,5143,6785,2966,5252,2550,2901,2769,2277],
                    [4997,2156,2393,1000,1842,441,829,446,256]),
]
ETA = Q(1,100)

def poly(expr):
    return sp.Poly(expr, x, domain=sp.QQ)

def from_bernstein(co):
    n = len(co)-1
    return poly(sum(c*comb(n,i)*x**i*q**(n-i) for i,c in enumerate(co)))

def to_bernstein(p):
    n = p.degree()
    return [sum(p.nth(i)*Q(comb(k,i),comb(n,i)) for i in range(k+1))
            for k in range(n+1)]

def half(b):
    left, right = [b[0]], [b[-1]]
    while len(b)>1:
        b = [(u+v)/2 for u,v in zip(b,b[1:])]
        left.append(b[0]); right.append(b[-1])
    return left,right[::-1]

def positivity(p):
    # Convex-hull property of Bernstein polynomials. Each subdivision is
    # exact de Casteljau at 1/2.  All comparisons are rational.
    def visit(b,depth):
        if min(b)>0:
            return min(b),depth
        assert depth<10, 'Bernstein positivity not certified'
        l,r=half(b)
        a,d1=visit(l,depth+1); c,d2=visit(r,depth+1)
        return min(a,c),max(d1,d2)
    return visit(to_bernstein(p),0)

for beta_str, lo, hi, pc, rc in DATA:
    beta=Q(beta_str)
    P=from_bernstein([Q(1)]+[Q(c,10000) for c in pc])
    R=from_bernstein([Q(1,3)]+[Q(c,10000) for c in rc])
    J=poly((1-3*x)*P.as_expr()+x*q*P.diff().as_expr())
    H=poly(3*R.as_expr()+2*x*R.diff().as_expr())
    S=P-J**2
    N=4*S*R-poly(q)*(S*H**2+(P-J*H)**2)
    s_lb,s_dep=positivity(S.exquo(poly(x)))
    results=[('S/x',s_lb,s_dep)]
    # The final certificate is valid for every lambda^2 >= 40 because N>0.
    if hi is None:
        n_lb,n_dep=positivity(N.exquo(poly(x)))
        results.append(('N/x',n_lb,n_dep))
    for l2 in ([lo] if hi is None else [lo,hi]):
        D=l2*poly(x)*N-4*S*(poly(beta**2-q**3*P.as_expr())+poly(ETA*x))
        D0=D.exquo(poly(x**(2 if beta==1 else 1)))
        lb,dep=positivity(D0)
        results.append((f'D({l2})/x^{2 if beta==1 else 1}',lb,dep))
    # These decimals are only display of exact certified lower bounds.
    print(f'beta={beta_str}: '+', '.join(f'{name}: lower bound ~ {float(lb):.8g} (depth {dep})'
                                        for name,lb,dep in results))

print('PASS: all polynomial calibration certificates.')

# Check the finite sequence of Gaussian volume barriers using only rational
# bounds.  d0=sqrt(2/pi)>79772/100000 follows from pi<22/7 and squaring.
assert Fr(79772,100000)**2 < Fr(7,11)
BARRIERS = [
 (Fr(79772,100000), Fr('0.90'),22,'5.88','6.22'),
 (Fr('0.90'), Fr('0.93'),27,'6.22','6.28'),
 (Fr('0.93'), Fr('0.95'),30,'6.28','6.33'),
 (Fr('0.95'), Fr('0.97'),34,'6.33','6.41'),
 (Fr('0.97'), Fr('0.98'),36,'6.41','6.45'),
 (Fr('0.98'), Fr('0.99'),38,'6.45','6.50'),
 (Fr('0.99'), Fr(1),40,'6.50','6.57'),
]

# Check the order and consistency of the two data tables.
assert len(DATA) == len(BARRIERS) == 7
for i, ((beta_s, lo, hi, pc, rc), (d, beta, l2, zb, za)) in enumerate(zip(DATA, BARRIERS)):
    assert Fr(beta_s) == beta and lo == l2
    assert 0 < d <= beta <= 1 and 0 < Fr(zb) < Fr(za)
    if i + 1 < len(DATA):
        assert hi == DATA[i+1][1]
        assert beta == BARRIERS[i+1][0] and Fr(za) == Fr(BARRIERS[i+1][3])
    else:
        assert hi is None and beta == 1 and Fr(za) == Fr('6.57')

def sqrt_bounds(n):
    den=10**9
    k=isqrt(n*den**2)
    return Fr(k,den),Fr(k+1,den)

def mills(z):
    # m(z)=integral_0^infty exp(-zt-t^2/2) dt.
    # Taylor polynomial in t^2/2 of even order is an upper bound;
    # one more (odd) term is a lower bound. Integrate termwise.
    term=1/z
    upper=term
    for j in range(1,7):
        term *= -Fr(2*j-1,1)/(z*z)
        upper+=term
    lower=upper+term*(-Fr(13,1)/(z*z))
    return lower,upper

def exp_minus_upper(t):
    # exp(t) >= its positive degree-16 Taylor polynomial.
    return 1/sum(t**j/factorial(j) for j in range(17))

for d,beta,l2,zb_s,za_s in BARRIERS:
    zb,za=Fr(zb_s),Fr(za_s)
    lo,hi=sqrt_bounds(l2)
    mb_lo,mb_hi=mills(zb)
    ma_lo,ma_hi=mills(za)
    assert beta*zb>hi
    left=d-hi*mb_hi
    right=exp_minus_upper((za*za-zb*zb)/2)*(beta-lo*ma_lo)
    assert beta-lo*ma_lo>0
    assert left>right
    print(f'barrier beta={float(beta):.2f}, z_b={zb_s}, z_a={za_s}: '
          f'certified normalized gap lower bound ~ {float(left-right):.8g}')
print('PASS: all seven Taylor/Mills-ratio barrier certificates.')

# Independent barrier check in Section 17.4: the rational Mills-ratio
# bounds follow from differentiating phi(z) r(z) - Phi(-z).  Verify the
# two derivative identities symbolically over QQ, then use exact rational
# arithmetic at each barrier, with the degree-11 exponential bound.
z = sp.symbols('z', positive=True)
r_lower = (z**3 + 5*z)/(z**4 + 6*z**2 + 3)
r_upper = (z**2 + 2)/(z**3 + 3*z)
assert sp.cancel(sp.diff(r_lower,z)-z*r_lower+1
                 - 24/(z**4+6*z**2+3)**2) == 0
assert sp.cancel(sp.diff(r_upper,z)-z*r_upper+1
                 + 6/(z**3+3*z)**2) == 0
# Both denominators are positive for z>0. The two functions
# phi(z)r(z)-Phi(-z) vanish at infinity, so the derivative signs imply
# r_lower <= m <= r_upper, respectively, as explained in the paper.
def rational_mills(z):
    assert z > 0
    return ((z**3+5*z)/(z**4+6*z**2+3),
            (z**2+2)/(z**3+3*z))

for d,beta,l2,zb_s,za_s in BARRIERS:
    zb,za=Fr(zb_s),Fr(za_s)
    lo,hi=sqrt_bounds(l2)
    _, mb_hi=rational_mills(zb)
    ma_lo, _=rational_mills(za)
    w=(za*za-zb*zb)/2
    exp_bound=1/sum(w**j/factorial(j) for j in range(12))
    assert beta*zb > hi
    assert beta-lo*ma_lo > 0
    gap=d-hi*mb_hi-exp_bound*(beta-lo*ma_lo)
    assert gap > 0
    print(f'independent barrier beta={float(beta):.2f}, z_b={zb_s}, z_a={za_s}: '
          f'certified normalized gap lower bound ~ {float(gap):.8g}')
print('PASS: all seven independent rational Mills-ratio barrier certificates.')
print('PASS: all polynomial and Gaussian barrier certificates.')
