"""Rational certificate for the opposite-order entropy bound. Python 3.8+."""
from fractions import Fraction as Q

def log_interval(x, terms=20):
    """Enclose the natural logarithm by an atanh series after scaling."""
    assert x > 0
    def reduced(y):
        assert 1 <= y <= 2
        t = (y - 1) / (y + 1)
        lo = 2 * sum(t ** (2*j+1) / (2*j+1) for j in range(terms))
        hi = lo + 2 * t ** (2*terms+1) / ((2*terms+1)*(1-t*t))
        return lo, hi
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x >= 2:
        x /= 2
        k += 1
    a, b = reduced(x)
    c, d = reduced(Q(2))
    return a + min(k*c,k*d), b + max(k*c,k*d)

def entropy(s):
    """Enclose H(s) in bits for a spin of mean s."""
    x, y = (1-s)/2, (1+s)/2
    a, b = log_interval(x)
    c, d = log_interval(y)
    lo, hi = log_interval(Q(2))
    return (-x*b-y*d)/hi, (-x*a-y*c)/lo

u = Q("0.805543024773")
z = Q("0.13887451217")
assert 0 < z < 1-u < 1
a, b = entropy(u+z)
c, d = entropy(u-z)
e, f = entropy(z)
gap_lo = 1+(a+c)/2-f-(1-z)/2
gap_hi = 1+(b+d)/2-e-(1-z)/2
r_lo, r_hi = entropy(u)
assert Q("1.2461e-12") < gap_lo <= gap_hi < Q("1.2462e-12")
assert Q("1.4601480291382") < 1+r_lo <= 1+r_hi < Q("1.4601480291383")
print("Verified using exact fractions.")
print("1.2461e-12 < gap < 1.2462e-12")
print("1.4601480291382 < 1+H(u) < 1.4601480291383")
