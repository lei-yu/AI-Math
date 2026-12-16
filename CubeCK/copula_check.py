"""Exact algebra checks for the continuous-cube noise-stability proof.

This script uses symbolic identities only.  No floating-point computation,
numerical optimization, or numerical inequality is used in the certificate.
The sign of each resulting coefficient is established separately in the text.
"""
import sympy as sp

checks = []

def certify(name, expression):
    residual = sp.factor(sp.cancel(sp.together(expression)))
    assert residual == 0, (name, residual)
    checks.append(name)
    print(f"PASS {name}: exact residual 0")

# I. Four cubic coefficients in the inward-pointing reaction calculation.
p, q, k, s = sp.symbols("p q k s", real=True)
x, y = (p + q) / 2, (p - q) / 2
r = (1 - s) / (1 + s)
delta = k**2 - 1
H = y * k + x
D = x * k + y - r * H
N = (1 + x**2 - r*x*y)*k**2 - (1 + y**2 - r*x*y)
F = (-2*(x*k**3 + y) + N*delta/D - r**2*delta**2/D
     + r*(1-r**2)*H*delta**2/(2*D**2))
polynomial = sp.Poly(sp.cancel(F * D**2 * (1+s)**3), s)
assert polynomial.degree() <= 3
h = p*q
B1 = ((k-1)**2*(k**2+1)*q**3
      + 2*(k+1)**2*p*((k**2-k+1)*h - (k**2-1))
      + 3*(k**2-1)*q*((k**2+1)*h - 2*(k**2-1)))
B2 = ((k+1)**2*(k**2+1)*p**3
      + 3*(k**2-1)*p*((k**2+1)*h - 2*(k**2-1))
      + 2*(k-1)**2*q*((k**2+k+1)*h - (k**2-1)))
expected = [
    -q**2*(k-1)**3*((k**2-1)*p + (k**2+1)*q)/2,
    -(k-1)*B1/2,
    -(k+1)*B2/2,
    -p**2*(k+1)**3*((k**2+1)*p + (k**2-1)*q)/2,
]
for degree, coefficient in enumerate(expected):
    certify(f"cubic coefficient s^{degree}",
            polynomial.nth(degree) - coefficient)

# II. Boundary-distance product used in the smooth compatible initial data.
u, v, ell = sp.symbols("u v ell", real=True)
d = (ell**2-(u+v)**2)*(ell**2-(u-v)**2)/16
D1, D2 = ell**2-u**2+v**2, ell**2+u**2-v**2
certify("d_u", sp.diff(d,u) + u*D1/4)
certify("d_v", sp.diff(d,v) + v*D2/4)
certify("d_uv", sp.diff(d,u,v) + u*v/2)
certify("D1^2 - 16d", D1**2 - 16*d - 4*ell**2*v**2)
certify("D2^2 - 16d", D2**2 - 16*d - 4*ell**2*u**2)

# III. Drift cancellation for w=J_r*r_u.
# Independent symbols denote the indicated partial derivatives of L=log J_r.
R, A, ru, rv = sp.symbols("R A ru rv", real=True)
Lu, Lv, Lr = sp.symbols("Lu Lv Lr", real=True)
Luu, Luv, Lur = sp.symbols("Luu Luv Lur", real=True)
Q, Qu = sp.symbols("Q Qu", real=True)
# A=J_r.  This is (d_t-D*Delta) w divided by D, obtained before cancelling.
before = (
    -A*Lu*(2*Lu*ru + 2*Lv*rv + Lr*(ru**2+rv**2) - R*Q)
    -R*A*(Lu*Q+Qu)
    +2*A*(Luu+Lu**2)*ru
    +2*A*(Luv+Lu*Lv)*rv
    +A*(Lur+Lu*Lr)*(ru**2+rv**2)
)
after = (2*Luu*(A*ru) + 2*Luv*(A*rv)
         +Lur/A*((A*ru)**2+(A*rv)**2) - R*A*Qu)
certify("weighted-gradient PDE drift cancellation", before-after)

print(f"ALL {len(checks)} SYMBOLIC CHECKS PASSED; every residual is exactly zero.")
