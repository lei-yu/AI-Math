"""Elementary fixed-point enclosures for an independent run of the Python checks.
All endpoints are integers in units of 10^-45. Floating point is used only for
display. The dps settings in the original programs are ignored.
"""
from fractions import Fraction
from math import isqrt, factorial
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions required")
U = 10**45

def raw(l, h):
    assert type(l) is int and type(h) is int and l <= h
    v = object.__new__(Interval)
    v.l, v.h = l, h
    return v

def R(x):
    if type(x) is Interval:
        return x
    if type(x) is int:
        return raw(x*U, x*U)
    if isinstance(x, (tuple, list)):
        a,b = x
        return raw(R(a).l, R(b).h)
    assert type(x) in (str, Fraction)
    t = Fraction(x)*U
    return raw(t.numerator//t.denominator, -((-t.numerator)//t.denominator))

class Interval:
    __slots__ = ('l','h')
    @property
    def a(self):
        return raw(self.l,self.l)
    @property
    def b(self):
        return raw(self.h,self.h)
    def __repr__(self):
        def fmt(x):
            return ('-' if x<0 else '') + str(abs(x)//U) + '.' + str(abs(x)%U).zfill(45)
        return '[' + fmt(self.l) + ', ' + fmt(self.h) + ']'
    def __int__(self):
        assert self.l == self.h
        return self.h//U if self.h>=0 else -((-self.h)//U)
    def __float__(self):
        assert self.l == self.h
        return self.l/U
    def __lt__(self,x): return self.h<R(x).l
    def __gt__(self,x): return self.l>R(x).h
    def __le__(self,x): return self.h<=R(x).l
    def __ge__(self,x): return self.l>=R(x).h
    def __neg__(self): return raw(-self.h,-self.l)
    def __abs__(self):
        return raw(max(0,self.l,-self.h),max(self.h,-self.l))
    def __add__(self,x):
        x=R(x)
        return raw(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __sub__(self,x):
        x=R(x)
        return raw(self.l-x.h,self.h-x.l)
    def __rsub__(self,x): return R(x)-self
    def __mul__(self,x):
        if type(x) is int:
            return raw(self.l*x,self.h*x) if x>=0 else raw(self.h*x,self.l*x)
        x=R(x)
        v=(self.l*x.l,self.l*x.h,self.h*x.l,self.h*x.h)
        return raw(min(v)//U,-((-max(v))//U))
    __rmul__=__mul__
    def __truediv__(self,x):
        if type(x) is int and x>0:
            return raw(self.l//x,-((-self.h)//x))
        x=R(x)
        if x.h<0:
            return (-self)/(-x)
        assert x.l>0
        return raw(self.l*U//(x.h if self.l>=0 else x.l),
                   -((-self.h)*U//(x.l if self.h>=0 else x.h)))
    def __rtruediv__(self,x): return R(x)/self
    def __pow__(self,n):
        if type(n) is not int:
            return exp(ln(self)*R(n))
        if n<0: return 1/(self**(-n))
        if n==0: return R(1)
        a=self if n%2 else abs(self)
        d=U**(n-1)
        return raw(a.l**n//d, -((-(a.h**n))//d))

def sqrt(x):
    x=R(x)
    assert x.l>=0
    return raw(isqrt(U*x.l),isqrt(U*x.h)+1)

# Bounds for pi from the alternating series in Machin's identity.
def arctan_inv(q):
    a=sum(Fraction((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(40))
    return R([a,a+Fraction(1,81*q**81)])
pi=16*arctan_inv(5)-4*arctan_inv(239)

# For |x|<=64 the Taylor polynomial through degree 44 at x/64 has
# remainder bounded by 3/45! < 1/U. The error budgets grow under squaring.
assert 3*U<factorial(45)
@lru_cache(16384)
def exp_at(z):
    assert abs(z)<=64*U
    # Nonnegative argument permits unsigned terms and reciprocal for negatives.
    if z<0: return 1/exp_at(-z)
    lo=hi=a=b=U
    for i in range(1,45):
        d=64*U*i
        a=a*z//d
        b=-((-b*z)//d)
        lo+=a
        hi+=b
    return raw(lo,hi+1)**64

def exp(x):
    x=R(x)
    return raw(exp_at(x.l).l,exp_at(x.h).h)

# For 1<=a/b<=2 use the positive series 2 atanh((a-b)/(a+b)).
# After 50 terms the tail is less than 3/(101*3^101).
assert 3*U<101*3**101
def log_ratio(a,b):
    assert b<=a<=2*b and b>0
    m,n=a-b,a+b
    vl=m*U//n
    vh=-((-m*U)//n)
    dl=vl*vl//U
    dh=-((-vh*vh)//U)
    lo=hi=0
    for i in range(1,100,2):
        lo+=2*vl//i
        hi+=-((-2*vh)//i)
        vl=vl*dl//U
        vh=-((-vh*dh)//U)
    return raw(lo,hi+1)
log_two=log_ratio(2,1)
@lru_cache(16384)
def log_at(z):
    assert z>0
    b=U
    k=0
    while z<b:
        z*=2
        k-=1
    while z>2*b:
        b*=2
        k+=1
    return k*log_two+log_ratio(z,b)

def ln(x):
    x=R(x)
    return raw(log_at(x.l).l,log_at(x.h).h)

# Reduce the center by a multiple of pi. At the rounded reduced center
# the Taylor polynomial through degree 61 has error < 2^62/62!.
# The Lipschitz bound 1 covers the interval width and center rounding.
assert U*2**62<factorial(62)
def sin(x):
    x=R(x)
    k=(x.l+x.h+pi.l)//(2*pi.l)
    y=x-k*pi
    j=(y.l+y.h)//2
    assert abs(j)<=2*U
    t=raw(j,j)
    z=-t*t
    val=t
    for i in range(1,31):
        t=t*z/(2*i*(2*i+1))
        val+=t
    e=y.h-j+1
    val+=raw(-e,e)
    return -val if k%2 else val
def cos(x):
    return sin(pi/2-x)

class Arithmetic:
    mpf=staticmethod(R)
    pi=pi
    ln=staticmethod(ln)
    sqrt=staticmethod(sqrt)
    exp=staticmethod(exp)
    sin=staticmethod(sin)
    cos=staticmethod(cos)
iv=Arithmetic()
