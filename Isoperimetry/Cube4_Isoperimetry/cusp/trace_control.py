"""Integer certificate for the trace endpoint estimate."""
from math import isqrt
from collections import Counter
S=3*10**12
PI=31415926*S//10000000
def J2(x):
    return min(S,isqrt(PI*min(x,S-x)))


def cost(a, b, n, J=J2):
    """Lower bound for S times D(a/S,b/S), with n mesh intervals."""
    if a >= b:
        return 0
    A, B = J(a)+1, J(b)+1
    p, l, t = a, J(a), 0
    est = 0
    for i in range(1, n+1):
        # The quadratic mesh gives extra points near both endpoints.
        if 2*i <= n:
            q = a + (b-a)*2*i*i // (n*n)
        else:
            q = b - (b-a)*2*(n-i)**2 // (n*n)
        r = J(q)
        # e/h is an upper bound for the chord-to-profile ratio at q.
        h = r*(b-a)
        e = (b-q)*A + (q-a)*B
        u = 0 if h <= e else isqrt((h*h-e*e)*S*S) // h
        # Weighted concavity of sqrt(1-ratio^2) on this mesh interval.
        m, M = min(l, r), max(l, r)+1
        est += (q-p)*(min(t, u) + abs(t-u)*m // (2*M))
        p, l, t = q, r, u
    return est // S


def verify():
    todo=[(0,S//2,0,675*S//1000,0)]
    stats=Counter()
    while todo:
        x,y,z,w,d=todo.pop()
        if x+z>2*S//3 or max(y,w)<=S//100000:continue
        y=min(y,2*S//3-z)
        w=min(w,2*S//3-x)
        den=S-x-z
        # For thresholds 7g^2, 8g^2 and 9g^2, maximize g over
        # the union of the three possible failure regions.
        G=max(min(limit*S//1000,isqrt((7*y+2*w)*S//(2*coef))+1)
              for limit,coef in ((30,7),(35,8),(40,9)))
        def L(t):return ((S-z-t)*J2(x)+(t-x)*J2(z))//den
        # Minimum of L(u)-g for 0<=g<=G, .325+g/.97<=u<=.5
        gap=min(L(325*S//1000),L(S//2)-G,L(325*S//1000+100*G//97)-G-3)-S-6
        good=False
        for m in [4,8,16,32,64,128,256,512,1024,2048]:
            D=cost(y,S-w,m,J2)
            if 6*S*(gap+D)+max(S-3*D,0)**2>0:
                good=True
                stats[m]+=1
                break
            if m**3*max(y-x,w-z)**2>=2*S**2:break
        if good:continue
        if d>=55:raise RuntimeError(x/S,y/S,z/S,w/S,G/S,gap/S,D/S)
        if y-x>w-z:
            t=(x+y)//2
            todo.extend([(x,t,z,w,d+1),(t,y,z,w,d+1)])
        else:
            t=(z+w)//2
            todo.extend([(x,y,z,t,d+1),(x,y,t,w,d+1)])
    print(stats,sum(stats.values()))
if __name__=='__main__':verify()
