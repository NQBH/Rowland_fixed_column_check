"""Exact local failure densities alpha_p(m) by the borrow chain; scan min delta(m)."""
import sys, math
from fractions import Fraction as Fr

def factor(n):
    f, d = {}, 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d,0)+1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n,0)+1
    return f

def digits(x,p):
    out=[]
    while x: out.append(x%p); x//=p
    return out

def alpha_p(m,p,a,exact=False):
    one = Fr(1) if exact else 1.0
    dist = {(0,0): one}
    for c in digits(m-1,p):
        nd={}
        for (s,cnt),pr in dist.items():
            pb = Fr(min(c+s,p),p) if exact else min(c+s,p)/p
            if pb: nd[(1,min(a,cnt+1))]=nd.get((1,min(a,cnt+1)),0)+pr*pb
            if pb!=1: nd[(0,cnt)]=nd.get((0,cnt),0)+pr*(1-pb)
        dist=nd
    fail = 0*one
    for (s,cnt),pr in dist.items():
        if cnt>=a: continue
        if s==0: fail+=pr
        else:
            # tail: G further borrows, P(G>=g)=p^-g; need cnt+G<a
            fail += pr*(1-(Fr(1,p**(a-cnt)) if exact else p**-(a-cnt)))
    return fail

def delta(m,exact=False):
    d = Fr(1) if exact else 1.0
    for p,a in factor(m).items():
        d *= 1-alpha_p(m,p,a,exact)
    return d

if __name__=="__main__":
    N=int(sys.argv[1])
    vals=[(delta(m),m) for m in range(2,N+1)]
    vals.sort()
    print("smallest 25 delta(m), 2<=m<=%d:"%N)
    for v,m in vals[:25]:
        print(m, factor(m), delta(m,True), "%.6f"%v)
    # composite non-prime-power
    comp=[(v,m) for v,m in vals if len(factor(m))>=2]
    print("smallest with >=2 prime factors:", [(m,"%.6f"%v) for v,m in comp[:10]])
