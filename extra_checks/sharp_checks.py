"""Sharpness checks for paper A (JNT version). Exact integer/Fraction arithmetic.
A: least period of the threshold-b borrow indicator is p^(b+l-1) (Lemma finite-borrow-cutoff sharpened).
B: floor identity (Lemma c2:floor) at m=2 and m=6..; and whether it fails for m=0 mod 4 / odd m.
C: prefix deficit vs min{r a, (m-1) a, (P-r)(1-a)}; tightness counts.
D: sup over k>1 of alpha_p(p^a k)/Phi_p(k-1) versus alpha_p(p^a).
E: union-over-primes deficit extrema for small m (one joint period).
"""
import math
from fractions import Fraction as Fr
from delta_scan import factor, digits, alpha_p

def lp(x,p):
    c=0
    while x: c+=1; x//=p
    return c

def borrows(x,y,p):
    # number of borrows in x-y base p; inf if x<y
    if x<y: return math.inf
    c=0; b=0
    while x or y or b:
        dx=x%p; dy=y%p+b
        if dx<dy: b=1; c+=1
        else: b=0
        x//=p; y//=p
    return c

def least_period(seq):
    n=len(seq)
    for q in sorted(d for d in range(1,n+1) if n%d==0):
        if all(seq[i]==seq[(i+q)%n] for i in range(n)): return q
    return n

fails=0
# ---- A
cntA=0
for m in range(2,200):
    for p,a in factor(m).items():
        l=lp(m-1,p)
        for b in range(1,a+1):
            P=p**(a+l-1)
            if P>3*10**5: continue
            seq=[borrows(v,m-1,p)>=b for v in range(P)]
            lpq=least_period(seq); cntA+=1
            if lpq!=p**(b+l-1): fails+=1; print("A fail",m,p,a,b,lpq)
print("A: threshold-b indicator least period = p^(b+l-1):",cntA,"cases")

# ---- B
def S(m,i):
    L=m.bit_length(); s=0
    for j in range(L):
        if (m>>j)&1:
            suf=m%(2**(j+1)); z=suf.bit_length()-bin(suf).count('1')
            s+=2**j*(i//2**(z-(1 if j==1 else 0)))
    return s
def D(m,i):
    L=m.bit_length(); zs=[k for k in range(L) if not ((m-1)>>k)&1]
    return sum(2**zs[j]*((i>>j)&1) for j in range(len(zs))), len(zs)
cntB=0
for m in range(2,4097,4):
    L=m.bit_length()
    for i in range(2**(m.bit_length()-bin(m).count('1')+2)):
        d,z=D(m,i); cntB+=1
        if S(m,i)!=d+2**L*(i//2**z): fails+=1; print("B fail",m,i); break
print("B: floor identity for m=2 mod 4, 2<=m<=4096 incl. m=2:",cntB,"cases")
d2=[(S(2,i),D(2,i)[0]+4*(i//2)) for i in range(16)]; print("   m=2 sample (S,D+4floor):",d2[:6])

# ---- C
cntC=0; tight={'r':0,'m':0,'P':0}; strict_gain=0
for m in range(2,151):
    for p,a in factor(m).items():
        l=lp(m-1,p); P=p**(a+l-1)
        if P>2*10**5: continue
        al=alpha_p(m,p,a,exact=True)
        W=0
        for y in range(1,P+1):
            if borrows(y-1,m-1,p)<a: W+=1
            r=y%P; dfc=y*al-W
            b3=min(r*al,(m-1)*al,(P-r)*(1-al)); b2=min(r*al,(P-r)*(1-al))
            cntC+=1
            if not (0<=dfc<=b3): fails+=1; print("C fail",m,p,y)
            if b3<b2: strict_gain+=1
            if dfc==b3 and r:
                if b3==r*al: tight['r']+=1
                elif b3==(m-1)*al: tight['m']+=1
                else: tight['P']+=1
print("C: deficit <= min{r a,(m-1)a,(P-r)(1-a)}:",cntC,"prefixes; new bound strictly smaller at",strict_gain,"; tight counts",tight)

# ---- D
print("D: sup_{k>1} alpha_p(p^a k)/Phi_p(k-1) vs alpha_p(p^a)")
def Phi(w,p): return math.prod((Fr(p*p-(p-1)*d,p*p) for d in digits(w,p)),start=Fr(1))
for p in (2,3,5):
    for a in (1,2,3):
        aa=alpha_p(p**a,p,a,exact=True); best=Fr(0); kb=None
        K=3000 if p==2 else 1500
        for k in range(2,K):
            if k%p==0: continue
            r=alpha_p(p**a*k,p,a,exact=True)/Phi(k-1,p)
            if r>best: best,kb=r,k
        print("   p=%d a=%d alpha(p^a)=%.6f sup_{1<k<%d}=%.6f at k=%d"%(p,a,aa,K,best,kb))

# ---- E
print("E: union-over-primes deficit y*alpha(m)-#failures in [y], one joint period")
def is_fail(n,m,f):
    return any(borrows(n-1,m-1,p)<a for p,a in f.items())
for m in (6,10,12,15,30):
    f=factor(m); P=1
    for p,a in f.items(): P*=p**(a+lp(m-1,p)-1)
    al=1-math.prod((1-alpha_p(m,p,a,exact=True) for p,a in f.items()),start=Fr(1))
    W=0; mn=(Fr(10**9),0); mx=(Fr(-10**9),0)
    for y in range(1,P+1):
        W+=is_fail(y,m,f); d=y*al-W
        if d<mn[0]: mn=(d,y)
        if d>mx[0]: mx=(d,y)
    print("   m=%d P=%d alpha=%s min deficit %s (%.4f) at y=%d; max %s (%.4f) at y=%d; (m-1)alpha=%.4f"%(m,P,al,mn[0],float(mn[0]),mn[1],mx[0],float(mx[0]),mx[1],float((m-1)*al)))
print("TOTAL FAILURES",fails)
