"""Open point 1: hunt for delta(m) < 7/12 in structured families (float borrow chain)."""
import math, random
from delta_scan import alpha_p, factor
def primes_upto(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
PR=primes_upto(200000)
def delta_f(f):  # f: dict prime->exp
    m=math.prod(p**a for p,a in f.items()); d=1.0; s=0.0
    for p,a in f.items():
        al=alpha_p(m,p,a); d*=1-al; s+=al
    return d,s,m
best=[]
def rec(tag,f):
    d,s,m=delta_f(f); best.append((d,tag,m,s))
# Giuga numbers: generate candidates by checking known list and verify property
for g in [30,858,1722,66198,2214408306,24423128562,432749205173838,14737133470010574,550843391309130318]:
    f=factor(g) if g<10**12 else None
    if f is None:
        # trial division by PR
        f={}; x=g
        for p in PR:
            while x%p==0: f[p]=f.get(p,0)+1; x//=p
        if x>1: f[x]=f.get(x,0)+1
    ok=all(((g//p)-1)%p==0 for p in f)
    rec("Giuga%s"%("" if ok else "?"),f)
# primorials
f={}
for p in PR[:60]:
    f[p]=1; rec("primorial(%d)"%p,dict(f))
# 2qr, 6r, 12r, 30r, 2^a q^b
for r in PR[2:20000]:
    for base in ({2:1},{2:1,3:1},{2:2,3:1},{2:1,3:1,5:1},{2:2,3:2}):
        if r in base: continue
        g=dict(base); g[r]=1; rec("base*r",g)
for i,q in enumerate(PR[1:1229]):
    for r in PR[i+2:1229]:
        rec("2qr",{2:1,q:1,r:1}); rec("qr",{q:1,r:1})
for a in range(1,12):
    for q in PR[1:300]:
        for b in range(1,4):
            if q**b*2**a<10**15: rec("2^a q^b",{2:a,q:b})
# random smooth squarefree
random.seed(1)
for _ in range(100000):
    k=random.randint(2,9); ps=random.sample(PR[:40],k)
    rec("rand",{p:random.choice([1,1,1,2]) for p in ps})
best.sort()
print("families tested:",len(best))
for d,tag,m,s in best[:15]: print("%.6f sum=%.4f %s m=%d %s"%(d,s,tag,m,factor(m) if m<10**12 else ""))
print("Giuga/primorial values:")
for d,tag,m,s in sorted(best,key=lambda x:x[2]):
    if tag.startswith("Giuga") or tag.startswith("primorial(") and m<10**40: pass
for d,tag,m,s in best:
    if tag.startswith("Giuga"): print("  ",tag,m,"%.6f"%d)
pm=[(m,d) for d,tag,m,s in best if tag.startswith("primorial")]
pm.sort(); print("  primorial deltas (first 12):",["%.4f"%d for m,d in pm[:12]], "last:","%.4f"%pm[-1][1])
