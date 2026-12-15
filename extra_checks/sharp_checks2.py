"""(F) equality set of the three-term prefix bound; (G) delta(m) ranking up to N, exact at the minima."""
import sys
from fractions import Fraction as Fr
from delta_scan import factor, alpha_p, delta
from sharp_checks_lib import borrows, lp
bad=0; tot=0; eq=0
for m in range(2,151):
    for p,a in factor(m).items():
        l=lp(m-1,p); P=p**(a+l-1)
        if P>2*10**5: continue
        al=alpha_p(m,p,a,exact=True); W=0
        for y in range(1,P+1):
            if borrows(y-1,m-1,p)<a: W+=1
            r=y%P; d=y*al-W; b=min(r*al,(m-1)*al,(P-r)*(1-al)); tot+=1
            iseq=(d==b); pred=(r<m) or (r==P-1)
            eq+=iseq
            if iseq!=pred: bad+=1; print("F mismatch",m,p,y,r,P)
print("F: equality in three-term bound iff r_y<m or r_y=P-1:",tot,"prefixes,",eq,"equalities,",bad,"mismatches")
N=int(sys.argv[1])
vals=sorted((delta(m),m) for m in range(3,N+1))
print("G: 3<=m<=%d, eight smallest delta (float), exact value:"%N)
for v,m in vals[:8]: print("   m=%d delta=%s=%.6f"%(m,delta(m,True),v))
