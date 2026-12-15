import sys
from delta_scan import factor, alpha_p
N=int(sys.argv[1])
best=[]; maxsum=(0,0); minprod=(9,0)
for m in range(3,N+1):
    f=factor(m)
    al={p:alpha_p(m,p,a) for p,a in f.items()}
    d=1.0; s=0.0
    for p in al: d*=1-al[p]; s+=al[p]
    if s>maxsum[0]: maxsum=(s,m)
    if d<minprod[0]-1e-15: minprod=(d,m)
    if d<0.6: best.append((m,d))
print("N",N,"min delta m>=3",minprod,"max sum alpha_p m>=3",maxsum)
print("m>=3 with delta<0.6:",best)
