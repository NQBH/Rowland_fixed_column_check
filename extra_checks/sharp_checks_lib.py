import math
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

