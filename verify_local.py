"""Reproduce Table SM3. Local density and prefix bounds."""

import math
from fractions import Fraction as Fr

import numpy as np

from reporting import TableReport

report = TableReport(3)

def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def digits(x, p):
    out = []
    while x: out.append(x % p); x //= p
    return out

def lp(x, p):
    c = 0
    while x: c += 1; x //= p
    return c

def Gam(w, p): return math.prod((Fr(p - d, p) for d in digits(w, p)), start=Fr(1))
def Phi(w, p): return math.prod((Fr(p * p - (p - 1) * d, p * p) for d in digits(w, p)), start=Fr(1))
def tau_dist(m, p):
    a = factor(m)[p]; dist = {(0, 0): Fr(1)}
    for c in digits(m - 1, p):
        nd = {}
        for (s, cnt), pr in dist.items():
            pb = Fr(min(c + s, p), p)
            if pb: nd[(1, min(a, cnt + 1))] = nd.get((1, min(a, cnt + 1)), 0) + pr * pb
            if pb != 1: nd[(0, cnt)] = nd.get((0, cnt), 0) + pr * (1 - pb)
        dist = nd
    out = [Fr(0)] * (a + 1)
    for (s, cnt), pr in dist.items():
        if s == 0 or cnt >= a: out[cnt] += pr
        else:
            for g in range(a - cnt): out[cnt + g] += pr * Fr(p - 1, p ** (g + 1))
            out[a] += pr * Fr(1, p ** (a - cnt))
    return a, out

def alpha_p(m, p):
    a, out = tau_dist(m, p); return 1 - out[a]

# ------------------------------------------------ Lemma mean:domination
cases = bad = 0
for m in range(2, 3001):
    for p, a in factor(m).items():
        k = m // p ** a
        al = alpha_p(m, p)
        lo = Fr(1, p ** a) * Gam(k - 1, p)
        up = ((1+Fr(1,p**(2*a-1)))/(p+1)) * Phi(k - 1, p)        
        outer = Fr(1, p) * Phi(k - 1, p)
        cases += 1
        # left equality iff a = 1; middle equality iff k = 1; last equality iff a = 1
        bad += not (lo <= al <= up <= outer and ((al == lo) == (a == 1)) and ((al == up) == (k == 1))
                    and ((up == outer) == (a == 1)))
report.row(1, cases, bad)

# ------------------------------------------------ Prop mean:prefix: monotonicity and Harris
cases = bad = 0
for m in range(2, 301):
    for p, a in factor(m).items():
        if p > 7: continue
        l = lp(m - 1, p); w = a + l - 1; Q = p ** w
        cd = digits(m - 1, p) + [0] * (w - l)
        x = np.arange(Q, dtype=np.int64); bo = np.zeros(Q, dtype=np.int64); cnt = np.zeros(Q, dtype=np.int64)
        dig = []
        for c in cd:
            d = x % p; dig.append(d); x //= p
            bo = (d < c + bo).astype(np.int64); cnt += bo
        E = (cnt < a)                                       # the set S of the proposition
        for i in range(w):                                  # S increasing in each digit
            pi = p ** i; idx = np.nonzero(dig[i] < p - 1)[0]
            cases += len(idx); bad += int((E[idx] & ~E[idx + pi]).sum())
        sz = int(E.sum())
        cs = np.concatenate([[0], np.cumsum(E)])            # s(e) = |S cap [e-1]_0|
        e = np.arange(Q + 1, dtype=np.int64)
        cases += Q + 1; bad += int((cs * Q > e * sz).sum())             # Harris: s(e) <= e*alpha
        # counting identity and the two-sided bound for every y in [3Q]
        for y in range(1, 3 * Q + 1):
            g, ee = divmod(y, Q)
            N = g * sz + int(cs[ee])
            al = Fr(sz, Q)
            lhs = y * al - N
            cases += 1; bad += not (0 <= lhs <= min(ee * al, (Q - ee) * (1 - al)) <= Q * al * (1 - al))
# one-coordinate Harris identity on all monotone pairs of 0/1 functions on base-p digits, p<=5
hc = hb = 0
for p in (2, 3, 5):
    incs = [[1 if u >= j else 0 for u in range(p)] for j in range(p + 1)]
    decs = [[1 - v for v in f] for f in incs]
    for F in incs:
        for G in decs:
            EF = Fr(sum(F), p); EG = Fr(sum(G), p); EFG = Fr(sum(F[u] * G[u] for u in range(p)), p)
            twocov = Fr(sum((F[u] - F[v]) * (G[u] - G[v]) for u in range(p) for v in range(p)), p * p)
            hc += 1; hb += not (twocov == 2 * (EFG - EF * EG) and twocov <= 0)
report.row(2, cases + hc, bad + hb)


report.finish()
