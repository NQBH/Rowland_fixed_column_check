"""Reproduce Table SM2. Indicator periods and density comparisons."""

import math
from fractions import Fraction

import numpy as np

from reporting import TableReport

report = TableReport(2)

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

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

def Gamma(w, p):                 # eq. (Gamma-def)
    return math.prod((Fraction(p - d, p) for d in digits(w, p)), start=Fraction(1))

def phi_over(m):
    return math.prod((Fraction(q - 1, q) for q in factor(m)), start=Fraction(1))

def Pm(m):                       # eq. (period)
    return math.prod(p ** (a + lp(m - 1, p) - 1) for p, a in factor(m).items())

def pascal_col(M, k, X):         # col[x] = binom(x, k) mod M, x in [0, X)
    row = np.zeros(k + 1, dtype=np.int64); row[0] = 1 % M
    col = np.empty(X, dtype=np.int64)
    for x in range(X):
        col[x] = row[k]
        row[1:] = (row[1:] + row[:-1]) % M
    return col

def tau_dist(m, p):              # out[c] = Pr(min(a, total borrows) = c), exact
    a = factor(m)[p]; dist = {(0, 0): Fraction(1)}
    for c in digits(m - 1, p):
        nd = {}
        for (s, cnt), pr in dist.items():
            pb = Fraction(min(c + s, p), p)
            if pb: nd[(1, min(a, cnt + 1))] = nd.get((1, min(a, cnt + 1)), 0) + pr * pb
            if pb != 1: nd[(0, cnt)] = nd.get((0, cnt), 0) + pr * (1 - pb)
        dist = nd
    out = [Fraction(0)] * (a + 1)
    for (s, cnt), pr in dist.items():
        if s == 0 or cnt >= a: out[cnt] += pr
        else:
            for g in range(a - cnt): out[cnt + g] += pr * Fraction(p - 1, p ** (g + 1))
            out[a] += pr * Fraction(1, p ** (a - cnt))
    return a, out

def tau(m, p, b):                # tau_p(m; b) = Pr(total >= b)
    a, out = tau_dist(m, p); return sum(out[b:], Fraction(0))

def theta(k, p, s, t):           # Pr(fewer than t borrows | start state s, digits of k-1, zero tail)
    dist = {(s, 0): Fraction(1)}
    for c in digits(k - 1, p):
        nd = {}
        for (st, cnt), pr in dist.items():
            pb = Fraction(min(c + st, p), p)
            if pb: nd[(1, min(t, cnt + 1))] = nd.get((1, min(t, cnt + 1)), 0) + pr * pb
            if pb != 1: nd[(0, cnt)] = nd.get((0, cnt), 0) + pr * (1 - pb)
        dist = nd
    tot = Fraction(0)
    for (st, cnt), pr in dist.items():
        if cnt >= t: continue
        tot += pr if st == 0 else pr * (1 - Fraction(1, p ** (t - cnt)))
    return tot

def local_count(m, p):           # residue counting mod p^{a+ell-1}, vectorised
    a = factor(m)[p]; l = lp(m - 1, p); w = a + l - 1; Q = p ** w
    cd = digits(m - 1, p) + [0] * (w - l)
    x = np.arange(Q, dtype=np.int64); b = np.zeros(Q, dtype=np.int64); cnt = np.zeros(Q, dtype=np.int64)
    for c in cd:
        d = x % p; x //= p
        b = (d < c + b).astype(np.int64); cnt += b
    cnt = np.minimum(cnt, a)
    return [Fraction(int((cnt == j).sum()), Q) for j in range(a + 1)], Q


# ---------------------------------------------------------------- 3.2 least periods
cases = bad = 0
level_bad = level_cases = 0
for m in range(2, 61):
    P = Pm(m)
    bad += P != math.prod(p ** (a + int(math.floor(math.log(m - 1, p) + 1e-12))) for p, a in factor(m).items())
    col = pascal_col(m, m - 1, 2 * P)                 # rho_m(n) = col[n-1]
    rho = col
    seqs = {"rho": rho, "ind": (rho == 0).astype(np.int64), "ord": m // np.gcd(m, rho)}
    for e in range(1, m+1):
        if m % e: continue
        level_cases += 1
        A = seqs["ord"] == e
        L = P * math.prod(factor(e)) // e
        level_bad += int(not A[:P].any() or not np.array_equal(A[:P], A[L:L+P]))
        for q in factor(L):
            level_bad += int(np.array_equal(A[:P], A[L//q:L//q+P]))
    for name, s in seqs.items():
        cases += P; bad += int(not np.array_equal(s[:P], s[P:2 * P]))   # P(m) is a period
        for q in factor(P):
            d = P // q
            cases += P; bad += int(np.array_equal(s[:P], s[d:d + P]))  # P(m)/q is not a period
report.guard("individual order levels",level_bad,level_cases)
report.row(1, cases, bad)

# ---------------------------------------------------------------- 3.3 local laws
cases = bad = 0; counted = 0; LIM = 200000
for m in range(2, 501):
    for p, a in factor(m).items():
        k = m // p ** a
        A, out = tau_dist(m, p)
        if sum(out) != 1: bad += 1
        if p ** (a + lp(m - 1, p) - 1) <= LIM:
            cnt, Q = local_count(m, p); counted += 1
            bad += (cnt != out)
        for b in range(1, a + 1):
            lhs = 1 - sum(out[b:], Fraction(0))
            rhs = sum((Fraction(p - 1, p ** (i + 1)) * theta(k, p, 1, i - a + b) for i in range(a - b + 1, a)), Fraction(0)) \
                  + Fraction(1, p ** a) * theta(k, p, 0, b)
            cases += 1; bad += (lhs != rhs)
report.row(2, cases + counted, bad)
cases = bad = 0
for p in primes_upto(2187):
    a = 1
    while p ** a <= 2187:
        for k in range(1, p):
            m = p ** a * k
            A, out = tau_dist(m, p)
            for b in range(1, a + 1):
                formula = 1 - Fraction(p) ** (b - a - 1) * (p + 1 - k + k * Fraction(p) ** (2 - 2 * b)) / (p + 1) \
                          + (k - 1) * Fraction(p) ** (-a - b)
                cases += 1; bad += (sum(out[b:], Fraction(0)) != formula)
            if k == 1:
                bad += (out[a] != Fraction(p, p + 1) * (1 - Fraction(p) ** (-2 * a)))
                for t in range(a + 1):                      # order p^t <=> min(a, borrows) = a - t
                    if t == 0: f = Fraction(p, p + 1) * (1 - Fraction(p) ** (-2 * a))
                    elif t < a: f = Fraction(p - 1, p + 1) * Fraction(p) ** (-t) * (1 - Fraction(p) ** (-2 * (a - t)))
                    else: f = Fraction(p) ** (-a)
                    cases += 1; bad += (out[a - t] != f)
            if p > 50: break                                # k-range sampled for large p
        a += 1
report.row(3, cases, bad)
cases = bad = 0; full = 0
for m in range(2, 501):
    f = factor(m)
    for p, a in f.items():
        if a == 1:
            A, out = tau_dist(m, p)
            cases += 1; bad += ((1 - out[a]) != Gamma(m // p - 1, p) / p)
    zero = math.prod((tau_dist(m, p)[1][0] for p in f), start=Fraction(1))
    formula = Fraction(1, m) * math.prod((Gamma(m // p ** a - 1, p) for p, a in f.items()), start=Fraction(1))
    cases += 1; bad += (zero != formula)
    P = Pm(m)
    if P <= 300000:
        col = pascal_col(m, m - 1, P)
        cnt = int((np.gcd(m, col) == 1).sum())          # order m <=> gcd(m, rho) = 1
        full += 1; cases += 1; bad += (Fraction(cnt, P) != formula)
report.row(4, cases, bad)

# ---------------------------------------------------------------- 3.4 squarefree and 2p
cases = bad = 0
for m in range(2, 501):
    f = factor(m)
    if any(a > 1 for a in f.values()): continue
    al = {q: Gamma(m // q - 1, q) / q for q in f}
    for q in f: cases += 1; bad += (al[q] != 1 - tau_dist(m, q)[1][1])
    for e in [d for d in range(1, m + 1) if m % d == 0]:
        dens = math.prod(((al[q] if e % q == 0 else 1 - al[q]) for q in f), start=Fraction(1))
        chain = math.prod(((tau_dist(m, q)[1][0] if e % q == 0 else tau_dist(m, q)[1][1]) for q in f), start=Fraction(1))
        cases += 1; bad += (dens != chain)
    cases += 1; bad += (Pm(m) != math.prod(q ** (lp(m // q - 1, q) + 1) for q in f))
report.row(5, cases, bad)
cases = bad = 0; nfull = 0
for p in primes_upto(199)[1:]:
    m = 2 * p
    a2, ap = Fraction(1, 2 ** bin(p).count("1")), Fraction(p - 1, p * p)
    table = {1: (1 - a2) * (1 - ap), 2: a2 * (1 - ap), p: (1 - a2) * ap, m: a2 * ap}
    L2 = 1 << (m - 1).bit_length()
    par = pascal_col(2, m - 1, L2)                       # c(n,2p) mod 2, n in [L2]
    modp = pascal_col(p, m - 1, p * p)                   # c(n,2p) mod p, n in [p^2]
    o2 = Fraction(int((par == 1).sum()), L2); op = Fraction(int((modp != 0).sum()), p * p)
    loc = {1: (1 - o2) * (1 - op), 2: o2 * (1 - op), p: (1 - o2) * op, m: o2 * op}
    for e in table: cases += 1; bad += (loc[e] != table[e])
    # Independent borrow-chain probability for the order-one level
    cases += 1; bad += (loc[1] != tau_dist(m,2)[1][1]*tau_dist(m,p)[1][1])
    cases += 1; bad += (Pm(m) != L2 * p * p)
    if p <= 61:
        P = L2 * p * p
        col = pascal_col(m, m - 1, P); nfull += 1
        ords = m // np.gcd(m, col)
        n = np.arange(1, P + 1, dtype=np.int64)
        eps = (((m - 1) & (n - 1)) == (m - 1))
        cases += 1; bad += int(not np.array_equal((col % 2 == 1), eps))     # orders 2, 2p <=> eps = 1
        for e in table: cases += 1; bad += (Fraction(int((ords == e).sum()), P) != table[e])
bad += (Fraction(7, 12) != (1 - Fraction(1, 4)) * (1 - Fraction(2, 9)))
report.row(6, cases, bad)

# ---------------------------------------------------------------- 3.5 bounds
cases = bad = 0; eq_right = eq_left = 0
for m in range(2, 5001):
    f = factor(m); d = Fraction(1); ub = Fraction(1); P = Pm(m)
    for p, a in f.items():
        k = m // p ** a
        A, out = tau_dist(m, p)
        al = 1 - out[a]; zb = Fraction(1, p ** a) * Gamma(k - 1, p)
        cases += 2
        lower = zb + (Fraction(1,p)-Fraction(1,p**a))*Gamma(k,p)
        upper = (1+Fraction(1,p**(2*a-1)))/(p+1)
        bad += not (al >= lower >= zb and ((al == zb) == (a == 1)) and
                    ((al == lower) == (a == 1 or (a,k)==(2,1))))                       # Lemma lem:zero-borrow
        bad += not (al <= upper <= Fraction(1, p) and ((al == upper) == (k==1)) and ((al == Fraction(1, p)) == (m == p)))  # Lemma lem:local-bound
        d *= out[a]; ub *= 1 - zb
        cases += 1; bad += not (1 - zb <= 1 - Fraction(1, p ** lp(m - 1, p)) <= 1 - Fraction(1, P))  # remark
    ph = phi_over(m)
    cases += 1
    ok = (ph <= d <= ub < 1) and ((ph == d) == (len(f) == 1 and list(f.values())[0] == 1)) \
         and ((d == ub) == all(a == 1 for a in f.values())) and d <= 1 - Fraction(1, P)
    bad += (not ok); eq_right += (d == ub); eq_left += (ph == d)
th_cases = th_bad = 0
for p in primes_upto(47):
    for k in range(1, 5001):
        if k % p == 0: continue
        th = theta(k, p, 1, 1); th_cases += 1; th_bad += not (0 < th < 1)
report.row(7, cases + th_cases, bad + th_bad)
cases = bad = 0
for m in range(1, 61):
    for n in range(1, 3001):
        if math.gcd(m, n) == 1:
            cases += 1; bad += (math.comb(n, m) % n != 0)
rob_cases = rob_bad = 0
for n in range(2, 601):
    cnt = sum(1 for k in range(1, n) if math.comb(n, k) % n == 0)
    phn = n * phi_over(n)
    rob_cases += 1; rob_bad += (cnt < phn)
report.row(8, cases + rob_cases, bad + rob_bad)

report.finish()
