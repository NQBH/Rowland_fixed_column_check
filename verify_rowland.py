"""Reproduce Table SM1. Rowland classes, residues, orders and local borrow counts."""

import math
from fractions import Fraction

import numpy as np

from reporting import TableReport

report = TableReport(1)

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

def zc(x):                      # |x|_0, binary zeros without leading zeros, x >= 1
    return x.bit_length() - bin(x).count("1")

def preceq(a, b, p):
    while a:
        if a % p > b % p: return False
        a //= p; b //= p
    return True

INF = float("inf")
def bor(x, y, p):               # borrows when subtracting y from x in base p; inf if x < y
    if x < y: return INF
    cnt = b = 0
    while x or y:
        if x % p < y % p + b: b = 1; cnt += 1
        else: b = 0
        x //= p; y //= p
    return cnt

def pascal_col(M, k, X):        # col[x] = binom(x, k) mod M, x in [0, X)
    row = np.zeros(k + 1, dtype=np.int64); row[0] = 1 % M
    col = np.empty(X, dtype=np.int64)
    for x in range(X):
        col[x] = row[k]
        row[1:] = (row[1:] + row[:-1]) % M
    return col

def S_floor(m, i):              # Rowland's floor sum, eq. (c2-floors)
    s = 0
    for j in range(m.bit_length()):
        if (m >> j) & 1:
            e = zc(m % (1 << (j + 1))) - (1 if j == 1 else 0)
            s += (1 << j) * (i >> e)
    return s

def zero_pos(m):                # zero positions of m-1 among ell_2(m) digits
    k, L = m - 1, m.bit_length()
    return [j for j in range(L) if not (k >> j) & 1]

def D_dep(m, i):                # deposit map, eq. (c2-deposit)
    return sum((1 << a) * ((i >> h) & 1) for h, a in enumerate(zero_pos(m)))

# Normalization on the full rectangle.
bad = 0
for m in range(1, 301):
    for n in range(1, 301):
        rho = math.comb(n - 1, m - 1) % m
        r = math.comb(n, m) % n
        bad += not (r * m == n * rho and Fraction(math.comb(n, m), n) % 1 == Fraction(rho, m))
report.row(1, 300 * 300, bad)
# Theorem c2:main, Proposition c2:arithmetic, Corollary c2:remainder, eq. (c2-inverse),
# over one full period n in [P(2p)], P(2p) = 2^{ell_2(2p-1)} p^2 (Zabek's least period).
tot_n = tot_bad = 0; uniq_all = True; per_ok = True
plist = primes_upto(101)[1:]
for p in plist:
    m, k = 2 * p, 2 * p - 1
    L = m.bit_length(); z = zc(m); Mod = 1 << L
    P = (1 << k.bit_length()) * p * p
    X = 2 * P if p <= 37 else P
    colX = pascal_col(m, k, X)
    if p <= 37: per_ok &= bool(np.array_equal(colX[:P], colX[P:2 * P]))
    C = colX[:P]
    n = np.arange(1, P + 1, dtype=np.int64)
    classes = {}
    for i in range(1 << z):
        classes.setdefault((m + S_floor(m, i)) % Mod, []).append(i)
    uniq = len(classes) == (1 << z) and all(len(v) == 1 for v in classes.values())
    uniq_all &= uniq
    n1 = (n // p) % p
    t = np.where(n % p == 0, n1 - 1, 0)
    integ = ((C - t) % p == 0)
    r = (C - (p + 1) * t) % m
    Epar = r // p
    eps = ((k & (n - 1)) == k).astype(np.int64)
    cls = np.zeros(Mod, dtype=bool); cls[list(classes)] = True
    cond3 = cls[n % Mod].astype(np.int64)
    rho_ok = (C == ((p + 1) * t + p * eps) % m)
    param = np.full(Mod, -1, dtype=np.int64)
    for c, lst in classes.items(): param[c] = lst[0]
    inv = np.zeros(P, dtype=np.int64)
    for h, a in enumerate(zero_pos(m)): inv |= (((n - 1) >> a) & 1) << h
    inv_ok = np.where(cond3 == 1, param[n % Mod] == inv, True)
    bad = (~integ) | (Epar != eps) | (eps != cond3) | (~rho_ok) | (~inv_ok)
    tot_n += P; tot_bad += int(bad.sum())
report.guard("distinct literal floor classes", not uniq_all)
report.guard("equal residue arrays on two periods through p = 37", not per_ok)
report.row(2, tot_n, tot_bad)
# Exact check of the definition of E_p(n).
cases = bad = 0
for p in (3, 5, 7, 11, 13):
    for n in range(1, 1501):
        n1 = (n // p) % p; t = (n1 - 1) if n % p == 0 else 0
        E = Fraction(2 * math.comb(n, 2 * p), n) - Fraction((p + 1) * t, p)
        eps = ((2 * p - 1) & (n - 1)) == 2 * p - 1
        cases += 1
        if E.denominator != 1 or ((E.numerator % 2 == 1) != eps): bad += 1
    bad += Fraction(2 * math.comb(2 * p, 2 * p), 2 * p) - Fraction(p + 1, p) != -1
report.row(3, cases, bad)
# Lemma c2:floor for all m = 2 mod 4.
cases = bad = 0
for m in range(6, 4097, 4):
    z, L = zc(m), m.bit_length()
    bad += len(zero_pos(m)) != z
    for i in range(1 << (z + 2)):
        cases += 1
        if S_floor(m, i) != D_dep(m, i) + (1 << L) * (i >> z): bad += 1
report.row(4, cases, bad)
# Corollary c2:squarefree.
NMAX = 20000; cases = bad = 0; nm = 0
for m in range(2, 201):
    f = factor(m)
    if any(e > 1 for e in f.values()): continue
    nm += 1
    col = pascal_col(m, m - 1, NMAX)
    for n in range(1, NMAX + 1):
        rho = int(col[n - 1]); cases += 1; okn = True
        for q in f:
            exp = 0 if n % q else math.comb(n // q - 1, m // q - 1) % q
            if rho % q != exp % q: okn = False
            crit = (n % q == 0) and preceq(m // q - 1, n // q - 1, q)
            if (rho % q != 0) != crit: okn = False
        bad += (not okn)
report.row(5, cases, bad)
# Corollary c2:prime-square.
cases = bad = 0
for p in (2, 3, 5, 7, 11, 13):
    X = p ** 5
    col = pascal_col(p * p, p * p - 1, X)
    for n in range(1, X + 1):
        n0, n1, n2 = n % p, (n // p) % p, (n // (p * p)) % p
        if n0: e = 0
        elif n1: e = p * ((n2 * pow(n1, -1, p)) % p)
        elif p % 2: e = 1
        else: e = ((-1) ** (n // 4 + 1)) % 4
        cases += 1; bad += (int(col[n - 1]) != e)
report.row(6, cases, bad)

# ---------------------------------------------------------------- Section 3.1
cases = bad = 0; cases_def = bad_def = 0
for m in range(2, 121):
    f = factor(m)
    col = pascal_col(m, m - 1, 2000)
    for n in range(1, 2001):
        rho = int(col[n - 1])
        o1 = m // math.gcd(m, rho)
        o2 = 1
        for p, a in f.items():
            b = bor(n - 1, m - 1, p)
            o2 *= p ** (0 if b == INF else max(0, a - b))
        cases += 1; bad += (o1 != o2) or (m % o1 != 0)
        if n <= 800:
            c = math.comb(n, m) % n
            od = n // math.gcd(n, c)
            cases_def += 1; bad_def += (od != o1)
report.row(7, cases + cases_def, bad + bad_def)

def tau_dist(m, p):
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
    return a, out                 # out[c] = Pr(min(a, total borrows) = c)

def local_count(m, p):
    a = factor(m)[p]; l = lp(m - 1, p); w = a + l - 1
    cd = digits(m - 1, p) + [0] * (w - l)
    cnts = [0] * (a + 1); cut_bad = 0
    for r in range(p ** w):
        x, b, cnt = r, 0, 0
        for c in cd:
            if x % p < c + b: b = 1; cnt += 1
            else: b = 0
            x //= p
        cnts[min(a, cnt)] += 1
        for h in (0, 1, 7):                       # Lemma lem:finite-borrow-cutoff
            y = r + h * p ** w
            bb = bor(y, m - 1, p)
            if min(a, a if bb == INF else bb) != min(a, cnt): cut_bad += 1
    return [Fraction(c, p ** w) for c in cnts], cut_bad, p ** w

cases = bad = cut_bad_tot = 0; resid = 0
for m in range(2, 121):
    for p in factor(m):
        a, dp = tau_dist(m, p)
        cnt, cb, pw = local_count(m, p)
        cases += 1; resid += pw; cut_bad_tot += cb
        bad += (dp != cnt) or (sum(dp) != 1)
report.guard("local distribution versus explicit subtraction and normalization", bad, cases)
# Full-period order-level densities for m with P(m) <= 3e5.
def Pm(m):
    return math.prod(p ** (a + lp(m - 1, p) - 1) for p, a in factor(m).items())
cases = bad = 0; mlist = []
for m in range(2, 121):
    P = Pm(m)
    if P > 300000: continue
    mlist.append(m)
    f = factor(m)
    col = pascal_col(m, m - 1, P)
    ords = m // np.gcd(m, col)
    loc = {p: tau_dist(m, p)[1] for p in f}
    for e in [d for d in range(1, m + 1) if m % d == 0]:
        dens = Fraction(1)
        for p, a in f.items():
            t = 0; ee = e
            while ee % p == 0: ee //= p; t += 1
            dens *= loc[p][a - t]          # exponent t <=> min(a, borrows) = a - t
        cnt = int((ords == e).sum())
        cases += 1; bad += (Fraction(cnt, P) != dens)
report.row(8, resid + cases, bad + cut_bad_tot)

report.finish()
