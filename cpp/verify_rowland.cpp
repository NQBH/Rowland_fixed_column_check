// Table SM1. Rowland classes, residues, orders and local borrow counts.
// C++26 port of verify_rowland.py; same domains, same case counts.
#include "common.hpp"

using namespace rc;

static i64 S_floor(i64 m, i64 i) {          // Rowland's floor sum, eq. (c2-floors)
    i64 s = 0;
    for (int j = 0; j < bit_length(m); ++j)
        if ((m >> j) & 1) {
            int e = zc(static_cast<u64>(m % (i64{1} << (j + 1)))) - (j == 1 ? 1 : 0);
            s += (i64{1} << j) * (i >> e);
        }
    return s;
}

static std::vector<int> zero_pos(i64 m) {   // zero positions of m-1 among ell_2(m) digits
    i64 k = m - 1; int L = bit_length(m);
    std::vector<int> z;
    for (int j = 0; j < L; ++j) if (!((k >> j) & 1)) z.push_back(j);
    return z;
}

static i64 D_dep(i64 m, i64 i) {             // deposit map, eq. (c2-deposit)
    i64 s = 0; auto zp = zero_pos(m);
    for (std::size_t h = 0; h < zp.size(); ++h) s += (i64{1} << zp[h]) * ((i >> h) & 1);
    return s;
}

struct LocalCount { std::vector<Q> cnt; u64 cut_bad; i64 pw; };

static LocalCount local_count(i64 m, i64 p) {
    int a = vexp(factor(m), p), l = lp(m - 1, p), w = a + l - 1;
    auto cd = digits(m - 1, p); cd.resize(w, 0);
    i64 pw = ipow(p, w);
    std::vector<i64> cnts(a + 1, 0); u64 cut_bad = 0;
    for (i64 r = 0; r < pw; ++r) {
        i64 x = r; int b = 0, cnt = 0;
        for (i64 c : cd) {
            if (x % p < c + b) { b = 1; ++cnt; } else b = 0;
            x /= p;
        }
        cnts[std::min(a, cnt)] += 1;
        for (i64 h : {0, 1, 7}) {             // Lemma lem:finite-borrow-cutoff
            i64 y = r + h * pw;
            int bb = bor(y, m - 1, p);
            if (std::min(a, bb == INF ? a : bb) != std::min(a, cnt)) ++cut_bad;
        }
    }
    std::vector<Q> out;
    for (i64 c : cnts) out.push_back(frac(c, pw));
    return {out, cut_bad, pw};
}

int main() {
    Report report(1, {90000, 16605672, 7500, 236192, 2420000, 552551, 333200, 66334});

    // Normalization on the full rectangle.
    {
        std::vector<u64> badm(301, 0);
        parallel_for(300, [&](std::size_t idx) {
            i64 m = idx + 1; u64 bad = 0;
            for (i64 n = 1; n <= 300; ++n) {
                i64 rho = binom_mod(n - 1, m - 1, m);
                Z C = binom(n, m);
                i64 r = mpz_fdiv_ui(C.get_mpz_t(), n);
                bad += !(r * m == n * rho && frac(r, n) == frac(rho, m));
            }
            badm[m] = bad;
        });
        report.row(1, 300 * 300, std::accumulate(badm.begin(), badm.end(), u64{0}));
    }

    // Theorem c2:main, Proposition c2:arithmetic, Corollary c2:remainder, eq. (c2-inverse),
    // over one full period n in [P(2p)], P(2p) = 2^{ell_2(2p-1)} p^2.
    {
        auto pl = primes_upto(101); pl.erase(pl.begin());
        std::vector<u64> totn(pl.size()), totb(pl.size());
        std::vector<char> uniq(pl.size()), perok(pl.size());
        parallel_for(pl.size(), [&](std::size_t ip) {
            i64 p = pl[ip], m = 2 * p, k = 2 * p - 1;
            int L = bit_length(m), z = zc(m); i64 Mod = i64{1} << L;
            i64 P = (i64{1} << bit_length(k)) * p * p;
            i64 X = p <= 37 ? 2 * P : P;
            auto colX = pascal_col(m, k, X);
            bool per_ok = true;
            if (p <= 37) per_ok = std::equal(colX.begin(), colX.begin() + P, colX.begin() + P);
            std::map<i64, std::vector<i64>> classes;
            for (i64 i = 0; i < (i64{1} << z); ++i) classes[(m + S_floor(m, i)) % Mod].push_back(i);
            bool u = static_cast<i64>(classes.size()) == (i64{1} << z);
            for (auto& [c, v] : classes) u = u && v.size() == 1;
            std::vector<char> cls(Mod, 0); std::vector<i64> param(Mod, -1);
            for (auto& [c, v] : classes) { cls[c] = 1; param[c] = v[0]; }
            auto zp = zero_pos(m);
            u64 bad = 0;
            for (i64 n = 1; n <= P; ++n) {
                i64 C = colX[n - 1];
                i64 n1 = (n / p) % p;
                i64 t = n % p == 0 ? n1 - 1 : 0;
                bool integ = (C - t) % p == 0;
                i64 r = pmod(C - (p + 1) * t, m);
                i64 Epar = r / p;
                i64 eps = (k & (n - 1)) == k;
                i64 cond3 = cls[n % Mod];
                bool rho_ok = C == pmod((p + 1) * t + p * eps, m);
                i64 inv = 0;
                for (std::size_t h = 0; h < zp.size(); ++h) inv |= (((n - 1) >> zp[h]) & 1) << h;
                bool inv_ok = cond3 == 1 ? param[n % Mod] == inv : true;
                bad += (!integ) | (Epar != eps) | (eps != cond3) | (!rho_ok) | (!inv_ok);
            }
            totn[ip] = P; totb[ip] = bad; uniq[ip] = u; perok[ip] = per_ok;
        });
        bool uniq_all = std::ranges::all_of(uniq, [](char c) { return c; });
        bool per_ok = std::ranges::all_of(perok, [](char c) { return c; });
        report.guard("distinct literal floor classes", !uniq_all);
        report.guard("equal residue arrays on two periods through p = 37", !per_ok);
        report.row(2, std::accumulate(totn.begin(), totn.end(), u64{0}),
                   std::accumulate(totb.begin(), totb.end(), u64{0}));
    }

    // Exact check of the definition of E_p(n).
    {
        u64 cases = 0, bad = 0;
        for (i64 p : {3, 5, 7, 11, 13}) {
            for (i64 n = 1; n <= 1500; ++n) {
                i64 n1 = (n / p) % p, t = n % p == 0 ? n1 - 1 : 0;
                Q E = Q(2 * binom(n, 2 * p), Z(n)); E.canonicalize();
                E -= frac((p + 1) * t, p);
                bool eps = ((2 * p - 1) & (n - 1)) == 2 * p - 1;
                ++cases;
                if (E.get_den() != 1 || (mpz_odd_p(E.get_num().get_mpz_t()) != 0) != eps) ++bad;
            }
            Q v = Q(2 * binom(2 * p, 2 * p), Z(2 * p)); v.canonicalize();
            bad += (v - frac(p + 1, p)) != -1;
        }
        report.row(3, cases, bad);
    }

    // Lemma c2:floor for all m = 2 mod 4.
    {
        std::vector<i64> ms;
        for (i64 m = 6; m < 4097; m += 4) ms.push_back(m);
        std::vector<u64> cs(ms.size()), bs(ms.size());
        parallel_for(ms.size(), [&](std::size_t idx) {
            i64 m = ms[idx]; int z = zc(m), L = bit_length(m);
            u64 cases = 0, bad = static_cast<int>(zero_pos(m).size()) != z;
            for (i64 i = 0; i < (i64{1} << (z + 2)); ++i) {
                ++cases;
                if (S_floor(m, i) != D_dep(m, i) + (i64{1} << L) * (i >> z)) ++bad;
            }
            cs[idx] = cases; bs[idx] = bad;
        });
        report.row(4, std::accumulate(cs.begin(), cs.end(), u64{0}),
                   std::accumulate(bs.begin(), bs.end(), u64{0}));
    }

    // Corollary c2:squarefree.  binom(n/q - 1, m/q - 1) mod q is computed exactly
    // by Pascal's recurrence mod q (Python: math.comb, then mod q).
    {
        const i64 NMAX = 20000;
        std::vector<i64> ms;
        for (i64 m = 2; m <= 200; ++m) {
            auto f = factor(m);
            if (std::ranges::all_of(f, [](auto& qa) { return qa.second == 1; })) ms.push_back(m);
        }
        std::vector<u64> cs(ms.size()), bs(ms.size());
        parallel_for(ms.size(), [&](std::size_t idx) {
            i64 m = ms[idx]; auto f = factor(m);
            auto col = pascal_col(m, m - 1, NMAX);
            std::vector<std::vector<std::uint32_t>> small;
            for (auto [q, a] : f) small.push_back(pascal_col(q, m / q - 1, NMAX / q + 1));
            u64 cases = 0, bad = 0;
            for (i64 n = 1; n <= NMAX; ++n) {
                i64 rho = col[n - 1]; ++cases; bool okn = true;
                for (std::size_t iq = 0; iq < f.size(); ++iq) {
                    i64 q = f[iq].first;
                    i64 ex = n % q ? 0 : small[iq][n / q - 1];
                    if (rho % q != ex % q) okn = false;
                    bool crit = (n % q == 0) && preceq(m / q - 1, n / q - 1, q);
                    if ((rho % q != 0) != crit) okn = false;
                }
                bad += !okn;
            }
            cs[idx] = cases; bs[idx] = bad;
        });
        report.row(5, std::accumulate(cs.begin(), cs.end(), u64{0}),
                   std::accumulate(bs.begin(), bs.end(), u64{0}));
    }

    // Corollary c2:prime-square.
    {
        std::vector<i64> ps{2, 3, 5, 7, 11, 13};
        std::vector<u64> cs(ps.size()), bs(ps.size());
        parallel_for(ps.size(), [&](std::size_t idx) {
            i64 p = ps[idx], X = ipow(p, 5);
            auto col = pascal_col(p * p, p * p - 1, X);
            u64 cases = 0, bad = 0;
            for (i64 n = 1; n <= X; ++n) {
                i64 n0 = n % p, n1 = (n / p) % p, n2 = (n / (p * p)) % p, e;
                if (n0) e = 0;
                else if (n1) {
                    i64 inv = 1; while ((inv * n1) % p != 1) ++inv;   // pow(n1, -1, p)
                    e = p * ((n2 * inv) % p);
                } else if (p % 2) e = 1;
                else e = ((n / 4 + 1) % 2 == 0) ? 1 : 3;           // ((-1)^(n//4+1)) % 4
                ++cases; bad += static_cast<i64>(col[n - 1]) != e;
            }
            cs[idx] = cases; bs[idx] = bad;
        });
        report.row(6, std::accumulate(cs.begin(), cs.end(), u64{0}),
                   std::accumulate(bs.begin(), bs.end(), u64{0}));
    }

    // Section 3.1: additive orders versus Kummer borrows.
    {
        std::vector<u64> cs(121, 0), bs(121, 0);
        parallel_for(119, [&](std::size_t idx) {
            i64 m = idx + 2; auto f = factor(m);
            auto col = pascal_col(m, m - 1, 2000);
            u64 cases = 0, bad = 0;
            for (i64 n = 1; n <= 2000; ++n) {
                i64 rho = col[n - 1];
                i64 o1 = m / std::gcd(m, rho), o2 = 1;
                for (auto [p, a] : f) {
                    int b = bor(n - 1, m - 1, p);
                    o2 *= ipow(p, b == INF ? 0 : std::max(0, a - b));
                }
                ++cases; bad += (o1 != o2) || (m % o1 != 0);
                if (n <= 800) {
                    i64 c = binom_mod(n, m, n);
                    i64 od = n / std::gcd(n, c);
                    ++cases; bad += od != o1;
                }
            }
            cs[m] = cases; bs[m] = bad;
        });
        report.row(7, std::accumulate(cs.begin(), cs.end(), u64{0}),
                   std::accumulate(bs.begin(), bs.end(), u64{0}));
    }

    // Local distributions and full-period order-level densities.
    {
        u64 cases = 0, bad = 0, cut_bad_tot = 0, resid = 0;
        for (i64 m = 2; m <= 120; ++m)
            for (auto [p, a0] : factor(m)) {
                auto [a, dp] = tau_dist(m, p);
                auto lc = local_count(m, p);
                ++cases; resid += lc.pw; cut_bad_tot += lc.cut_bad;
                Q sum = 0; for (auto& x : dp) sum += x;
                bad += (dp != lc.cnt) || (sum != 1);
            }
        report.guard("local distribution versus explicit subtraction and normalization", bad, cases);
        std::vector<u64> cs(121, 0), bs(121, 0);
        parallel_for(119, [&](std::size_t idx) {
            i64 m = idx + 2;
            Z Pz = Pm(m);
            if (Pz > 300000) return;
            i64 P = Pz.get_si(); auto f = factor(m);
            auto col = pascal_col(m, m - 1, P);
            std::map<i64, std::vector<Q>> loc;
            for (auto [p, a] : f) loc[p] = tau_dist(m, p).second;
            std::map<i64, i64> count;
            for (i64 x = 0; x < P; ++x) count[m / std::gcd<i64>(m, col[x])] += 1;
            u64 c = 0, b = 0;
            for (i64 e : divisors(m)) {
                Q dens = 1;
                for (auto [p, a] : f) {
                    int t = 0; i64 ee = e;
                    while (ee % p == 0) { ee /= p; ++t; }
                    dens *= loc[p][a - t];
                }
                ++c; b += frac(count[e], P) != dens;
            }
            cs[m] = c; bs[m] = b;
        });
        report.row(8, resid + std::accumulate(cs.begin(), cs.end(), u64{0}),
                   std::accumulate(bs.begin(), bs.end(), u64{0}) + cut_bad_tot);
    }
    return report.finish();
}
