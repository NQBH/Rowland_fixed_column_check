// Table SM2. Indicator periods and density comparisons.
// C++26 port of verify_sec3.py; same domains, same case counts.
#include "common.hpp"

#include <cmath>

using namespace rc;

static Q sumfrom(const std::vector<Q>& v, std::size_t b) {
    Q s = 0; for (std::size_t i = b; i < v.size(); ++i) s += v[i]; return s;
}

// residue counting mod p^{a+ell-1}
static std::vector<Q> local_count(i64 m, i64 p) {
    int a = vexp(factor(m), p), l = lp(m - 1, p), w = a + l - 1;
    i64 Qn = ipow(p, w);
    auto cd = digits(m - 1, p); cd.resize(w, 0);
    std::vector<i64> cnt(a + 1, 0);
    for (i64 r = 0; r < Qn; ++r) {
        i64 x = r; int b = 0, c = 0;
        for (i64 dgt : cd) { b = (x % p) < dgt + b; c += b; x /= p; }
        cnt[std::min(a, c)] += 1;
    }
    std::vector<Q> out;
    for (i64 c : cnt) out.push_back(frac(c, Qn));
    return out;
}

static i64 rad(i64 e) { i64 r = 1; for (auto [q, a] : factor(e)) r *= q; return r; }

template <class V> static bool eq_shift(const V& s, i64 off, i64 P) {
    return std::equal(s.begin(), s.begin() + P, s.begin() + off);
}

int main() {
    Report report(2, {27875823, 2384, 2163, 1471, 2211, 355, 106910, 110410});

    // 3.2 least periods
    {
        std::vector<u64> cs(61), bs(61), lc(61), lb(61);
        parallel_for(59, [&](std::size_t idx) {
            i64 m = idx + 2; auto f = factor(m);
            i64 P = Pm(m).get_si();
            u64 cases = 0, bad = 0, level_cases = 0, level_bad = 0;
            {   // formula check with floating-point logarithms, as in Python
                i64 prod = 1;
                for (auto [p, a] : f)
                    prod *= ipow(p, a + static_cast<int>(std::floor(std::log(double(m - 1)) / std::log(double(p)) + 1e-12)));
                bad += P != prod;
            }
            auto rho = pascal_col(m, m - 1, 2 * P);
            std::vector<std::uint32_t> ind(2 * P), ord(2 * P);
            for (i64 x = 0; x < 2 * P; ++x) { ind[x] = rho[x] == 0; ord[x] = m / std::gcd<i64>(m, rho[x]); }
            for (i64 e : divisors(m)) {
                ++level_cases;
                std::vector<char> A(2 * P);
                for (i64 x = 0; x < 2 * P; ++x) A[x] = ord[x] == e;
                i64 L = P * rad(e) / e;
                bool any = std::any_of(A.begin(), A.begin() + P, [](char c) { return c; });
                level_bad += (!any || !eq_shift(A, L, P));
                for (auto [q, a] : factor(L)) level_bad += eq_shift(A, L / q, P);
            }
            for (const auto* s : {&rho, &ind, &ord}) {
                cases += P; bad += !eq_shift(*s, P, P);              // P(m) is a period
                for (auto [q, a] : factor(P)) {
                    i64 d = P / q;
                    cases += P; bad += eq_shift(*s, d, P);           // P(m)/q is not a period
                }
            }
            cs[m] = cases; bs[m] = bad; lc[m] = level_cases; lb[m] = level_bad;
        });
        auto S = [](auto& v) { return std::accumulate(v.begin(), v.end(), u64{0}); };
        report.guard("individual order levels", S(lb), S(lc));
        report.row(1, S(cs), S(bs));
    }

    // 3.3 local laws
    {
        const i64 LIM = 200000;
        std::vector<u64> cs(501), bs(501);
        parallel_for(499, [&](std::size_t idx) {
            i64 m = idx + 2; u64 cases = 0, bad = 0, counted = 0;
            for (auto [p, a] : factor(m)) {
                i64 k = m / ipow(p, a);
                auto out = tau_dist(m, p).second;
                if (sumfrom(out, 0) != 1) ++bad;
                if (ipow(p, a + lp(m - 1, p) - 1) <= LIM) { ++counted; bad += local_count(m, p) != out; }
                for (int b = 1; b <= a; ++b) {
                    Q lhs = 1 - sumfrom(out, b);
                    Q rhs = 0;
                    for (int i = a - b + 1; i < a; ++i) rhs += frac(p - 1, ipow(p, i + 1)) * theta(k, p, 1, i - a + b);
                    rhs += qpow(p, -a) * theta(k, p, 0, b);
                    ++cases; bad += lhs != rhs;
                }
            }
            cs[m] = cases + counted; bs[m] = bad;
        });
        report.row(2, std::accumulate(cs.begin(), cs.end(), u64{0}), std::accumulate(bs.begin(), bs.end(), u64{0}));
    }
    {
        u64 cases = 0, bad = 0;
        for (i64 p : primes_upto(2187)) {
            for (int a = 1; ipow(p, a) <= 2187; ++a) {
                for (i64 k = 1; k < p; ++k) {
                    i64 m = ipow(p, a) * k;
                    auto out = tau_dist(m, p).second;
                    for (int b = 1; b <= a; ++b) {
                        Q formula = 1 - qpow(p, b - a - 1) * (Q(p + 1 - k) + k * qpow(p, 2 - 2 * b)) / (p + 1)
                                    + (k - 1) * qpow(p, -a - b);
                        ++cases; bad += sumfrom(out, b) != formula;
                    }
                    if (k == 1) {
                        bad += out[a] != frac(p, p + 1) * (1 - qpow(p, -2 * a));
                        for (int t = 0; t <= a; ++t) {     // order p^t <=> min(a, borrows) = a - t
                            Q f;
                            if (t == 0) f = frac(p, p + 1) * (1 - qpow(p, -2 * a));
                            else if (t < a) f = frac(p - 1, p + 1) * qpow(p, -t) * (1 - qpow(p, -2 * (a - t)));
                            else f = qpow(p, -a);
                            ++cases; bad += out[a - t] != f;
                        }
                    }
                    if (p > 50) break;                      // k-range sampled for large p
                }
            }
        }
        report.row(3, cases, bad);
    }
    {
        u64 cases = 0, bad = 0;
        for (i64 m = 2; m <= 500; ++m) {
            auto f = factor(m);
            for (auto [p, a] : f)
                if (a == 1) { auto out = tau_dist(m, p).second; ++cases; bad += (1 - out[a]) != Gamma(m / p - 1, p) / p; }
            Q zero = 1, formula = frac(1, m);
            for (auto [p, a] : f) { zero *= tau_dist(m, p).second[0]; formula *= Gamma(m / ipow(p, a) - 1, p); }
            ++cases; bad += zero != formula;
            Z Pz = Pm(m);
            if (Pz <= 300000) {
                i64 P = Pz.get_si();
                auto col = pascal_col(m, m - 1, P);
                i64 cnt = 0; for (auto c : col) cnt += std::gcd<i64>(m, c) == 1;   // order m <=> gcd(m, rho) = 1
                ++cases; bad += frac(cnt, P) != formula;
            }
        }
        report.row(4, cases, bad);
    }

    // 3.4 squarefree and 2p
    {
        u64 cases = 0, bad = 0;
        for (i64 m = 2; m <= 500; ++m) {
            auto f = factor(m);
            if (!std::ranges::all_of(f, [](auto& qa) { return qa.second == 1; })) continue;
            std::map<i64, Q> al;
            for (auto [q, a] : f) al[q] = Gamma(m / q - 1, q) / q;
            for (auto [q, a] : f) { ++cases; bad += al[q] != 1 - tau_dist(m, q).second[1]; }
            for (i64 e : divisors(m)) {
                Q dens = 1, chain = 1;
                for (auto [q, a] : f) {
                    dens *= e % q == 0 ? al[q] : 1 - al[q];
                    auto td = tau_dist(m, q).second;
                    chain *= e % q == 0 ? td[0] : td[1];
                }
                ++cases; bad += dens != chain;
            }
            Z prod = 1; for (auto [q, a] : f) prod *= ipow(q, lp(m / q - 1, q) + 1);
            ++cases; bad += Pm(m) != prod;
        }
        report.row(5, cases, bad);
    }
    {
        auto pl = primes_upto(199); pl.erase(pl.begin());
        std::vector<u64> cs(pl.size()), bs(pl.size());
        parallel_for(pl.size(), [&](std::size_t ip) {
            i64 p = pl[ip], m = 2 * p; u64 cases = 0, bad = 0;
            Q a2 = frac(1, i64{1} << __builtin_popcountll(p)), ap = frac(p - 1, p * p);
            std::vector<i64> keys{1, 2, p, m};
            std::map<i64, Q> table{{1, (1 - a2) * (1 - ap)}, {2, a2 * (1 - ap)}, {p, (1 - a2) * ap}, {m, a2 * ap}};
            i64 L2 = i64{1} << bit_length(m - 1);
            auto par = pascal_col(2, m - 1, L2);
            auto modp = pascal_col(p, m - 1, p * p);
            Q o2 = frac(std::ranges::count(par, 1u), L2);
            Q op = frac(p * p - std::ranges::count(modp, 0u), p * p);
            std::map<i64, Q> loc{{1, (1 - o2) * (1 - op)}, {2, o2 * (1 - op)}, {p, (1 - o2) * op}, {m, o2 * op}};
            for (i64 e : keys) { ++cases; bad += loc[e] != table[e]; }
            ++cases; bad += loc[1] != tau_dist(m, 2).second[1] * tau_dist(m, p).second[1];
            ++cases; bad += Pm(m) != L2 * p * p;
            if (p <= 61) {
                i64 P = L2 * p * p;
                auto col = pascal_col(m, m - 1, P);
                std::map<i64, i64> cnt; bool same = true;
                for (i64 n = 1; n <= P; ++n) {
                    std::uint32_t c = col[n - 1];
                    cnt[m / std::gcd<i64>(m, c)] += 1;
                    bool eps = ((m - 1) & (n - 1)) == (m - 1);
                    same = same && ((c % 2 == 1) == eps);       // orders 2, 2p <=> eps = 1
                }
                ++cases; bad += !same;
                for (i64 e : keys) { ++cases; bad += frac(cnt[e], P) != table[e]; }
            }
            cs[ip] = cases; bs[ip] = bad;
        });
        u64 bad = std::accumulate(bs.begin(), bs.end(), u64{0});
        bad += frac(7, 12) != (1 - frac(1, 4)) * (1 - frac(2, 9));
        report.row(6, std::accumulate(cs.begin(), cs.end(), u64{0}), bad);
    }

    // 3.5 bounds
    {
        std::vector<u64> cs(5001), bs(5001);
        parallel_for(4999, [&](std::size_t idx) {
            i64 m = idx + 2; auto f = factor(m);
            Q d = 1, ub = 1; Z P = Pm(m); Q invP{Z{1}, P}; invP.canonicalize();
            u64 cases = 0, bad = 0;
            for (auto [p, a] : f) {
                i64 k = m / ipow(p, a);
                auto out = tau_dist(m, p).second;
                Q al = 1 - out[a], zb = qpow(p, -a) * Gamma(k - 1, p);
                cases += 2;
                Q lower = zb + (frac(1, p) - qpow(p, -a)) * Gamma(k, p);
                Q upper = (1 + qpow(p, -(2 * a - 1))) / (p + 1);
                bad += !(al >= lower && lower >= zb && ((al == zb) == (a == 1)) &&
                         ((al == lower) == (a == 1 || (a == 2 && k == 1))));          // Lemma lem:zero-borrow
                bad += !(al <= upper && upper <= frac(1, p) && ((al == upper) == (k == 1)) &&
                         ((al == frac(1, p)) == (m == p)));                            // Lemma lem:local-bound
                d *= out[a]; ub *= 1 - zb;
                Q mid = 1 - qpow(p, -lp(m - 1, p));
                ++cases; bad += !(1 - zb <= mid && mid <= 1 - invP);                   // remark
            }
            Q ph = phi_over(m);
            ++cases;
            bool all1 = std::ranges::all_of(f, [](auto& qa) { return qa.second == 1; });
            bool ok = (ph <= d && d <= ub && ub < 1) && ((ph == d) == (f.size() == 1 && f[0].second == 1)) &&
                      ((d == ub) == all1) && d <= 1 - invP;
            bad += !ok;
            cs[m] = cases; bs[m] = bad;
        });
        auto ps = primes_upto(47);
        std::vector<u64> tc(ps.size()), tb(ps.size());
        parallel_for(ps.size(), [&](std::size_t ip) {
            i64 p = ps[ip]; u64 c = 0, b = 0;
            for (i64 k = 1; k <= 5000; ++k) {
                if (k % p == 0) continue;
                Q th = theta(k, p, 1, 1); ++c; b += !(0 < th && th < 1);
            }
            tc[ip] = c; tb[ip] = b;
        });
        auto S = [](auto& v) { return std::accumulate(v.begin(), v.end(), u64{0}); };
        report.row(7, S(cs) + S(tc), S(bs) + S(tb));
    }
    {
        std::vector<u64> cs(61), bs(61);
        parallel_for(60, [&](std::size_t idx) {
            i64 m = idx + 1; u64 c = 0, b = 0;
            for (i64 n = 1; n <= 3000; ++n)
                if (std::gcd(m, n) == 1) { ++c; b += binom_mod(n, m, n) != 0; }
            cs[m] = c; bs[m] = b;
        });
        std::vector<u64> rb(601);
        parallel_for(599, [&](std::size_t idx) {
            i64 n = idx + 2; i64 cnt = 0; Z C = 1;                 // C = binom(n, k)
            for (i64 k = 1; k < n; ++k) {
                C = C * (n - k + 1) / k;
                cnt += mpz_divisible_ui_p(C.get_mpz_t(), n) != 0;
            }
            Q phn = Q(n) * phi_over(n);
            rb[n] = Q(cnt) < phn;
        });
        auto S = [](auto& v) { return std::accumulate(v.begin(), v.end(), u64{0}); };
        report.row(8, S(cs) + 599, S(bs) + S(rb));
    }
    return report.finish();
}
