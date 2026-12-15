// Table SM3. Local density and prefix bounds.
// C++26 port of verify_local.py; same domains, same case counts.
#include "common.hpp"

using namespace rc;

int main() {
    Report report(3, {6846, 2747744});

    // Lemma mean:domination
    {
        std::vector<u64> cs(3001), bs(3001);
        parallel_for(2999, [&](std::size_t idx) {
            i64 m = idx + 2; u64 c = 0, b = 0;
            for (auto [p, a] : factor(m)) {
                i64 k = m / ipow(p, a);
                Q al = 1 - tau_dist(m, p).second[a];
                Q lo = qpow(p, -a) * Gamma(k - 1, p);
                Q up = ((1 + qpow(p, -(2 * a - 1))) / (p + 1)) * Phi(k - 1, p);
                Q outer = frac(1, p) * Phi(k - 1, p);
                ++c;
                // left equality iff a = 1; middle equality iff k = 1; last equality iff a = 1
                b += !(lo <= al && al <= up && up <= outer && ((al == lo) == (a == 1)) &&
                       ((al == up) == (k == 1)) && ((up == outer) == (a == 1)));
            }
            cs[m] = c; bs[m] = b;
        });
        report.row(1, std::accumulate(cs.begin(), cs.end(), u64{0}), std::accumulate(bs.begin(), bs.end(), u64{0}));
    }

    // Prop mean:prefix: monotonicity, Harris, counting identity.
    // The rational inequalities with alpha = sz/Q are multiplied through by Q > 0
    // and compared exactly in integers.
    {
        std::vector<std::pair<i64, i64>> jobs;
        for (i64 m = 2; m <= 300; ++m)
            for (auto [p, a] : factor(m)) if (p <= 7) jobs.emplace_back(m, p);
        std::vector<u64> cs(jobs.size()), bs(jobs.size());
        parallel_for(jobs.size(), [&](std::size_t j) {
            auto [m, p] = jobs[j];
            int a = vexp(factor(m), p), l = lp(m - 1, p), w = a + l - 1;
            i64 Qn = ipow(p, w);
            auto cd = digits(m - 1, p); cd.resize(w, 0);
            std::vector<char> E(Qn);
            for (i64 r = 0; r < Qn; ++r) {
                i64 x = r; int bo = 0, cnt = 0;
                for (i64 c : cd) { bo = (x % p) < c + bo; cnt += bo; x /= p; }
                E[r] = cnt < a;                                   // the set S of the proposition
            }
            u64 cases = 0, bad = 0;
            for (int i = 0; i < w; ++i) {                         // S increasing in each digit
                i64 pi = ipow(p, i);
                for (i64 x = 0; x < Qn; ++x)
                    if ((x / pi) % p < p - 1) { ++cases; bad += E[x] && !E[x + pi]; }
            }
            std::vector<i64> cs_(Qn + 1, 0);                      // s(e) = |S cap [e-1]_0|
            for (i64 x = 0; x < Qn; ++x) cs_[x + 1] = cs_[x] + E[x];
            i64 sz = cs_[Qn];
            for (i64 e = 0; e <= Qn; ++e) { ++cases; bad += cs_[e] * Qn > e * sz; }   // Harris
            for (i64 y = 1; y <= 3 * Qn; ++y) {                   // counting identity, two-sided bound
                i64 g = y / Qn, ee = y % Qn;
                i64 N = g * sz + cs_[ee];
                i64 lhs = y * sz - N * Qn;                        // Q * (y*alpha - N)
                i64 m1 = ee * sz, m2 = (Qn - ee) * (Qn - sz);     // Q * the two terms of the min
                i64 mn = std::min(m1, m2);
                i64 top = sz * (Qn - sz);                         // Q * Q*alpha*(1-alpha)
                ++cases; bad += !(0 <= lhs && lhs <= mn && mn <= top);
            }
            cs[j] = cases; bs[j] = bad;
        });
        // one-coordinate Harris identity on all monotone pairs of 0/1 functions, p <= 5
        u64 hc = 0, hb = 0;
        for (i64 p : {2, 3, 5}) {
            std::vector<std::vector<i64>> incs, decs;
            for (i64 j = 0; j <= p; ++j) {
                std::vector<i64> F(p), G(p);
                for (i64 u = 0; u < p; ++u) { F[u] = u >= j; G[u] = 1 - F[u]; }
                incs.push_back(F); decs.push_back(G);
            }
            for (auto& F : incs)
                for (auto& G : decs) {
                    i64 sF = 0, sG = 0, sFG = 0, tc = 0;
                    for (i64 u = 0; u < p; ++u) { sF += F[u]; sG += G[u]; sFG += F[u] * G[u]; }
                    for (i64 u = 0; u < p; ++u)
                        for (i64 v = 0; v < p; ++v) tc += (F[u] - F[v]) * (G[u] - G[v]);
                    Q EF = frac(sF, p), EG = frac(sG, p), EFG = frac(sFG, p), twocov = frac(tc, p * p);
                    ++hc; hb += !(twocov == 2 * (EFG - EF * EG) && twocov <= 0);
                }
        }
        report.row(2, std::accumulate(cs.begin(), cs.end(), u64{0}) + hc,
                   std::accumulate(bs.begin(), bs.end(), u64{0}) + hb);
    }
    return report.finish();
}
