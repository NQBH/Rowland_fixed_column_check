// Check prefix extrema, sharp local bounds and product equalities on small columns.
// C++26 port of verify_extrema.py; same domain and the same equality totals.
#include "common.hpp"

using namespace rc;

static Q weight(i64 w, i64 p, bool upper = false) {
    Q r = 1;
    while (w) {
        i64 digit = w % p; w /= p;
        r *= 1 - (upper ? frac((p - 1) * digit, p * p) : frac(digit, p));
    }
    return r;
}

static void check(bool cond, const std::string& what, i64 m, i64 p = 0) {
    if (!cond) { std::println(stderr, "check failed: {} m={} p={}", what, m, p); std::exit(1); }
}

int main() {
    auto start = std::chrono::steady_clock::now();
    u64 columns = 0, cases = 0, local_eq = 0, cap_eq = 0, lower_eq = 0, upper_eq = 0, sparse_eq = 0;
    for (i64 m = 2; m <= 60; ++m) {
        Q lower = 1, delta = 1, upper = 1;
        std::vector<int> powers; bool all_exact = true;
        for (auto [p, a] : factor(m)) {
            ++columns;
            i64 power = ipow(p, a);
            powers.push_back(a);
            i64 block = 1; while (block * p <= m - 1) block *= p;
            i64 period = power * block;
            auto col = pascal_col(power, m - 1, period);          // binom(v, m-1) mod p^a
            i64 total = 0; for (auto c : col) total += c != 0;
            i64 seen = 0;
            for (i64 y = 1; y <= period; ++y) {
                seen += col[y - 1] != 0;
                i64 deficit = y * total - period * seen, maximum = (m - 1) * total;
                check(0 <= deficit && deficit <= maximum && ((deficit == 0) == (y == period)) &&
                      ((deficit == maximum) == (y == m - 1)), "prefix", m, p);
                ++cases;
            }
            Q alpha = frac(total, period);
            i64 k = m / power;
            Q g = weight(k - 1, p), phi = weight(k - 1, p, true);
            Q hi = ((1 - qpow(p, -(2 * a - 2))) * phi) / (p + 1) + g * qpow(p, -(2 * a - 1));
            i64 w = k - 1; int nz = 0;
            while (w) { nz += (w % p) != 0; w /= p; }
            bool sparse = a == 2 && (k - 1) % p == 0 && nz == 1;
            bool exact = a == 1 || k == 1 || sparse;
            sparse_eq += sparse; all_exact = all_exact && exact;
            Q lo = g / power + (frac(1, p) - frac(1, power)) * weight(k, p);
            check(lo <= alpha && alpha <= hi && ((alpha == hi) == exact) &&
                  ((alpha == lo) == (a == 1 || (a == 2 && k == 1))), "bounds", m, p);
            Q weak = (1 + qpow(p, -(2 * a - 1))) * weight(k - 1, p, true) / (p + 1);
            check(hi <= weak && ((hi == weak) == (k == 1)), "second cap", m, p);
            local_eq += alpha == hi;
            lower *= 1 - hi; delta *= 1 - alpha; upper *= 1 - lo;
            bool criterion = m == p;
            if (m > p) {
                i64 u = m / p - 1, cutoff = power;
                while (u % p == 0) { u /= p; cutoff *= p; }
                criterion = (period - m) / p < cutoff;
            }
            Q cap = (p - 1) * alpha + period * alpha * (1 - p * alpha);
            check((m - 1) * alpha <= cap && (((m - 1) * alpha == cap) == criterion), "intermediate cap", m, p);
            cap_eq += criterion;
        }
        bool maxpow1 = *std::ranges::max_element(powers) == 1;
        bool only2 = powers.size() == 1 && powers[0] == 2;
        check(lower <= delta && delta <= upper && ((lower == delta) == all_exact) &&
              ((delta == upper) == (maxpow1 || only2)), "products", m);
        lower_eq += lower == delta; upper_eq += delta == upper;
    }
    std::println("Equality totals {} {} {} {} {}", local_eq, cap_eq, lower_eq, upper_eq, sparse_eq);
    if (std::tuple{columns, cases, local_eq, cap_eq, lower_eq, upper_eq, sparse_eq} !=
        std::tuple<u64, u64, u64, u64, u64, u64, u64>{96, 12058, 84, 60, 47, 40, 4}) {
        std::println(stderr, "Unexpected domain or equality totals"); return 1;
    }
    std::println("Local extrema: {} prefixes in {} column-prime pairs. Product bounds: 59 columns.", cases, columns);
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::println("extrema (C++): passed, {:.3f} s", sec);
    return 0;
}
