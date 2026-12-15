// Shared helpers for the C++26 ports of the verification programs.
// Every function mirrors the Python function of the same name.
// Exact rational arithmetic uses GMP (mpq_class); no floating point is
// used except in the one formula check that also uses it in Python.
#pragma once
#include <gmpxx.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <numeric>
#include <print>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace rc {

using i64 = std::int64_t;
using u64 = std::uint64_t;
using Q = mpq_class;
using Z = mpz_class;
using Factors = std::vector<std::pair<i64, int>>;   // ascending primes, as in Python

inline Factors factor(i64 n) {
    Factors f;
    for (i64 d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            int e = 0;
            while (n % d == 0) { n /= d; ++e; }
            f.emplace_back(d, e);
        }
    }
    if (n > 1) f.emplace_back(n, 1);
    return f;
}

inline int vexp(const Factors& f, i64 p) {
    for (auto [q, a] : f) if (q == p) return a;
    return 0;
}

inline std::vector<i64> primes_upto(i64 n) {
    std::vector<char> s(n + 1, 1);
    s[0] = 0; if (n >= 1) s[1] = 0;
    for (i64 i = 2; i * i <= n; ++i)
        if (s[i]) for (i64 j = i * i; j <= n; j += i) s[j] = 0;
    std::vector<i64> out;
    for (i64 i = 0; i <= n; ++i) if (s[i]) out.push_back(i);
    return out;
}

inline std::vector<i64> digits(i64 x, i64 p) {
    std::vector<i64> out;
    while (x) { out.push_back(x % p); x /= p; }
    return out;
}

inline int lp(i64 x, i64 p) { int c = 0; while (x) { ++c; x /= p; } return c; }

inline int bit_length(u64 x) { return x ? 64 - __builtin_clzll(x) : 0; }

// |x|_0: binary zeros without leading zeros, x >= 1
inline int zc(u64 x) { return bit_length(x) - __builtin_popcountll(x); }

inline bool preceq(i64 a, i64 b, i64 p) {
    while (a) { if (a % p > b % p) return false; a /= p; b /= p; }
    return true;
}

constexpr int INF = -1;
// borrows when subtracting y from x in base p; INF if x < y
inline int bor(i64 x, i64 y, i64 p) {
    if (x < y) return INF;
    int cnt = 0, b = 0;
    while (x || y) {
        if (x % p < y % p + b) { b = 1; ++cnt; } else b = 0;
        x /= p; y /= p;
    }
    return cnt;
}

inline i64 ipow(i64 b, int e) { i64 r = 1; while (e-- > 0) r *= b; return r; }

inline Q qpow(i64 b, int e) {           // b^e for integer e (b != 0), exact
    Z num = 1;
    mpz_pow_ui(num.get_mpz_t(), Z(b).get_mpz_t(), static_cast<unsigned long>(e < 0 ? -e : e));
    if (e >= 0) return Q(num);
    Q r{Z{1}, num}; r.canonicalize(); return r;
}

inline Q frac(i64 a, i64 b) { Q r{Z{a}, Z{b}}; r.canonicalize(); return r; }

// col[x] = binom(x, k) mod M for x in [0, X), by Pascal's recurrence
inline std::vector<std::uint32_t> pascal_col(std::uint32_t M, int k, i64 X) {
    std::vector<std::uint32_t> row(k + 1, 0), col(X);
    row[0] = 1 % M;
    for (i64 x = 0; x < X; ++x) {
        col[x] = row[k];
        for (int j = k; j >= 1; --j) {
            std::uint32_t s = row[j] + row[j - 1];
            row[j] = s >= M ? s - M : s;
        }
    }
    return col;
}

inline Z binom(u64 n, u64 k) {
    Z r;
    if (k > n) return Z(0);
    mpz_bin_uiui(r.get_mpz_t(), n, k);
    return r;
}

inline i64 binom_mod(u64 n, u64 k, u64 m) {
    Z r = binom(n, k);
    return static_cast<i64>(mpz_fdiv_ui(r.get_mpz_t(), m));
}

// Python-style nonnegative modulus
inline i64 pmod(i64 a, i64 m) { i64 r = a % m; return r < 0 ? r + m : r; }

// out[c] = Pr(min(a, total borrows) = c), exact
inline std::pair<int, std::vector<Q>> tau_dist(i64 m, i64 p) {
    int a = vexp(factor(m), p);
    std::map<std::pair<int, int>, Q> dist{{{0, 0}, Q(1)}};
    for (i64 c : digits(m - 1, p)) {
        std::map<std::pair<int, int>, Q> nd;
        for (auto& [key, pr] : dist) {
            auto [s, cnt] = key;
            Q pb = frac(std::min<i64>(c + s, p), p);
            if (pb != 0) nd[{1, std::min(a, cnt + 1)}] += pr * pb;
            if (pb != 1) nd[{0, cnt}] += pr * (1 - pb);
        }
        dist = std::move(nd);
    }
    std::vector<Q> out(a + 1, Q(0));
    for (auto& [key, pr] : dist) {
        auto [s, cnt] = key;
        if (s == 0 || cnt >= a) out[cnt] += pr;
        else {
            for (int g = 0; g < a - cnt; ++g) out[cnt + g] += pr * frac(p - 1, ipow(p, g + 1));
            out[a] += pr * qpow(p, -(a - cnt));
        }
    }
    return {a, out};
}

// Pr(fewer than t borrows | start state s, digits of k-1, zero tail)
inline Q theta(i64 k, i64 p, int s, int t) {
    std::map<std::pair<int, int>, Q> dist{{{s, 0}, Q(1)}};
    for (i64 c : digits(k - 1, p)) {
        std::map<std::pair<int, int>, Q> nd;
        for (auto& [key, pr] : dist) {
            auto [st, cnt] = key;
            Q pb = frac(std::min<i64>(c + st, p), p);
            if (pb != 0) nd[{1, std::min(t, cnt + 1)}] += pr * pb;
            if (pb != 1) nd[{0, cnt}] += pr * (1 - pb);
        }
        dist = std::move(nd);
    }
    Q tot = 0;
    for (auto& [key, pr] : dist) {
        auto [st, cnt] = key;
        if (cnt >= t) continue;
        tot += st == 0 ? pr : pr * (1 - qpow(p, -(t - cnt)));
    }
    return tot;
}

inline Q Gamma(i64 w, i64 p) {
    Q r = 1;
    for (i64 d : digits(w, p)) r *= frac(p - d, p);
    return r;
}

inline Q Phi(i64 w, i64 p) {
    Q r = 1;
    for (i64 d : digits(w, p)) r *= frac(p * p - (p - 1) * d, p * p);
    return r;
}

inline Q phi_over(i64 m) {
    Q r = 1;
    for (auto [q, a] : factor(m)) r *= frac(q - 1, q);
    return r;
}

inline Z Pm(i64 m) {                 // eq. (period)
    Z r = 1;
    for (auto [p, a] : factor(m)) {
        Z t; mpz_ui_pow_ui(t.get_mpz_t(), p, a + lp(m - 1, p) - 1); r *= t;
    }
    return r;
}

inline std::vector<i64> divisors(i64 m) {
    std::vector<i64> d;
    for (i64 e = 1; e <= m; ++e) if (m % e == 0) d.push_back(e);
    return d;
}

// ---------------------------------------------------------------- parallel helper
inline unsigned n_threads() {
    if (const char* s = std::getenv("RC_THREADS")) { int v = std::atoi(s); if (v > 0) return v; }
    unsigned h = std::thread::hardware_concurrency();
    return h ? h : 1;
}

// Runs body(i) for i in [0, n) on a pool of threads with dynamic scheduling.
// body must write only to its own slot of a result vector.
template <class F> void parallel_for(std::size_t n, F&& body) {
    unsigned T = std::min<std::size_t>(n_threads(), n ? n : 1);
    std::atomic<std::size_t> next{0};
    auto work = [&] { for (std::size_t i; (i = next.fetch_add(1)) < n;) body(i); };
    std::vector<std::jthread> pool;
    for (unsigned t = 1; t < T; ++t) pool.emplace_back(work);
    work();
}

// ---------------------------------------------------------------- reporting
inline std::string commas(u64 v) {
    std::string s = std::to_string(v), out;
    int c = 0;
    for (auto it = s.rbegin(); it != s.rend(); ++it) {
        if (c && c % 3 == 0) out.push_back(',');
        out.push_back(*it); ++c;
    }
    std::reverse(out.begin(), out.end());
    return out;
}

class Report {
public:
    Report(int table, std::vector<u64> expected)
        : table_(table), expected_(std::move(expected)), seen_(expected_.size(), false),
          start_(std::chrono::steady_clock::now()) {}

    [[noreturn]] void fail(const std::string& msg) {
        std::println(stderr, "SM{}: {}", table_, msg);
        std::exit(1);
    }
    void guard(const std::string& name, u64 failures, u64 cases = 0) {
        std::println("guard SM{} {}: {} failures{}", table_, name, failures,
                     cases ? " in " + commas(cases) + " cases" : std::string{});
        if (failures) fail(name + ": " + std::to_string(failures) + " failures");
    }
    void row(int number, u64 cases, u64 failures) {
        if (number < 1 || number > static_cast<int>(expected_.size()) || seen_[number - 1])
            fail("unknown or repeated row " + std::to_string(number));
        seen_[number - 1] = true;
        std::println("SM{}.{}: {} cases, {} failures", table_, number, commas(cases), failures);
        std::fflush(stdout);
        if (failures) fail("row " + std::to_string(number) + " returned failures");
        if (cases != expected_[number - 1])
            fail("row " + std::to_string(number) + ": observed " + std::to_string(cases) +
                 " cases, published domain count " + std::to_string(expected_[number - 1]));
    }
    int finish() {
        for (bool s : seen_) if (!s) fail("incomplete set of rows");
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        std::println("SM{} (C++): all rows passed, {:.3f} s", table_, sec);
        return 0;
    }
private:
    int table_;
    std::vector<u64> expected_;
    std::vector<bool> seen_;
    std::chrono::steady_clock::time_point start_;
};

}  // namespace rc
