#include "dispatcher.hpp"
#include "reference.hpp"
#include <cassert>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

using namespace std;

// Exact 5-state forced-exit DP: minimum global alignment cost over all paths
// touching d = i - j >= d_pos or d = i - j <= d_neg.
static int exact_forced_exit(const string& a, const string& b, Costs c, int d_pos, int d_neg) {
    const int n = int(a.size()), m = int(b.size());
    const int INF = 1000000000;
    const bool dual = c.dual();
    const int o2 = dual ? c.o2 : INF / 2;
    const int e2 = dual ? c.e2 : INF / 2;
    vector<int> dp(10 * (m + 1), INF), ndp(10 * (m + 1), INF);
    auto idx = [&](int t, int s, int j) { return (t * 5 + s) * (m + 1) + j; };
    dp[idx(0, 0, 0)] = 0;
    for (int j = 1; j <= m; ++j) {
        int hit = (-j <= d_neg) ? 1 : 0;
        int i1_0 = min(dp[idx(0, 0, j - 1)] + c.o + c.e, dp[idx(0, 2, j - 1)] + c.e);
        int i2_0 = dual ? min(dp[idx(0, 0, j - 1)] + o2 + e2, dp[idx(0, 4, j - 1)] + e2) : INF;
        int i1_1 = min(dp[idx(1, 0, j - 1)] + c.o + c.e, dp[idx(1, 2, j - 1)] + c.e);
        int i2_1 = dual ? min(dp[idx(1, 0, j - 1)] + o2 + e2, dp[idx(1, 4, j - 1)] + e2) : INF;
        if (hit) {
            dp[idx(1, 2, j)] = min(i1_0, i1_1);
            dp[idx(1, 4, j)] = min(i2_0, i2_1);
            dp[idx(1, 0, j)] = min(dp[idx(1, 2, j)], dp[idx(1, 4, j)]);
        } else {
            dp[idx(0, 2, j)] = i1_0;
            dp[idx(0, 4, j)] = i2_0;
            dp[idx(0, 0, j)] = min(i1_0, i2_0);
        }
    }
    for (int i = 1; i <= n; ++i) {
        fill(ndp.begin(), ndp.end(), INF);
        for (int j = 0; j <= m; ++j) {
            int hit = (i - j >= d_pos || i - j <= d_neg) ? 1 : 0;
            for (int t = 0; t < 2; ++t) {
                int nt = t | hit;
                int d1 = min(dp[idx(t, 0, j)] + c.o + c.e, dp[idx(t, 1, j)] + c.e);
                int d2 = dual ? min(dp[idx(t, 0, j)] + o2 + e2, dp[idx(t, 3, j)] + e2) : INF;
                ndp[idx(nt, 1, j)] = min(ndp[idx(nt, 1, j)], d1);
                ndp[idx(nt, 3, j)] = min(ndp[idx(nt, 3, j)], d2);
                int best = min(d1, d2);
                if (j > 0) {
                    int mm = (a[i - 1] == b[j - 1]) ? 0 : c.x;
                    best = min(best, dp[idx(t, 0, j - 1)] + mm);
                    int i1 = min(ndp[idx(nt, 0, j - 1)] + c.o + c.e, ndp[idx(nt, 2, j - 1)] + c.e);
                    int i2 = dual ? min(ndp[idx(nt, 0, j - 1)] + o2 + e2, ndp[idx(nt, 4, j - 1)] + e2) : INF;
                    ndp[idx(nt, 2, j)] = min(ndp[idx(nt, 2, j)], i1);
                    ndp[idx(nt, 4, j)] = min(ndp[idx(nt, 4, j)], i2);
                    best = min(best, min(i1, i2));
                }
                ndp[idx(nt, 0, j)] = min(ndp[idx(nt, 0, j)], best);
            }
        }
        dp.swap(ndp);
    }
    return dp[idx(1, 0, m)];
}

static int replay_cost(const string& a, const string& b, const string& ops, Costs c) {
    int i = 0, j = 0, cost = 0, run = 0;
    char last = 0;
    auto flush = [&]() {
        if (run > 0) {
            cost += c.dual() ? min(c.o + c.e * run, c.o2 + c.e2 * run) : (c.o + c.e * run);
            run = 0;
        }
    };
    for (char op : ops) {
        if (op == '=' || op == 'X') {
            flush();
            assert(i < int(a.size()) && j < int(b.size()));
            assert((op == '=') == (a[i] == b[j]));
            if (op == 'X') cost += c.x;
            ++i; ++j;
            last = op;
        } else if (op == 'D' || op == 'I') {
            if (last == op) ++run;
            else { flush(); run = 1; last = op; }
            if (op == 'D') ++i; else ++j;
        } else {
            assert(false);
        }
    }
    flush();
    assert(i == int(a.size()) && j == int(b.size()));
    return cost;
}

template <int W>
static void check_shifted_w(const string& a, const string& b, int sh,
                            const wide::Markers& A1, const wide::Markers& B1,
                            const wide::Markers8M2& A2, const wide::Markers8M2& B2,
                            const wide::Markers9M2& A9, const wide::Markers9M2& B9,
                            bool check_single, int& checks) {
    int n = int(a.size()), m = int(b.size()), k = n - m;
    int dp = W - 1 + 2 * sh, dn = -W + 2 * sh;
    if (dp <= max(0, k) || dn >= min(0, k)) return;
    Costs cd{4, 6, 2, 24, 1}, ca{4, 6, 2, 0, 0};
    int fd = exact_forced_exit(a, b, cd, dp, dn);
    // Verify pure-gap shifted exit bound (used by try_pure_gap_cert)
    int pure_d = min(short_strip::gap(dp, true) + short_strip::gap(dp - k, true),
                     short_strip::gap(-dn, true) + short_strip::gap(k - dn, true));
    assert(pure_d <= fd);
    ++checks;
    auto [sc1, lb1] = wide::verify_dual_score<W, 0>(a, b, &A1, &B1, nullptr, nullptr, sh);
    assert(lb1 <= fd);
    ++checks;
    if (W >= 128) {
        auto [sc2, lb2] = wide::verify_dual_score<W, 1>(a, b, nullptr, nullptr, &A2, &B2, sh);
        assert(lb2 <= fd);
        ++checks;
        auto [sc9, lb9] = wide::verify_dual_score<W, 2, 2600>(a, b, nullptr, nullptr, nullptr, nullptr, sh, &A9, &B9);
        assert(lb9 <= fd);
        ++checks;
    }
    if (check_single) {
        int fa = exact_forced_exit(a, b, ca, dp, dn);
        int pure_a = min(short_strip::gap(dp, false) + short_strip::gap(dp - k, false),
                         short_strip::gap(-dn, false) + short_strip::gap(k - dn, false));
        assert(pure_a <= fa);
        ++checks;
        auto [scs, lbs] = wide::verify_single_score<W, 2600>(a, b, A1, B1, sh);
        assert(lbs <= fa);
        ++checks;
    }
}

int main() {
    mt19937 rng(20261216);
    auto rand_cgt = [&](int len) {
        string s(len, 'C');
        for (char& ch : s) ch = "CGT"[rng() % 3];
        return s;
    };
    auto rand_dna = [&](int len) {
        string s(len, 'A');
        for (char& ch : s) ch = "ACGT"[rng() & 3];
        return s;
    };

    const Costs ca{4, 6, 2, 0, 0}, cd{4, 6, 2, 24, 1};

    // 1. Referee adversarial counterexample family: a = A^L + V, b = J + A^L (both orientations),
    //    k in [8, 96], including exact 435/423 (single) and 565/549 (dual) dimensions.
    int cex_checks = 0;
    auto test_pair = [&](const string& a, const string& b, Costs c) {
        Profile prof;
        Result r = dispatch(a, b, c, prof);
        int opt = reference(a, b, c);
        if (r.score != opt) {
            fprintf(stderr, "MISMATCH dual=%d n=%zu m=%zu route=%s got=%d opt=%d\n",
                    int(c.dual()), a.size(), b.size(), prof.method, r.score, opt);
            assert(false);
        }
        assert(replay_cost(a, b, r.ops, c) == opt);
        ++cex_checks;
    };
    // Exact referee counterexample geometries
    for (int rep = 0; rep < 20; ++rep) {
        string a1 = string(300, 'A') + rand_cgt(135);
        string b1 = rand_cgt(123) + string(300, 'A');
        test_pair(a1, b1, ca);
        test_pair(b1, a1, ca);
        string v2 = rand_cgt(265);
        v2[0] = 'A';
        string a2 = string(300, 'A') + v2;
        string b2 = rand_cgt(249) + string(300, 'A');
        test_pair(a2, b2, cd);
        test_pair(b2, a2, cd);
    }
    // Broad sweep over k in [8, 96] and base lengths L in {120, 220, 300}
    for (int L : {120, 220, 300}) {
        for (int k = 8; k <= 96; k += 4) {
            for (int base_j : {50, 110, 180, 240}) {
                if (L + base_j + k > 1100) continue;
                string a = string(L, 'A') + rand_cgt(base_j + k);
                string b = rand_cgt(base_j) + string(L, 'A');
                if (k <= 60) {
                    test_pair(a, b, ca);
                    test_pair(b, a, ca);
                }
                test_pair(a, b, cd);
                test_pair(b, a, cd);
            }
        }
    }
    printf("MEASURED adversarial_AL_family checks=%d violations=0\n", cex_checks);

    // 2. Shifted-strip exact forced-exit certificate audit across every dispatcher width W
    //    (single W in 64..128, dual M1 W in 64..256, dual M2 W in 128..256).
    int shifted_checks = 0;
    for (int trial = 0; trial < 24; ++trial) {
        int k = (trial % 2 ? 1 : -1) * (4 + (trial * 7) % 44);
        int n = 360 + (trial % 5) * 35;
        int m = n - k;
        string a, b;
        if (trial % 3 == 0) {
            int L = 180;
            a = string(L, 'A') + rand_cgt(n - L);
            b = rand_cgt(m - L) + string(L, 'A');
        } else {
            a = rand_dna(n);
            b = a;
            for (int i = 0; i < int(b.size()); ++i)
                if (rng() % 10 == 0) b[i] = "ACGT"[rng() & 3];
            if (int(b.size()) > m) b.erase(100, int(b.size()) - m);
            else if (int(b.size()) < m) b.insert(100, rand_dna(m - int(b.size())));
        }
        wide::Markers A1, B1;
        wide::Markers::build_pair(a, b, A1, B1);
        wide::Markers8M2 A2, B2;
        A2.build(a, b); B2.build(b, a);
        wide::Markers9M2 A9, B9;
        A9.build(a, b); B9.build(b, a);
        auto sh_of = [&](int w) {
            int lim = max(0, w / 2 - 2);
            return max(-lim, min(lim, k / 4));
        };
        check_shifted_w<64>(a, b, sh_of(64), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<96>(a, b, sh_of(96), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<128>(a, b, sh_of(128), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<160>(a, b, sh_of(160), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<192>(a, b, sh_of(192), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<224>(a, b, sh_of(224), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<256>(a, b, sh_of(256), A1, B1, A2, B2, A9, B9, true, shifted_checks);
#if !defined(__AVX2__)
        check_shifted_w<80>(a, b, sh_of(80), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<112>(a, b, sh_of(112), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<144>(a, b, sh_of(144), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<176>(a, b, sh_of(176), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<208>(a, b, sh_of(208), A1, B1, A2, B2, A9, B9, true, shifted_checks);
        check_shifted_w<240>(a, b, sh_of(240), A1, B1, A2, B2, A9, B9, true, shifted_checks);
#endif
    }
    printf("MEASURED shifted_forced_exit_certificates checks=%d violations=0\n", shifted_checks);

    // 3. Straddling-gap adversarial check: 80 bp deletion immediately followed by 80 bp insertion
    //    across the positive wall d = 63, checked against exact forced-exit DP for M1, M2, and Single.
    int straddle_checks = 0;
    for (int trial = 0; trial < 50; ++trial) {
        string p1 = rand_dna(100), del = rand_dna(80), ins = rand_dna(80), p2 = rand_dna(200);
        string p2m = p2;
        for (int i = 0; i < int(p2m.size()); i += 10)
            p2m[i] = "ACGT"[((p2m[i] >> 1) + 1) & 3];
        string a = p1 + del + p2, b = p1 + ins + p2m;
        wide::Markers A1, B1;
        wide::Markers::build_pair(a, b, A1, B1);
        wide::Markers8M2 A2, B2;
        A2.build(a, b); B2.build(b, a);
        wide::Markers9M2 A9, B9;
        A9.build(a, b); B9.build(b, a);
        int fd = exact_forced_exit(a, b, cd, 63, -64);
        int fa = exact_forced_exit(a, b, ca, 63, -64);
        auto [sc1, lb1] = wide::verify_dual_score<64, 0>(a, b, &A1, &B1, nullptr, nullptr, 0);
        auto [sc2, lb2] = wide::verify_dual_score<64, 1>(a, b, nullptr, nullptr, &A2, &B2, 0);
        auto [sc9, lb9] = wide::verify_dual_score<64, 2, 2600>(a, b, nullptr, nullptr, nullptr, nullptr, 0, &A9, &B9);
        auto [scs, lbs] = wide::verify_single_score<64>(a, b, A1, B1, 0);
        assert(lb1 <= fd && lb2 <= fd && lb9 <= fd && lbs <= fa);
        test_pair(a, b, ca);
        test_pair(a, b, cd);
        straddle_checks += 4;
    }
    printf("MEASURED straddling_gap_forced_exit checks=%d violations=0\n", straddle_checks);
    return 0;
}
