#pragma once
#include "common.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace reference_detail {
using I = std::int64_t;
inline void check_domain(const std::string& a, const std::string& b, Costs c) {
    // Enough headroom to compute one entire run without signed overflow.
    constexpr auto limit = std::size_t(std::numeric_limits<int>::max());
    if (a.size() > limit || b.size() > limit)
        throw std::length_error("sequence too long for reference");
    if (c.x < 0 || c.o < 0 || c.e < 0 || (c.dual() && c.o2 < 0))
        throw std::invalid_argument("reference needs nonnegative costs");
}
inline I gap(Costs c, std::size_t len) {
    if (!len) return 0;
    const I short_cost = c.o + I(len) * c.e;
    return c.dual() ? std::min(short_cost, c.o2 + I(len) * c.e2) : short_cost;
}
} // namespace reference_detail

// MEASURED against exhaustive tiny paths in development. Independent scalar
// Gotoh recurrence. Each H[i,j] is the least cost over all last operations.
// V_t / W_t represent a vertical / horizontal gap in cost regime t. Opening
// from H permits a deletion immediately adjacent to an insertion or vice versa.
inline int reference(const std::string& a, const std::string& b, Costs c) {
    using namespace reference_detail;
    check_domain(a,b,c);
    if (a.size() < b.size()) return reference(b,a,c);
    // Nonnegative edge weights make saturation above INT_MAX harmless.
    constexpr I inf = I(std::numeric_limits<int>::max()) + 1;
    const std::size_t m = b.size();
    std::vector<I> h(m+1), v1(m+1,inf), v2(c.dual() ? m+1 : 0,inf);
    for (std::size_t j=0; j<=m; ++j) h[j] = std::min(inf,gap(c,j));
    for (std::size_t i=1; i<=a.size(); ++i) {
        I diag=h[0], w1=inf, w2=inf;
        h[0]=std::min(inf,gap(c,i));
        for (std::size_t j=1; j<=m; ++j) {
            const I up=h[j], left=h[j-1];
            v1[j] = std::min(up+c.o,v1[j]) + c.e;
            w1 = std::min(left+c.o,w1) + c.e;
            I best=std::min({inf,diag+(a[i-1]==b[j-1] ? 0 : c.x),v1[j],w1});
            if (c.dual()) {
                v2[j]=std::min(up+c.o2,v2[j]) + c.e2;
                w2=std::min(left+c.o2,w2) + c.e2;
                best=std::min({best,v2[j],w2});
            }
            diag=up;
            h[j]=best;
        }
    }
    if (h[m]>=inf) throw std::overflow_error("reference score exceeds int");
    return int(h[m]);
}

// PROVED by direct run accounting. This checks validity and the declared
// cost only. Call reference separately to certify optimality on small cases.
inline void verify(const std::string& a, const std::string& b, Costs c,
                   const Result& r) {
    using namespace reference_detail;
    check_domain(a,b,c);
    std::size_t i=0, j=0;
    I cost=0;
    for (std::size_t p=0; p<r.ops.size();) {
        const char op=r.ops[p++];
        if (op=='=' || op=='X') {
            if (i==a.size() || j==b.size())
                throw std::runtime_error("diagonal step past sequence end");
            if ((a[i]==b[j]) != (op=='='))
                throw std::runtime_error("wrong match or mismatch label");
            ++i;
            ++j;
            if (op=='X') cost+=c.x;
        } else if (op=='D' || op=='I') {
            const std::size_t start=p-1;
            while (p<r.ops.size() && r.ops[p]==op) ++p;
            const std::size_t len=p-start;
            std::size_t& consumed=(op=='D' ? i : j);
            const std::size_t length=(op=='D' ? a.size() : b.size());
            if (len>length-consumed) throw std::runtime_error("gap past sequence end");
            consumed+=len;
            cost+=gap(c,len);
        } else {
            throw std::runtime_error("invalid raw alignment operation");
        }
        if (cost>r.score) throw std::runtime_error("CIGAR costs more than declared");
    }
    if (i!=a.size() || j!=b.size()) throw std::runtime_error("CIGAR ends early");
    if (cost!=r.score) throw std::runtime_error("CIGAR score mismatch");
}
