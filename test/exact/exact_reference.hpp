/**
 * @file exact_reference.hpp
 * @brief Independent test-only arbitrary-precision exact oracle (OC-1, Spec 01).
 *
 * Uses base-10^9 sign-magnitude decimal BigInt rational arithmetic (deliberately
 * different representation from src/geo/predicates.cpp's base-2^32 dyadic Stage C)
 * so a shared representation bug cannot mask both. NEVER linked into `geo`.
 */
#ifndef DELAUNAY_FORTUNE_TEST_EXACT_REFERENCE_HPP
#define DELAUNAY_FORTUNE_TEST_EXACT_REFERENCE_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "geo/point.hpp"

namespace exact_ref {

struct BigDecInt {
    static constexpr std::uint32_t kBase = 1000000000U;  // 10^9
    bool neg = false;
    std::vector<std::uint32_t> d;  // little-endian base 10^9

    void trim() {
        while (!d.empty() && d.back() == 0) {
            d.pop_back();
        }
        if (d.empty()) {
            neg = false;
        }
    }

    bool is_zero() const { return d.empty(); }

    int sign() const { return d.empty() ? 0 : (neg ? -1 : 1); }

    static BigDecInt from_u64(std::uint64_t v, bool negative = false) {
        BigDecInt r;
        r.neg = negative;
        while (v != 0) {
            r.d.push_back(static_cast<std::uint32_t>(v % kBase));
            v /= kBase;
        }
        r.trim();
        return r;
    }

    static BigDecInt pow2(int k) {
        // Compute 2^k via repeated squaring for k >= 0.
        BigDecInt res = from_u64(1ULL);
        BigDecInt base = from_u64(2ULL);
        while (k > 0) {
            if ((k & 1) != 0) {
                res = mul(res, base);
            }
            k >>= 1;
            if (k > 0) {
                base = mul(base, base);
            }
        }
        return res;
    }

    static int cmp_abs(const BigDecInt& a, const BigDecInt& b) {
        if (a.d.size() != b.d.size()) {
            return a.d.size() < b.d.size() ? -1 : 1;
        }
        for (std::size_t i = a.d.size(); i-- > 0;) {
            if (a.d[i] != b.d[i]) {
                return a.d[i] < b.d[i] ? -1 : 1;
            }
        }
        return 0;
    }

    static BigDecInt add_abs(const BigDecInt& a, const BigDecInt& b) {
        BigDecInt r;
        const std::size_t n = std::max(a.d.size(), b.d.size());
        r.d.resize(n, 0U);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint64_t s = carry + (i < a.d.size() ? a.d[i] : 0ULL) +
                                    (i < b.d.size() ? b.d[i] : 0ULL);
            if (s >= kBase) {
                r.d[i] = static_cast<std::uint32_t>(s - kBase);
                carry = 1;
            } else {
                r.d[i] = static_cast<std::uint32_t>(s);
                carry = 0;
            }
        }
        if (carry != 0) {
            r.d.push_back(1U);
        }
        r.trim();
        return r;
    }

    static BigDecInt sub_abs(const BigDecInt& a, const BigDecInt& b) {
        BigDecInt r;
        r.d.resize(a.d.size(), 0U);
        std::int64_t borrow = 0;
        for (std::size_t i = 0; i < a.d.size(); ++i) {
            std::int64_t cur = static_cast<std::int64_t>(a.d[i]) -
                               (i < b.d.size() ? static_cast<std::int64_t>(b.d[i]) : 0) - borrow;
            if (cur < 0) {
                cur += kBase;
                borrow = 1;
            } else {
                borrow = 0;
            }
            r.d[i] = static_cast<std::uint32_t>(cur);
        }
        r.trim();
        return r;
    }

    static BigDecInt add(const BigDecInt& a, const BigDecInt& b) {
        if (a.is_zero()) {
            return b;
        }
        if (b.is_zero()) {
            return a;
        }
        if (a.neg == b.neg) {
            BigDecInt r = add_abs(a, b);
            r.neg = a.neg;
            r.trim();
            return r;
        }
        const int c = cmp_abs(a, b);
        if (c == 0) {
            return BigDecInt{};
        }
        if (c > 0) {
            BigDecInt r = sub_abs(a, b);
            r.neg = a.neg;
            r.trim();
            return r;
        }
        BigDecInt r = sub_abs(b, a);
        r.neg = b.neg;
        r.trim();
        return r;
    }

    static BigDecInt sub(const BigDecInt& a, const BigDecInt& b) {
        BigDecInt nb = b;
        if (!nb.is_zero()) {
            nb.neg = !nb.neg;
        }
        return add(a, nb);
    }

    static BigDecInt mul(const BigDecInt& a, const BigDecInt& b) {
        if (a.is_zero() || b.is_zero()) {
            return BigDecInt{};
        }
        BigDecInt r;
        r.d.assign(a.d.size() + b.d.size(), 0U);
        for (std::size_t i = 0; i < a.d.size(); ++i) {
            std::uint64_t carry = 0;
            for (std::size_t j = 0; j < b.d.size(); ++j) {
                const std::uint64_t cur = static_cast<std::uint64_t>(r.d[i + j]) +
                                          static_cast<std::uint64_t>(a.d[i]) * b.d[j] + carry;
                r.d[i + j] = static_cast<std::uint32_t>(cur % kBase);
                carry = cur / kBase;
            }
            if (carry != 0) {
                r.d[i + b.d.size()] += static_cast<std::uint32_t>(carry);
            }
        }
        r.neg = (a.neg != b.neg);
        r.trim();
        return r;
    }
};

// Exact integer representation after multiplying all inputs by 2^(-min_exp).
struct ExactDouble {
    BigDecInt mant;
    int exp = 0;

    static ExactDouble from(double v) {
        ExactDouble out;
        if (v == 0.0) {
            return out;
        }
        const bool neg = std::signbit(v);
        int e = 0;
        const double f = std::frexp(std::fabs(v), &e);
        const auto m = static_cast<std::uint64_t>(std::ldexp(f, 53));
        out.mant = BigDecInt::from_u64(m, neg);
        out.exp = e - 53;
        return out;
    }

    BigDecInt scaled_to(int base_exp) const {
        if (mant.is_zero()) {
            return BigDecInt{};
        }
        if (exp == base_exp) {
            return mant;
        }
        return BigDecInt::mul(mant, BigDecInt::pow2(exp - base_exp));
    }
};

inline geo::Sign sign_from_int(int s) {
    if (s > 0) {
        return geo::Sign::Positive;
    }
    if (s < 0) {
        return geo::Sign::Negative;
    }
    return geo::Sign::Zero;
}

inline geo::Sign orient2d_exact_ref(const geo::Point2& a, const geo::Point2& b,
                                    const geo::Point2& c) {
    const ExactDouble vals[] = {ExactDouble::from(a.x), ExactDouble::from(a.y),
                                ExactDouble::from(b.x), ExactDouble::from(b.y),
                                ExactDouble::from(c.x), ExactDouble::from(c.y)};
    int min_exp = 0;
    bool first = true;
    for (const auto& v : vals) {
        if (!v.mant.is_zero() && (first || v.exp < min_exp)) {
            min_exp = v.exp;
            first = false;
        }
    }
    const BigDecInt ax = vals[0].scaled_to(min_exp);
    const BigDecInt ay = vals[1].scaled_to(min_exp);
    const BigDecInt bx = vals[2].scaled_to(min_exp);
    const BigDecInt by = vals[3].scaled_to(min_exp);
    const BigDecInt cx = vals[4].scaled_to(min_exp);
    const BigDecInt cy = vals[5].scaled_to(min_exp);

    const BigDecInt acx = BigDecInt::sub(ax, cx);
    const BigDecInt bcy = BigDecInt::sub(by, cy);
    const BigDecInt acy = BigDecInt::sub(ay, cy);
    const BigDecInt bcx = BigDecInt::sub(bx, cx);
    const BigDecInt det = BigDecInt::sub(BigDecInt::mul(acx, bcy), BigDecInt::mul(acy, bcx));
    return sign_from_int(det.sign());
}

inline geo::Sign incircle_exact_ref(const geo::Point2& a, const geo::Point2& b,
                                    const geo::Point2& c, const geo::Point2& d) {
    const ExactDouble vals[] = {ExactDouble::from(a.x), ExactDouble::from(a.y),
                                ExactDouble::from(b.x), ExactDouble::from(b.y),
                                ExactDouble::from(c.x), ExactDouble::from(c.y),
                                ExactDouble::from(d.x), ExactDouble::from(d.y)};
    int min_exp = 0;
    bool first = true;
    for (const auto& v : vals) {
        if (!v.mant.is_zero() && (first || v.exp < min_exp)) {
            min_exp = v.exp;
            first = false;
        }
    }
    const BigDecInt dx = vals[6].scaled_to(min_exp);
    const BigDecInt dy = vals[7].scaled_to(min_exp);
    const BigDecInt ax = BigDecInt::sub(vals[0].scaled_to(min_exp), dx);
    const BigDecInt ay = BigDecInt::sub(vals[1].scaled_to(min_exp), dy);
    const BigDecInt bx = BigDecInt::sub(vals[2].scaled_to(min_exp), dx);
    const BigDecInt by = BigDecInt::sub(vals[3].scaled_to(min_exp), dy);
    const BigDecInt cx = BigDecInt::sub(vals[4].scaled_to(min_exp), dx);
    const BigDecInt cy = BigDecInt::sub(vals[5].scaled_to(min_exp), dy);

    const BigDecInt alift = BigDecInt::add(BigDecInt::mul(ax, ax), BigDecInt::mul(ay, ay));
    const BigDecInt blift = BigDecInt::add(BigDecInt::mul(bx, bx), BigDecInt::mul(by, by));
    const BigDecInt clift = BigDecInt::add(BigDecInt::mul(cx, cx), BigDecInt::mul(cy, cy));

    const BigDecInt bc = BigDecInt::sub(BigDecInt::mul(bx, cy), BigDecInt::mul(by, cx));
    const BigDecInt ca = BigDecInt::sub(BigDecInt::mul(cx, ay), BigDecInt::mul(cy, ax));
    const BigDecInt ab = BigDecInt::sub(BigDecInt::mul(ax, by), BigDecInt::mul(ay, bx));

    const BigDecInt det =
        BigDecInt::add(BigDecInt::add(BigDecInt::mul(alift, bc), BigDecInt::mul(blift, ca)),
                       BigDecInt::mul(clift, ab));
    return sign_from_int(det.sign());
}

}  // namespace exact_ref

#endif  // DELAUNAY_FORTUNE_TEST_EXACT_REFERENCE_HPP
