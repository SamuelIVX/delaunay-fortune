/**
 * @file predicates.cpp
 * @brief Three-stage adaptive-precision geometric predicates and exact circumcenter (Spec 01).
 *
 * Stage A: plain double estimate with Shewchuk forward-error bound (fast path).
 * Stage B: Shewchuk non-overlapping floating-point expansion arithmetic.
 * Stage C: in-library exact arbitrary-precision dyadic integer evaluator (base 2^32 limbs).
 *
 * Stage C is self-contained inside `geo` and never links `test/exact/exact_reference.hpp`.
 */
#include "geo/predicates.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

namespace geo {
namespace {

// Thread-local diagnostics and predicate-mode toggle (Spec 01 R9, R14).
thread_local EscalationStats g_stats{};
thread_local bool g_fast_only = false;

constexpr double kEpsilon = 1.1102230246251565e-16;  // 2^-53
constexpr double kSplitter = 134217729.0;            // 2^27 + 1
constexpr double kCcwErrBoundA = (3.0 + 16.0 * kEpsilon) * kEpsilon;
constexpr double kIccErrBoundA = (10.0 + 96.0 * kEpsilon) * kEpsilon;

// Conservative overflow/underflow guards so Stage A/B never rely on inf/NaN/subnormal math.
constexpr double kOrientSafeMax = 1e140;
constexpr double kOrientSafeMin = 1e-140;
constexpr double kIncircleSafeMax = 1e70;
constexpr double kIncircleSafeMin = 1e-70;

inline Sign sign_of(double v) {
    if (v > 0.0) {
        return Sign::Positive;
    }
    if (v < 0.0) {
        return Sign::Negative;
    }
    return Sign::Zero;
}

inline Sign sign_of(int v) {
    if (v > 0) {
        return Sign::Positive;
    }
    if (v < 0) {
        return Sign::Negative;
    }
    return Sign::Zero;
}

// ============================================================================
// Stage B: Shewchuk floating-point expansion primitives
// ============================================================================

inline void two_sum(double a, double b, double& x, double& y) {
    x = a + b;
    const double bvirt = x - a;
    const double avirt = x - bvirt;
    const double bround = b - bvirt;
    const double around = a - avirt;
    y = around + bround;
}

inline void two_diff(double a, double b, double& x, double& y) {
    x = a - b;
    const double bvirt = a - x;
    const double avirt = x + bvirt;
    const double bround = bvirt - b;
    const double around = a - avirt;
    y = around + bround;
}

inline void split(double a, double& ahi, double& alo) {
    const double c = kSplitter * a;
    const double abig = c - a;
    ahi = c - abig;
    alo = a - ahi;
}

inline void two_product(double a, double b, double& x, double& y) {
    x = a * b;
    double ahi = 0.0, alo = 0.0;
    double bhi = 0.0, blo = 0.0;
    split(a, ahi, alo);
    split(b, bhi, blo);
    const double err1 = x - (ahi * bhi);
    const double err2 = err1 - (alo * bhi);
    const double err3 = err2 - (ahi * blo);
    y = (alo * blo) - err3;
}

inline void two_two_product(double a1, double a0, double b1, double b0, double out[8]) {
    // Accumulate the 4 two-products into an exact expansion.
    double p[2] = {0.0, 0.0};
    std::vector<double> acc;
    acc.reserve(8);
    auto add_term = [&](double x) {
        if (x == 0.0) {
            return;
        }
        double q = x;
        std::vector<double> next;
        next.reserve(acc.size() + 1);
        for (double e : acc) {
            double hi = 0.0, lo = 0.0;
            two_sum(q, e, hi, lo);
            if (lo != 0.0) {
                next.push_back(lo);
            }
            q = hi;
        }
        if (q != 0.0) {
            next.push_back(q);
        }
        acc.swap(next);
    };
    const double as[2] = {a0, a1};
    const double bs[2] = {b0, b1};
    for (double av : as) {
        for (double bv : bs) {
            if (av == 0.0 || bv == 0.0) {
                continue;
            }
            two_product(av, bv, p[1], p[0]);
            add_term(p[0]);
            add_term(p[1]);
        }
    }
    for (int i = 0; i < 8; ++i) {
        out[i] = 0.0;
    }
    const std::size_t n = std::min<std::size_t>(acc.size(), 8);
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = acc[i];
    }
}

std::vector<double> expansion_sum(const std::vector<double>& e, const std::vector<double>& f) {
    std::vector<double> h;
    h.reserve(e.size() + f.size());
    std::size_t ei = 0, fi = 0;
    auto push_next = [&](double q) {
        if (q == 0.0) {
            return;
        }
        if (h.empty()) {
            h.push_back(q);
            return;
        }
        double sum = 0.0, err = 0.0;
        two_sum(h.back(), q, sum, err);
        h.back() = err;
        if (h.back() == 0.0) {
            h.back() = sum;
        } else if (sum != 0.0) {
            h.push_back(sum);
        }
    };
    // Shewchuk's linear-time merge by magnitude.
    while (ei < e.size() || fi < f.size()) {
        double next = 0.0;
        if (fi >= f.size() || (ei < e.size() && std::fabs(e[ei]) <= std::fabs(f[fi]))) {
            next = e[ei++];
        } else {
            next = f[fi++];
        }
        push_next(next);
    }
    return h;
}

std::vector<double> negate_expansion(std::vector<double> e) {
    for (double& v : e) {
        v = -v;
    }
    return e;
}

std::vector<double> scale_expansion(const std::vector<double>& e, double b) {
    if (b == 0.0 || e.empty()) {
        return {};
    }
    std::vector<double> h;
    h.reserve(e.size() * 2);
    double q = 0.0, hh = 0.0;
    two_product(e[0], b, q, hh);
    if (hh != 0.0) {
        h.push_back(hh);
    }
    for (std::size_t i = 1; i < e.size(); ++i) {
        double t = 0.0, ti = 0.0;
        two_product(e[i], b, t, ti);
        double q1 = 0.0, q0 = 0.0;
        two_sum(q, ti, q1, q0);
        if (q0 != 0.0) {
            h.push_back(q0);
        }
        double q2 = 0.0;
        two_sum(t, q1, q, q2);
        if (q2 != 0.0) {
            h.push_back(q2);
        }
    }
    if (q != 0.0) {
        h.push_back(q);
    }
    return h;
}

double expansion_estimate(const std::vector<double>& e) {
    double q = 0.0;
    for (double v : e) {
        q += v;
    }
    return q;
}

// Returns true iff every component is finite (no overflow/NaN occurred during Stage B).
bool all_finite(const std::vector<double>& e) {
    for (double v : e) {
        if (!std::isfinite(v)) {
            return false;
        }
    }
    return true;
}

// Returns true if we have a safe non-subnormal operand range for Stage B expansion math.
bool coords_safe_for_orient_stage_b(const Point2& a, const Point2& b, const Point2& c) {
    const double vals[] = {a.x, a.y, b.x, b.y, c.x, c.y};
    double max_abs = 0.0;
    double min_nonzero = std::numeric_limits<double>::infinity();
    for (double v : vals) {
        const double av = std::fabs(v);
        if (av > max_abs) {
            max_abs = av;
        }
        if (av > 0.0 && av < min_nonzero) {
            min_nonzero = av;
        }
    }
    if (max_abs == 0.0) {
        return true;
    }
    return max_abs <= kOrientSafeMax && min_nonzero >= kOrientSafeMin;
}

// ============================================================================
// Stage C: In-library arbitrary-precision exact dyadic integer (base 2^32)
// ============================================================================

struct BigInt {
    bool neg = false;
    std::vector<std::uint32_t> limbs;  // little-endian base 2^32; empty => zero

    void trim() {
        while (!limbs.empty() && limbs.back() == 0) {
            limbs.pop_back();
        }
        if (limbs.empty()) {
            neg = false;
        }
    }

    bool is_zero() const { return limbs.empty(); }

    int sign() const {
        if (limbs.empty()) {
            return 0;
        }
        return neg ? -1 : 1;
    }

    static BigInt from_u64(std::uint64_t v, bool negative = false) {
        BigInt r;
        r.neg = negative;
        if (v != 0) {
            r.limbs.push_back(static_cast<std::uint32_t>(v & 0xffffffffULL));
            const std::uint32_t hi = static_cast<std::uint32_t>(v >> 32);
            if (hi != 0) {
                r.limbs.push_back(hi);
            }
        }
        r.trim();
        return r;
    }

    void shift_left_bits(std::size_t bits) {
        if (is_zero() || bits == 0) {
            return;
        }
        const std::size_t word_shift = bits / 32;
        const std::size_t bit_shift = bits % 32;
        if (bit_shift != 0) {
            std::uint64_t carry = 0;
            for (std::uint32_t& w : limbs) {
                const std::uint64_t cur = (static_cast<std::uint64_t>(w) << bit_shift) | carry;
                w = static_cast<std::uint32_t>(cur & 0xffffffffULL);
                carry = cur >> 32;
            }
            if (carry != 0) {
                limbs.push_back(static_cast<std::uint32_t>(carry));
            }
        }
        if (word_shift != 0) {
            limbs.insert(limbs.begin(), word_shift, 0U);
        }
    }

    static int cmp_abs(const BigInt& a, const BigInt& b) {
        if (a.limbs.size() != b.limbs.size()) {
            return a.limbs.size() < b.limbs.size() ? -1 : 1;
        }
        for (std::size_t i = a.limbs.size(); i-- > 0;) {
            if (a.limbs[i] != b.limbs[i]) {
                return a.limbs[i] < b.limbs[i] ? -1 : 1;
            }
        }
        return 0;
    }

    static BigInt add_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        const std::size_t n = std::max(a.limbs.size(), b.limbs.size());
        r.limbs.resize(n, 0U);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const std::uint64_t av = i < a.limbs.size() ? a.limbs[i] : 0ULL;
            const std::uint64_t bv = i < b.limbs.size() ? b.limbs[i] : 0ULL;
            const std::uint64_t sum = av + bv + carry;
            r.limbs[i] = static_cast<std::uint32_t>(sum & 0xffffffffULL);
            carry = sum >> 32;
        }
        if (carry != 0) {
            r.limbs.push_back(static_cast<std::uint32_t>(carry));
        }
        r.trim();
        return r;
    }

    static BigInt sub_abs(const BigInt& a, const BigInt& b) {
        // Precondition: |a| >= |b|.
        BigInt r;
        r.limbs.resize(a.limbs.size(), 0U);
        std::int64_t borrow = 0;
        for (std::size_t i = 0; i < a.limbs.size(); ++i) {
            const std::int64_t av = static_cast<std::int64_t>(a.limbs[i]);
            const std::int64_t bv = i < b.limbs.size() ? static_cast<std::int64_t>(b.limbs[i]) : 0;
            std::int64_t diff = av - bv - borrow;
            if (diff < 0) {
                diff += (1LL << 32);
                borrow = 1;
            } else {
                borrow = 0;
            }
            r.limbs[i] = static_cast<std::uint32_t>(diff);
        }
        r.trim();
        return r;
    }

    static BigInt add(const BigInt& a, const BigInt& b) {
        if (a.is_zero()) {
            return b;
        }
        if (b.is_zero()) {
            return a;
        }
        if (a.neg == b.neg) {
            BigInt r = add_abs(a, b);
            r.neg = a.neg;
            r.trim();
            return r;
        }
        const int c = cmp_abs(a, b);
        if (c == 0) {
            return BigInt{};
        }
        if (c > 0) {
            BigInt r = sub_abs(a, b);
            r.neg = a.neg;
            r.trim();
            return r;
        }
        BigInt r = sub_abs(b, a);
        r.neg = b.neg;
        r.trim();
        return r;
    }

    static BigInt sub(const BigInt& a, const BigInt& b) {
        BigInt nb = b;
        if (!nb.is_zero()) {
            nb.neg = !nb.neg;
        }
        return add(a, nb);
    }

    static BigInt mul(const BigInt& a, const BigInt& b) {
        if (a.is_zero() || b.is_zero()) {
            return BigInt{};
        }
        BigInt r;
        r.limbs.assign(a.limbs.size() + b.limbs.size(), 0U);
        for (std::size_t i = 0; i < a.limbs.size(); ++i) {
            std::uint64_t carry = 0;
            for (std::size_t j = 0; j < b.limbs.size(); ++j) {
                const std::uint64_t cur = static_cast<std::uint64_t>(r.limbs[i + j]) +
                                          static_cast<std::uint64_t>(a.limbs[i]) * b.limbs[j] +
                                          carry;
                r.limbs[i + j] = static_cast<std::uint32_t>(cur & 0xffffffffULL);
                carry = cur >> 32;
            }
            if (carry != 0) {
                r.limbs[i + b.limbs.size()] += static_cast<std::uint32_t>(carry);
            }
        }
        r.neg = (a.neg != b.neg);
        r.trim();
        return r;
    }

    std::size_t bit_length() const {
        if (is_zero()) {
            return 0;
        }
        const std::uint32_t top = limbs.back();
        std::size_t bits = (limbs.size() - 1) * 32;
        std::uint32_t tmp = top;
        while (tmp != 0) {
            ++bits;
            tmp >>= 1;
        }
        return bits;
    }

    std::size_t count_trailing_zero_bits() const {
        if (is_zero()) {
            return 0;
        }
        std::size_t tz = 0;
        for (std::uint32_t w : limbs) {
            if (w == 0) {
                tz += 32;
            } else {
                while ((w & 1U) == 0U) {
                    ++tz;
                    w >>= 1;
                }
                break;
            }
        }
        return tz;
    }

    void shift_right_bits(std::size_t bits) {
        if (is_zero() || bits == 0) {
            return;
        }
        const std::size_t word_shift = bits / 32;
        const std::size_t bit_shift = bits % 32;
        if (word_shift >= limbs.size()) {
            limbs.clear();
            neg = false;
            return;
        }
        if (word_shift > 0) {
            limbs.erase(limbs.begin(), limbs.begin() + static_cast<std::ptrdiff_t>(word_shift));
        }
        if (bit_shift > 0) {
            std::uint32_t carry = 0;
            for (std::size_t i = limbs.size(); i-- > 0;) {
                const std::uint32_t next_carry = limbs[i] << (32 - bit_shift);
                limbs[i] = (limbs[i] >> bit_shift) | carry;
                carry = next_carry;
            }
        }
        trim();
    }
};

// Exact dyadic number: value = m * 2^exp.
struct Dyadic {
    BigInt m;
    int exp = 0;

    void normalize() {
        if (m.is_zero()) {
            exp = 0;
            return;
        }
        const std::size_t tz = m.count_trailing_zero_bits();
        if (tz > 0) {
            m.shift_right_bits(tz);
            exp += static_cast<int>(tz);
        }
    }

    static Dyadic from_double(double v) {
        Dyadic d;
        if (v == 0.0) {
            return d;
        }
        const bool neg = std::signbit(v);
        int e = 0;
        const double frac = std::frexp(std::fabs(v), &e);
        // Scale mantissa to exact integer in [2^52, 2^53).
        const double scaled = std::ldexp(frac, 53);
        d.m = BigInt::from_u64(static_cast<std::uint64_t>(scaled), neg);
        d.exp = e - 53;
        d.normalize();
        return d;
    }

    static Dyadic add(const Dyadic& a, const Dyadic& b) {
        if (a.m.is_zero()) {
            return b;
        }
        if (b.m.is_zero()) {
            return a;
        }
        Dyadic r;
        if (a.exp >= b.exp) {
            BigInt am = a.m;
            am.shift_left_bits(static_cast<std::size_t>(a.exp - b.exp));
            r.m = BigInt::add(am, b.m);
            r.exp = b.exp;
        } else {
            BigInt bm = b.m;
            bm.shift_left_bits(static_cast<std::size_t>(b.exp - a.exp));
            r.m = BigInt::add(a.m, bm);
            r.exp = a.exp;
        }
        r.normalize();
        return r;
    }

    static Dyadic sub(const Dyadic& a, const Dyadic& b) {
        Dyadic nb = b;
        if (!nb.m.is_zero()) {
            nb.m.neg = !nb.m.neg;
        }
        return add(a, nb);
    }

    static Dyadic mul(const Dyadic& a, const Dyadic& b) {
        if (a.m.is_zero() || b.m.is_zero()) {
            return Dyadic{};
        }
        Dyadic r;
        r.m = BigInt::mul(a.m, b.m);
        r.exp = a.exp + b.exp;
        r.normalize();
        return r;
    }
};

// Convert exact rational (num / den) with num = num.m * 2^num.exp, den = den.m * 2^den.exp
// to the correctly rounded IEEE-754 double (round-to-nearest, ties-to-even).
double exact_ratio_to_double(const Dyadic& num, const Dyadic& den) {
    if (num.m.is_zero()) {
        return 0.0;
    }
    const bool neg = (num.m.neg != den.m.neg);
    BigInt a = num.m;
    a.neg = false;
    BigInt b = den.m;
    b.neg = false;

    const int diff_exp = num.exp - den.exp;
    const int approx_log2 =
        static_cast<int>(a.bit_length()) - static_cast<int>(b.bit_length()) + diff_exp;

    if (approx_log2 > 1025) {
        return std::numeric_limits<double>::infinity() * (neg ? -1.0 : 1.0);
    }
    if (approx_log2 < -1076) {
        return 0.0;
    }

    // Determine target exponent so that |q| * 2^target_exp is at full double precision.
    // We want 54 bits of quotient precision (53 significand + 1 guard), clamped to -1074.
    int shift = 54 - approx_log2;
    const int target_exp = -shift;
    int total_shift = diff_exp - target_exp;
    if (total_shift >= 0) {
        a.shift_left_bits(static_cast<std::size_t>(total_shift));
    } else {
        b.shift_left_bits(static_cast<std::size_t>(-total_shift));
    }

    // Compute exact integer quotient q = floor(a / b) and whether remainder is non-zero.
    // Since target_exp puts the result near 2^54 (around 55-56 bits), binary long division is tiny.
    BigInt q;
    BigInt rem = a;
    if (BigInt::cmp_abs(rem, b) >= 0) {
        int top = static_cast<int>(rem.bit_length()) - static_cast<int>(b.bit_length());
        for (int k = top; k >= 0; --k) {
            BigInt shifted = b;
            shifted.shift_left_bits(static_cast<std::size_t>(k));
            if (BigInt::cmp_abs(rem, shifted) >= 0) {
                rem = BigInt::sub_abs(rem, shifted);
                BigInt bit = BigInt::from_u64(1ULL);
                bit.shift_left_bits(static_cast<std::size_t>(k));
                q = BigInt::add_abs(q, bit);
            }
        }
    }

    // Normalize q to 53 bits with round-to-nearest ties-to-even.
    int final_exp = target_exp;
    bool sticky = !rem.is_zero();
    while (static_cast<int>(q.bit_length()) > 53 || final_exp < -1074) {
        const bool lsb = !q.limbs.empty() && ((q.limbs[0] & 1U) != 0U);
        q.shift_right_bits(1);
        ++final_exp;
        if (final_exp >= -1074 && static_cast<int>(q.bit_length()) <= 53) {
            if (lsb) {
                const bool q_odd = !q.limbs.empty() && ((q.limbs[0] & 1U) != 0U);
                if (sticky || q_odd) {
                    q = BigInt::add_abs(q, BigInt::from_u64(1ULL));
                }
            }
            break;
        }
        sticky = sticky || lsb;
    }

    // Re-handle carry from rounding up 2^53 - 1 -> 2^53.
    if (static_cast<int>(q.bit_length()) > 53) {
        q.shift_right_bits(1);
        ++final_exp;
    }

    if (q.is_zero()) {
        return 0.0;
    }
    std::uint64_t mant = 0;
    if (!q.limbs.empty()) {
        mant |= static_cast<std::uint64_t>(q.limbs[0]);
    }
    if (q.limbs.size() > 1) {
        mant |= static_cast<std::uint64_t>(q.limbs[1]) << 32;
    }
    const double mag = std::ldexp(static_cast<double>(mant), final_exp);
    return neg ? -mag : mag;
}

Sign orient2d_exact(const Point2& a, const Point2& b, const Point2& c) {
    const Dyadic ax = Dyadic::from_double(a.x);
    const Dyadic ay = Dyadic::from_double(a.y);
    const Dyadic bx = Dyadic::from_double(b.x);
    const Dyadic by = Dyadic::from_double(b.y);
    const Dyadic cx = Dyadic::from_double(c.x);
    const Dyadic cy = Dyadic::from_double(c.y);

    const Dyadic acx = Dyadic::sub(ax, cx);
    const Dyadic bcy = Dyadic::sub(by, cy);
    const Dyadic acy = Dyadic::sub(ay, cy);
    const Dyadic bcx = Dyadic::sub(bx, cx);
    const Dyadic det = Dyadic::sub(Dyadic::mul(acx, bcy), Dyadic::mul(acy, bcx));
    return sign_of(det.m.sign());
}

Sign incircle_exact(const Point2& a, const Point2& b, const Point2& c, const Point2& d) {
    const Dyadic ax = Dyadic::sub(Dyadic::from_double(a.x), Dyadic::from_double(d.x));
    const Dyadic ay = Dyadic::sub(Dyadic::from_double(a.y), Dyadic::from_double(d.y));
    const Dyadic bx = Dyadic::sub(Dyadic::from_double(b.x), Dyadic::from_double(d.x));
    const Dyadic by = Dyadic::sub(Dyadic::from_double(b.y), Dyadic::from_double(d.y));
    const Dyadic cx = Dyadic::sub(Dyadic::from_double(c.x), Dyadic::from_double(d.x));
    const Dyadic cy = Dyadic::sub(Dyadic::from_double(c.y), Dyadic::from_double(d.y));

    const Dyadic alift = Dyadic::add(Dyadic::mul(ax, ax), Dyadic::mul(ay, ay));
    const Dyadic blift = Dyadic::add(Dyadic::mul(bx, bx), Dyadic::mul(by, by));
    const Dyadic clift = Dyadic::add(Dyadic::mul(cx, cx), Dyadic::mul(cy, cy));

    const Dyadic ab = Dyadic::sub(Dyadic::mul(ax, by), Dyadic::mul(ay, bx));
    const Dyadic bc = Dyadic::sub(Dyadic::mul(bx, cy), Dyadic::mul(by, cx));
    const Dyadic ca = Dyadic::sub(Dyadic::mul(cx, ay), Dyadic::mul(cy, ax));

    const Dyadic det = Dyadic::add(Dyadic::add(Dyadic::mul(alift, bc), Dyadic::mul(blift, ca)),
                                   Dyadic::mul(clift, ab));
    return sign_of(det.m.sign());
}

}  // namespace

Sign orient2d(const Point2& a, const Point2& b, const Point2& c) {
    // Stage A: fast double estimate with Shewchuk error bound.
    const double detleft = (a.x - c.x) * (b.y - c.y);
    const double detright = (a.y - c.y) * (b.x - c.x);
    const double det = detleft - detright;

    if (g_fast_only) {
        ++g_stats.fast;
        return std::isnan(det) ? Sign::Zero : sign_of(det);
    }

    double detsum = 0.0;
    bool same_sign = false;
    if (detleft > 0.0 && detright > 0.0) {
        detsum = detleft + detright;
        same_sign = true;
    } else if (detleft < 0.0 && detright < 0.0) {
        detsum = -detleft - detright;
        same_sign = true;
    } else if (detleft == 0.0 && detright == 0.0) {
        // Guard against underflow to 0 on subnormal inputs.
        if (coords_safe_for_orient_stage_b(a, b, c)) {
            const double adx = a.x - c.x;
            const double bdy = b.y - c.y;
            const double ady = a.y - c.y;
            const double bdx = b.x - c.x;
            if ((adx == 0.0 || bdy == 0.0 || std::fabs(adx * bdy) > 0.0) &&
                (ady == 0.0 || bdx == 0.0 || std::fabs(ady * bdx) > 0.0)) {
                ++g_stats.fast;
                return Sign::Zero;
            }
        }
    } else {
        // Opposite signs: no cancellation, sign is guaranteed if finite and non-subnormal.
        if (std::isfinite(det) && std::fabs(det) > 1e-290 &&
            coords_safe_for_orient_stage_b(a, b, c)) {
            ++g_stats.fast;
            return sign_of(det);
        }
    }

    if (same_sign && std::isfinite(detsum) && std::isfinite(det)) {
        const double errbound = kCcwErrBoundA * detsum;
        if (std::fabs(det) > errbound && detsum < 1e290 && std::fabs(det) > 1e-290) {
            ++g_stats.fast;
            return sign_of(det);
        }
    }

    // Stage B: exact expansion arithmetic when coordinates are in safe non-overflow range.
    if (coords_safe_for_orient_stage_b(a, b, c)) {
        double acx1 = 0.0, acx0 = 0.0;
        double bcy1 = 0.0, bcy0 = 0.0;
        double acy1 = 0.0, acy0 = 0.0;
        double bcx1 = 0.0, bcx0 = 0.0;
        two_diff(a.x, c.x, acx1, acx0);
        two_diff(b.y, c.y, bcy1, bcy0);
        two_diff(a.y, c.y, acy1, acy0);
        two_diff(b.x, c.x, bcx1, bcx0);

        double prod_l[8] = {0.0};
        double prod_r[8] = {0.0};
        two_two_product(acx1, acx0, bcy1, bcy0, prod_l);
        two_two_product(acy1, acy0, bcx1, bcx0, prod_r);

        std::vector<double> vl(prod_l, prod_l + 8);
        std::vector<double> vr(prod_r, prod_r + 8);
        if (all_finite(vl) && all_finite(vr)) {
            const std::vector<double> exact_exp = expansion_sum(vl, negate_expansion(vr));
            if (all_finite(exact_exp)) {
                const double est = expansion_estimate(exact_exp);
                if (est != 0.0 || exact_exp.empty()) {
                    ++g_stats.adaptive;
                    return sign_of(est);
                }
            }
        }
    }

    // Stage C: in-library exact arbitrary-precision dyadic fallback.
    ++g_stats.exact;
    return orient2d_exact(a, b, c);
}

Sign incircle(const Point2& a, const Point2& b, const Point2& c, const Point2& d) {
    // Stage A: fast double estimate with Shewchuk error bound.
    const double adx = a.x - d.x;
    const double ady = a.y - d.y;
    const double bdx = b.x - d.x;
    const double bdy = b.y - d.y;
    const double cdx = c.x - d.x;
    const double cdy = c.y - d.y;

    const double bdxcdy = bdx * cdy;
    const double cdxbdy = cdx * bdy;
    const double alift = adx * adx + ady * ady;

    const double cdxady = cdx * ady;
    const double adxcdy = adx * cdy;
    const double blift = bdx * bdx + bdy * bdy;

    const double adxbdy = adx * bdy;
    const double bdxady = bdx * ady;
    const double clift = cdx * cdx + cdy * cdy;

    const double det =
        alift * (bdxcdy - cdxbdy) + blift * (cdxady - adxcdy) + clift * (adxbdy - bdxady);

    if (g_fast_only) {
        ++g_stats.fast;
        return std::isnan(det) ? Sign::Zero : sign_of(det);
    }

    const double permanent = (std::fabs(bdxcdy) + std::fabs(cdxbdy)) * alift +
                             (std::fabs(cdxady) + std::fabs(adxcdy)) * blift +
                             (std::fabs(adxbdy) + std::fabs(bdxady)) * clift;

    // Guard Stage A against intermediate degree-4 underflow/overflow on coordinate diffs.
    const double diffs[] = {adx, ady, bdx, bdy, cdx, cdy};
    bool diffs_safe_fast = true;
    for (double v : diffs) {
        const double av = std::fabs(v);
        if (av > 0.0 && (av < 1e-60 || av > 1e60)) {
            diffs_safe_fast = false;
            break;
        }
    }

    if (diffs_safe_fast && std::isfinite(det) && std::isfinite(permanent) && permanent > 0.0 &&
        permanent < 1e290 && std::fabs(det) > 1e-290) {
        const double errbound = kIccErrBoundA * permanent;
        if (std::fabs(det) > errbound) {
            ++g_stats.fast;
            return sign_of(det);
        }
    }

    // Stage B: expansion arithmetic for safe intermediate coordinate magnitudes.
    const double coords[] = {a.x, a.y, b.x, b.y, c.x, c.y, d.x, d.y};
    double max_abs = 0.0;
    double min_nonzero = std::numeric_limits<double>::infinity();
    for (double v : coords) {
        const double av = std::fabs(v);
        if (av > max_abs) {
            max_abs = av;
        }
        if (av > 0.0 && av < min_nonzero) {
            min_nonzero = av;
        }
    }
    if (max_abs == 0.0) {
        ++g_stats.adaptive;
        return Sign::Zero;
    }
    if (max_abs <= kIncircleSafeMax && min_nonzero >= kIncircleSafeMin) {
        double adx1 = 0.0, adx0 = 0.0, ady1 = 0.0, ady0 = 0.0;
        double bdx1 = 0.0, bdx0 = 0.0, bdy1 = 0.0, bdy0 = 0.0;
        double cdx1 = 0.0, cdx0 = 0.0, cdy1 = 0.0, cdy0 = 0.0;
        two_diff(a.x, d.x, adx1, adx0);
        two_diff(a.y, d.y, ady1, ady0);
        two_diff(b.x, d.x, bdx1, bdx0);
        two_diff(b.y, d.y, bdy1, bdy0);
        two_diff(c.x, d.x, cdx1, cdx0);
        two_diff(c.y, d.y, cdy1, cdy0);

        auto det2 = [](double x1, double x0, double y1, double y0, double u1, double u0, double v1,
                       double v0) {
            double p1[8] = {0.0}, p2[8] = {0.0};
            two_two_product(x1, x0, y1, y0, p1);
            two_two_product(u1, u0, v1, v0, p2);
            return expansion_sum(std::vector<double>(p1, p1 + 8),
                                 negate_expansion(std::vector<double>(p2, p2 + 8)));
        };
        auto sq_sum = [](double x1, double x0, double y1, double y0) {
            double px[8] = {0.0}, py[8] = {0.0};
            two_two_product(x1, x0, x1, x0, px);
            two_two_product(y1, y0, y1, y0, py);
            return expansion_sum(std::vector<double>(px, px + 8), std::vector<double>(py, py + 8));
        };
        auto mul_exp = [](const std::vector<double>& lhs, const std::vector<double>& rhs) {
            std::vector<double> acc;
            for (double r : rhs) {
                if (r == 0.0) {
                    continue;
                }
                acc = expansion_sum(acc, scale_expansion(lhs, r));
            }
            return acc;
        };

        const auto bc = det2(bdx1, bdx0, cdy1, cdy0, bdy1, bdy0, cdx1, cdx0);
        const auto ca = det2(cdx1, cdx0, ady1, ady0, cdy1, cdy0, adx1, adx0);
        const auto ab = det2(adx1, adx0, bdy1, bdy0, ady1, ady0, bdx1, bdx0);

        const auto la = sq_sum(adx1, adx0, ady1, ady0);
        const auto lb = sq_sum(bdx1, bdx0, bdy1, bdy0);
        const auto lc = sq_sum(cdx1, cdx0, cdy1, cdy0);

        const auto total =
            expansion_sum(expansion_sum(mul_exp(la, bc), mul_exp(lb, ca)), mul_exp(lc, ab));
        if (all_finite(total)) {
            const double est = expansion_estimate(total);
            // Never return Sign::Zero from Stage B on possible degree-4 underflow:
            // let Stage C exact arithmetic certify true zero and subnormal signs.
            if (est != 0.0 && std::fabs(est) > 1e-290) {
                ++g_stats.adaptive;
                return sign_of(est);
            }
        }
    }

    // Stage C: in-library exact arbitrary-precision dyadic fallback.
    ++g_stats.exact;
    return incircle_exact(a, b, c, d);
}

std::optional<Point2> circumcenter(const Point2& a, const Point2& b, const Point2& c) {
    // Shift origin to `a` and compute exact numerator/denominator via dyadic arithmetic.
    const Dyadic ax = Dyadic::from_double(a.x);
    const Dyadic ay = Dyadic::from_double(a.y);
    const Dyadic bx = Dyadic::sub(Dyadic::from_double(b.x), ax);
    const Dyadic by = Dyadic::sub(Dyadic::from_double(b.y), ay);
    const Dyadic cx = Dyadic::sub(Dyadic::from_double(c.x), ax);
    const Dyadic cy = Dyadic::sub(Dyadic::from_double(c.y), ay);

    const Dyadic det = Dyadic::sub(Dyadic::mul(bx, cy), Dyadic::mul(by, cx));
    if (det.m.is_zero()) {
        return std::nullopt;
    }

    Dyadic two_det = det;
    two_det.exp += 1;  // 2 * (bx*cy - by*cx)

    const Dyadic b2 = Dyadic::add(Dyadic::mul(bx, bx), Dyadic::mul(by, by));
    const Dyadic c2 = Dyadic::add(Dyadic::mul(cx, cx), Dyadic::mul(cy, cy));

    // x = ax + (cy*b2 - by*c2) / (2*det) = (ax * 2*det + cy*b2 - by*c2) / (2*det)
    const Dyadic num_ux = Dyadic::sub(Dyadic::mul(cy, b2), Dyadic::mul(by, c2));
    const Dyadic num_uy = Dyadic::sub(Dyadic::mul(bx, c2), Dyadic::mul(cx, b2));
    const Dyadic full_x = Dyadic::add(Dyadic::mul(ax, two_det), num_ux);
    const Dyadic full_y = Dyadic::add(Dyadic::mul(ay, two_det), num_uy);

    const double rx = exact_ratio_to_double(full_x, two_det);
    const double ry = exact_ratio_to_double(full_y, two_det);
    if (!std::isfinite(rx) || !std::isfinite(ry)) {
        return std::nullopt;
    }
    return Point2{normalize_zero(rx), normalize_zero(ry)};
}

const EscalationStats& escalation_stats() {
    return g_stats;
}

void reset_escalation_stats() {
    g_stats = EscalationStats{};
}

void set_fast_only(bool enabled) {
    g_fast_only = enabled;
}

bool fast_only() {
    return g_fast_only;
}

}  // namespace geo
