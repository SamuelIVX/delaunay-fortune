/**
 * @file predicates_test.cpp
 * @brief Unit tests for Spec 01 geometric predicates, circumcenter, and fast_only toggle.
 */
#include "geo/predicates.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <random>

#include "exact/exact_reference.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* name, const char* detail = "") {
    if (!cond) {
        std::cerr << "FAIL: " << name;
        if (detail[0] != '\0') {
            std::cerr << " (" << detail << ")";
        }
        std::cerr << "\n";
        ++g_failures;
    }
}

void test_orient2d_basic_and_collinear() {
    using geo::Point2;
    using geo::Sign;

    check(geo::orient2d({0, 0}, {1, 0}, {0, 1}) == Sign::Positive, "orient2d CCW");
    check(geo::orient2d({0, 0}, {0, 1}, {1, 0}) == Sign::Negative, "orient2d CW");
    check(geo::orient2d({0, 0}, {1, 1}, {2, 2}) == Sign::Zero, "orient2d collinear");
    check(geo::orient2d({0, 0}, {1, 0}, {5, 0}) == Sign::Zero, "orient2d horizontal collinear");

    // Determinant = 2^200 (exceeds __int128): verifies multi-limb exact arithmetic.
    const double big = std::ldexp(1.0, 100);
    check(geo::orient2d({0, 0}, {big, 0}, {0, big}) == Sign::Positive, "orient2d 2^200 pos");
    check(geo::orient2d({0, 0}, {0, big}, {big, 0}) == Sign::Negative, "orient2d 2^200 neg");

    // Extreme finite scale near boundary.
    const double extreme = 1e75;
    check(geo::orient2d({0, 0}, {extreme, 0}, {0, extreme}) == Sign::Positive, "orient2d 1e75 pos");
    check(geo::orient2d({-extreme, -extreme}, {0, 0}, {extreme, extreme}) == Sign::Zero,
          "orient2d 1e75 collinear");

    // Uniform random vs exact reference.
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> dist(-1000.0, 1000.0);
    for (int i = 0; i < 5000; ++i) {
        Point2 a{dist(rng), dist(rng)};
        Point2 b{dist(rng), dist(rng)};
        Point2 c{dist(rng), dist(rng)};
        check(geo::orient2d(a, b, c) == exact_ref::orient2d_exact_ref(a, b, c),
              "orient2dSignMatchesExact_onUniformRandom");
    }
}

void test_incircle_basic_and_cocircular() {
    using geo::Point2;
    using geo::Sign;

    // Unit square corners are cocircular.
    check(geo::incircle({0, 0}, {1, 0}, {1, 1}, {0, 1}) == Sign::Zero,
          "incircle unit square cocircular");
    check(geo::incircle({0, 0}, {1, 0}, {1, 1}, {0.5, 0.5}) == Sign::Positive,
          "incircle center inside");
    check(geo::incircle({0, 0}, {1, 0}, {1, 1}, {2.0, 2.0}) == Sign::Negative,
          "incircle far outside");
    // Reversed triangle orientation (CW) flips sign.
    check(geo::incircle({1, 1}, {1, 0}, {0, 0}, {0.5, 0.5}) == Sign::Negative,
          "incircle CW flips sign");

    // Random vs exact reference.
    std::mt19937_64 rng(99);
    std::uniform_real_distribution<double> dist(-50.0, 50.0);
    for (int i = 0; i < 2000; ++i) {
        Point2 a{dist(rng), dist(rng)};
        Point2 b{dist(rng), dist(rng)};
        Point2 c{dist(rng), dist(rng)};
        Point2 d{dist(rng), dist(rng)};
        check(geo::incircle(a, b, c, d) == exact_ref::incircle_exact_ref(a, b, c, d),
              "incircleSignMatchesExact_onUniformRandom");
    }
}

void test_escalation_paths() {
    using geo::Point2;
    using geo::Sign;

    geo::set_fast_only(false);
    geo::reset_escalation_stats();

    // Far-from-zero resolves on Stage A fast path.
    check(geo::orient2d({0, 0}, {10, 0}, {0, 10}) == Sign::Positive, "fast path orient2d");
    auto s = geo::escalation_stats();
    check(s.fast == 1 && s.adaptive == 0 && s.exact == 0, "fastPathTakenWhenEstimateFarFromZero");

    // Near-collinear perturbed input forces escalation past Stage A.
    geo::reset_escalation_stats();
    Point2 a{0.5, 0.5};
    Point2 b{12.0, 12.0};
    Point2 c{24.0, std::nextafter(24.0, std::numeric_limits<double>::infinity())};
    check(geo::orient2d(a, b, c) == Sign::Positive, "escalates near collinear positive");
    check(geo::orient2d(a, b, c) == exact_ref::orient2d_exact_ref(a, b, c),
          "escalates near collinear sign");
    s = geo::escalation_stats();
    check(s.adaptive + s.exact > 0, "escalatesToExact_onPerturbedCollinearNearZero");

    // Stage A intermediate underflow regression: cross products underflow before alift multiply.
    const Point2 u_a{0x1p240, 0.0};
    const Point2 u_b{0x1p-79, 0x1.8p-1000};
    const Point2 u_c{0x1p-80, 0x1p-1000};
    const Point2 u_d{0.0, 0.0};
    check(geo::incircle(u_a, u_b, u_c, u_d) == Sign::Positive,
          "incircle Stage A intermediate underflow returns Positive");
    const double s_val = std::ldexp(1.0, -232);
    const double u_val = std::ldexp(1.0, -284);
    const Point2 su_a{s_val, s_val};
    const Point2 su_b{s_val + 4.0 * u_val, s_val};
    const Point2 su_c{s_val, s_val + 4.0 * u_val};
    const Point2 su_d{s_val + u_val, s_val + u_val};
    check(geo::incircle(su_a, su_b, su_c, su_d) == Sign::Positive,
          "incircle degree-4 underflow escalates to Stage C");

    // Subnormal coordinate input hits exact Stage C cleanly.
    geo::reset_escalation_stats();
    const double sub = std::numeric_limits<double>::denorm_min();
    Point2 s1{0.0, 0.0};
    Point2 s2{1.0, 0.0};
    Point2 s3{2.0, sub};
    check(geo::orient2d(s1, s2, s3) == Sign::Positive, "subnormal orient2d pos");
    s = geo::escalation_stats();
    check(s.exact > 0, "subnormal escalates to Stage C");
}

void test_circumcenter() {
    using geo::Point2;

    // Right triangle with exact center (0.5, 0.5).
    auto cc = geo::circumcenter({0, 0}, {1, 0}, {0, 1});
    check(cc.has_value(), "circumcenter present");
    if (cc) {
        auto dist2 = [](Point2 p, Point2 q) {
            const double dx = p.x - q.x;
            const double dy = p.y - q.y;
            return dx * dx + dy * dy;
        };
        const double d0 = dist2(*cc, {0, 0});
        const double d1 = dist2(*cc, {1, 0});
        const double d2 = dist2(*cc, {0, 1});
        const double mean = (d0 + d1 + d2) / 3.0;
        check(std::fabs(d0 - d1) <= 1e-9 * mean && std::fabs(d1 - d2) <= 1e-9 * mean,
              "circumcenterEquidistantWithinTolerance");
    }

    // Collinear returns nullopt.
    check(!geo::circumcenter({0, 0}, {1, 1}, {2, 2}).has_value(),
          "circumcenterReturnsNullopt_onCollinearSites");

    // Unrepresentable / overflowing center returns nullopt.
    const double sub = std::numeric_limits<double>::denorm_min();
    check(!geo::circumcenter({0, 0}, {1, 0}, {2, sub}).has_value(),
          "circumcenterOverflowReturnsNullopt");

    // Subnormal ties-to-even rounding regression: exact center is (1.5*t, 1.5*t) -> (2*t, 2*t).
    auto sub_cc = geo::circumcenter({0.0, 0.0}, {3.0 * sub, 0.0}, {0.0, 3.0 * sub});
    check(sub_cc.has_value() && sub_cc->x == 2.0 * sub && sub_cc->y == 2.0 * sub,
          "subnormal circumcenter ties-to-even rounding");

    // 54-bit quotient at final_exp == -1074 rounding regression.
    const double s_min = 0x1p-1022;
    auto min_cc = geo::circumcenter({0.0, 0.0}, {s_min, 0.0}, {2.0 * s_min, 5.0 * s_min});
    check(min_cc.has_value() && min_cc->y == 0x1.599999999999ap-1021,
          "circumcenter 54-bit subnormal rounding");

    // Representable-nearest center for (1,1), (1+2^-52,1), (1,1+2^-52) is finite and within 1 ULP.
    const double u = std::ldexp(1.0, -52);
    auto tight = geo::circumcenter({1.0, 1.0}, {1.0 + u, 1.0}, {1.0, 1.0 + u});
    check(tight.has_value(), "tight circumcenter present");
    if (tight) {
        check(std::isfinite(tight->x) && std::isfinite(tight->y), "tight circumcenter finite");
        check(std::fabs(tight->x - 1.0) <= u && std::fabs(tight->y - 1.0) <= u,
              "tight circumcenter within 1 ULP");
    }
}

void test_coincident_and_signed_zero() {
    using geo::Point2;
    using geo::Sign;

    check(geo::orient2d({1, 2}, {1, 2}, {3, 4}) == Sign::Zero, "orient2d repeated ab");
    check(geo::orient2d({1, 2}, {3, 4}, {1, 2}) == Sign::Zero, "orient2d repeated ac");
    check(geo::orient2d({1, 2}, {3, 4}, {3, 4}) == Sign::Zero, "orient2d repeated bc");
    check(geo::orient2d({-0.0, 0.0}, {0.0, -0.0}, {1.0, 1.0}) == Sign::Zero,
          "orient2d signed zero");
    check(geo::incircle({1, 2}, {1, 2}, {3, 4}, {5, 6}) == Sign::Zero, "incircle repeated ab");

    Point2 pz{+0.0, +0.0};
    Point2 nz{-0.0, -0.0};
    check(pz == nz && !(pz != nz), "Point2 signed-zero equality");
}

void test_fast_only_toggle() {
    using geo::Point2;

    geo::reset_escalation_stats();
    geo::set_fast_only(true);
    check(geo::fast_only(), "fast_only enabled");

    // Near-collinear input that normally escalates must stay on Stage A while fast_only is true.
    const double sub = std::numeric_limits<double>::denorm_min();
    (void)geo::orient2d({0.0, 0.0}, {1.0, 0.0}, {2.0, sub});
    auto s_fast = geo::escalation_stats();
    check(s_fast.fast == 1 && s_fast.adaptive == 0 && s_fast.exact == 0, "fastOnlySkipsEscalation");

    // Restoring false re-enables exact escalation.
    geo::set_fast_only(false);
    check(!geo::fast_only(), "fast_only restored false");
    geo::reset_escalation_stats();
    check(geo::orient2d({0.0, 0.0}, {1.0, 0.0}, {2.0, sub}) == geo::Sign::Positive,
          "exact restored after fast_only off");
    auto s_exact = geo::escalation_stats();
    check(s_exact.exact > 0, "exact counter incremented after restore");
}

}  // namespace

int main() {
    test_orient2d_basic_and_collinear();
    test_incircle_basic_and_cocircular();
    test_escalation_paths();
    test_circumcenter();
    test_coincident_and_signed_zero();
    test_fast_only_toggle();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "predicates_test: all checks passed.\n";
    return 0;
}
