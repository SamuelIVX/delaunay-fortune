/**
 * @file predicates.hpp
 * @brief Adaptive-precision geometric predicates and circumcenter (Spec 01, OC-1).
 */
#ifndef DELAUNAY_FORTUNE_GEO_PREDICATES_HPP
#define DELAUNAY_FORTUNE_GEO_PREDICATES_HPP

#include <cstdint>
#include <optional>

#include "geo/point.hpp"

namespace geo {

/**
 * Left-turn / signed-area test.
 * @returns Sign::Positive iff c is strictly left of directed line a -> b (CCW),
 *          Sign::Negative iff strictly right, Sign::Zero iff exactly collinear.
 *          When fast_only() is false, matches the exact rational determinant sign.
 */
Sign orient2d(const Point2& a, const Point2& b, const Point2& c);

/**
 * Empty-circumcircle test; requires a, b, c in counter-clockwise order.
 * @returns Sign::Positive iff d is strictly inside circumcircle(a, b, c),
 *          Sign::Negative iff strictly outside, Sign::Zero iff exactly cocircular.
 *          When fast_only() is false, matches the exact 3x3 lifted-paraboloid determinant sign.
 */
Sign incircle(const Point2& a, const Point2& b, const Point2& c, const Point2& d);

/**
 * Circumcenter of triangle (a, b, c).
 * @returns Rounded center within 1 ULP of the exact center, or std::nullopt iff
 *          a, b, c are collinear or the center overflows finite double range.
 */
std::optional<Point2> circumcenter(const Point2& a, const Point2& b, const Point2& c);

/// Thread-local escalation counters for benchmarking Stage A/B/C split (Spec 01 R9).
struct EscalationStats {
    std::uint64_t fast = 0;
    std::uint64_t adaptive = 0;
    std::uint64_t exact = 0;
};

const EscalationStats& escalation_stats();
void reset_escalation_stats();

/**
 * Thread-local predicate-mode toggle (Spec 01 R14, consumed by Spec 08 R6).
 * Default false (full adaptive + exact escalation). When true, returns Stage A
 * plain-double sign estimate directly.
 */
void set_fast_only(bool enabled);
bool fast_only();

}  // namespace geo

#endif  // DELAUNAY_FORTUNE_GEO_PREDICATES_HPP
