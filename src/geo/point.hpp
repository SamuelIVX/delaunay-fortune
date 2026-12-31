/**
 * @file point.hpp
 * @brief Shared 2D point value type and sign enum for geometric predicates (Spec 01).
 */
#ifndef DELAUNAY_FORTUNE_GEO_POINT_HPP
#define DELAUNAY_FORTUNE_GEO_POINT_HPP

namespace geo {

/// Normalize IEEE-754 signed zero (-0.0 -> +0.0) so equality and hashing agree.
inline double normalize_zero(double v) {
    return v == 0.0 ? 0.0 : v;
}

/// Shared 2D point value type (POD, trivially copyable, C++17).
struct Point2 {
    double x = 0.0;
    double y = 0.0;

    /// Exact numeric equality with signed-zero normalization (-0.0 == +0.0), matching dedup.
    bool operator==(const Point2& other) const {
        return x == other.x && y == other.y;
    }

    bool operator!=(const Point2& other) const {
        return !(*this == other);
    }
};

/// Predicate sign result. Callers branch on sign only, never on raw determinant magnitude.
enum class Sign : int {
    Negative = -1,
    Zero = 0,
    Positive = 1,
};

}  // namespace geo

#endif  // DELAUNAY_FORTUNE_GEO_POINT_HPP
