/**
 * @file breakpoint.hpp
 * @brief Parabola-intersection breakpoint math for Fortune's beach line (Spec 04 R4).
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_BREAKPOINT_HPP
#define DELAUNAY_FORTUNE_FORTUNE_BREAKPOINT_HPP

#include "geo/point.hpp"

namespace fortune::breakpoint {

/**
 * Compute the x-coordinate where the parabolas of adjacent foci `fl` (left) and `fr` (right)
 * meet for directrix `y = sweep_y`. Handles equal-focus-y vertical rays and sites lying
 * directly on the sweepline.
 */
double x_of(const geo::Point2& fl, const geo::Point2& fr, double sweep_y);

}  // namespace fortune::breakpoint

#endif  // DELAUNAY_FORTUNE_FORTUNE_BREAKPOINT_HPP
