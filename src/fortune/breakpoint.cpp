/**
 * @file breakpoint.cpp
 * @brief Implementation of parabola-intersection breakpoint math (Spec 04 R4).
 */
#include "fortune/breakpoint.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fortune::breakpoint {

double x_of(const geo::Point2& fl, const geo::Point2& fr, double sweep_y) {
    const double dly = fl.y - sweep_y;
    const double dry = fr.y - sweep_y;

    // Both foci lie on the sweepline: vertical bisector at their midpoint.
    if (dly == 0.0 && dry == 0.0) {
        return 0.5 * (fl.x + fr.x);
    }
    // Left focus just entered on the sweepline: its parabola is a vertical ray at fl.x.
    if (dly == 0.0) {
        return fl.x;
    }
    // Right focus just entered on the sweepline: its parabola is a vertical ray at fr.x.
    if (dry == 0.0) {
        return fr.x;
    }
    // Equal focus heights or sweep distances that round equal: vertical bisector at midpoint.
    if (fl.y == fr.y || dly == dry) {
        return 0.5 * (fl.x + fr.x);
    }

    // Multiply Q(x') by 2*dly*dry (> 0) so Q'(x') still has the same sign:
    //   P(x') = a*x'^2 + b*x' + c, where a = dry - dly, b = 2*dx*dly,
    //   c = dly*(dly*dry - dx*dx - dry*dry).
    const double dx = fr.x - fl.x;
    const double a = dry - dly;
    const double b = 2.0 * dx * dly;
    const double c = dly * (dly * dry - dx * dx - dry * dry);

    // Multiply Q(x') by 2*dly*dry (> 0) so Q'(x') still has the same sign:
    //   P(x') = a*x'^2 + b*x' + c, where a = dry - dly.
    // The breakpoint transitioning from fl below fr (left) to fr below fl (right) has P'(x') > 0,
    // which is always x' = (-b + sqrt(disc)) / (2*a).
    const double disc = b * b - 4.0 * a * c;
    const double sq = std::sqrt(std::max(0.0, disc));
    const double x_local = (-b + sq) / (2.0 * a);
    if (!std::isfinite(x_local)) {
        return a > 0.0 ? std::numeric_limits<double>::infinity()
                       : -std::numeric_limits<double>::infinity();
    }
    return fl.x + x_local;
}

}  // namespace fortune::breakpoint
