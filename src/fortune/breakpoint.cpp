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
    // Equal focus heights: linear vertical bisector.
    if (fl.y == fr.y) {
        return 0.5 * (fl.x + fr.x);
    }

    // General case: solve Q(x) = f_L(x) - f_R(x) = A x^2 + B x + C = 0.
    // Picking (-B + sqrt(disc)) / (2A) always selects the root where Q'(x) > 0, i.e. the
    // transition from f_L below f_R (left) to f_R below f_L (right), for both A > 0 and A < 0.
    const double af = 1.0 / (2.0 * dly);
    const double bf = 1.0 / (2.0 * dry);
    const double a = af - bf;
    const double b = -2.0 * (af * fl.x - bf * fr.x);
    const double c = af * (fl.x * fl.x + fl.y * fl.y - sweep_y * sweep_y) -
                     bf * (fr.x * fr.x + fr.y * fr.y - sweep_y * sweep_y);

    const double disc = b * b - 4.0 * a * c;
    const double root = (-b + std::sqrt(std::max(0.0, disc))) / (2.0 * a);
    if (!std::isfinite(root)) {
        return a > 0.0 ? std::numeric_limits<double>::infinity()
                       : -std::numeric_limits<double>::infinity();
    }
    return root;
}

}  // namespace fortune::breakpoint
