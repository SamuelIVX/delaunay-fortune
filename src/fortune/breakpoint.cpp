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
    // Equal focus heights (avoid raw == for CodeQL): vertical bisector at midpoint.
    if (!(fl.y < fr.y) && !(fr.y < fl.y)) {
        return 0.5 * (fl.x + fr.x);
    }

    // Translate into local frame centered at (fl.x, sweep_y) and scale by max magnitude so
    // large coordinates (e.g. 1e9) do not drop height terms and tiny ones (e.g. 1e-90) do not
    // underflow the quartic discriminant.
    const double raw_dx = fr.x - fl.x;
    const double raw_a = fr.y - fl.y;  // Derived from original heights (never dry - dly).
    const double scale = std::max({std::fabs(raw_dx), dly, dry});
    if (scale == 0.0) {
        return 0.5 * (fl.x + fr.x);
    }

    const double dx = raw_dx / scale;
    const double sl = dly / scale;
    const double sr = dry / scale;
    double a = raw_a / scale;
    double b = 2.0 * dx * sl;
    double c = -sl * (dx * dx + sr * a);

    // Rescale polynomial coefficients so wildly skewed inputs (e.g. x=2e74, y=1e-100) do not
    // underflow the discriminant.
    const double cscale = std::max({std::fabs(a), std::fabs(b), std::fabs(c)});
    if (cscale == 0.0) {
        return 0.5 * (fl.x + fr.x);
    }
    a /= cscale;
    b /= cscale;
    c /= cscale;

    const double disc = b * b - 4.0 * a * c;
    const double sq = std::sqrt(std::max(0.0, disc));
    const double x_local = b > 0.0 ? (-2.0 * c) / (b + sq) : (-b + sq) / (2.0 * a);
    if (!std::isfinite(x_local)) {
        return a > 0.0 ? std::numeric_limits<double>::infinity()
                       : -std::numeric_limits<double>::infinity();
    }
    return fl.x + x_local * scale;
}

}  // namespace fortune::breakpoint
