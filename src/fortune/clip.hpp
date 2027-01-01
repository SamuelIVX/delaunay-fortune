/**
 * @file clip.hpp
 * @brief Axis-aligned bounding-box clipping for unbounded Voronoi DCELs (Spec 06).
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_CLIP_HPP
#define DELAUNAY_FORTUNE_FORTUNE_CLIP_HPP

#include <optional>
#include <utility>
#include <vector>

#include "dcel/dcel.hpp"
#include "geo/point.hpp"

namespace fortune::clip {

struct Box {
    double xmin;
    double ymin;
    double xmax;
    double ymax;
};

/// Enclose all input sites and finite Voronoi vertices/ray origins expanded by
/// max(max(width, height) * frac, min_abs). Returns std::nullopt on empty input or overflow.
std::optional<Box> bounding_box(const std::vector<geo::Point2>& sites, const dcel::Dcel& diagram,
                                double frac = 0.10, double min_abs = 1.0);

/// Intersect ray origin + t * dir (t >= 0) with box. Returns exit point if origin is inside/on
/// the box, entry point if origin is outside, or std::nullopt if disjoint or dir is zero.
std::optional<geo::Point2> ray_box_intersection(const geo::Point2& origin, const geo::Point2& dir,
                                                const Box& box);

/// Clip finite segment [a, b] against box using Liang-Barsky. Returns std::nullopt if disjoint
/// or degenerate (zero-length / corner-only touch).
std::optional<std::pair<geo::Point2, geo::Point2>> clip_segment(geo::Point2 a, geo::Point2 b,
                                                                const Box& box);

/// Clip all rays and exterior segments of diagram to box and close boundary cells along box edges
/// with outer face incident_face == -1.
void clip_to_box(const std::vector<geo::Point2>& sites, dcel::Dcel& diagram, const Box& box);

}  // namespace fortune::clip

#endif  // DELAUNAY_FORTUNE_FORTUNE_CLIP_HPP
