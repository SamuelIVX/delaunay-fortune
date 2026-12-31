/**
 * @file arc.hpp
 * @brief Frozen beach-line arc and handle declarations for Fortune's sweep (Spec 04 R12).
 *
 * Spec 05 adds runtime usage of `generation` and `pending_circle` without reshaping this
 * header; Spec 07 reads `ArcSnapshot` via `BeachLine::snapshot`.
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_ARC_HPP
#define DELAUNAY_FORTUNE_FORTUNE_ARC_HPP

#include <cstdint>

#include "dcel/dcel.hpp"
#include "geo/point.hpp"

namespace fortune {

using ArcId = std::int64_t;    // Handle into the beach line; -1 == none.
using EventId = std::int64_t;  // Monotonic event handle referenced by Arc::pending_circle.

struct Arc {
    int site_index = -1;
    dcel::HalfEdgeId left_edge = -1;   // Dangling Voronoi edge to the left breakpoint.
    dcel::HalfEdgeId right_edge = -1;  // Dangling Voronoi edge to the right breakpoint.
    std::uint64_t generation = 0;      // Bumped on removal/neighbor change (Spec 05 R1/R2).
    EventId pending_circle = -1;       // Live circle event for this arc, if any.
};

/// Read-only view of one live beach-line arc for debug visualization (Spec 07 R4).
struct ArcSnapshot {
    geo::Point2 focus;
    double x_left = 0.0;
    double x_right = 0.0;
};

}  // namespace fortune

#endif  // DELAUNAY_FORTUNE_FORTUNE_ARC_HPP
