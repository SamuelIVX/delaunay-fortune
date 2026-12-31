/**
 * @file fortune.hpp
 * @brief Public entrypoint for Fortune's O(n log n) Voronoi sweepline (Spec 04/05).
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_FORTUNE_HPP
#define DELAUNAY_FORTUNE_FORTUNE_FORTUNE_HPP

#include <cstdint>
#include <functional>
#include <vector>

#include "dcel/dcel.hpp"
#include "fortune/arc.hpp"
#include "fortune/beachline.hpp"
#include "geo/point.hpp"

namespace fortune {

/// Read-only callback invoked after each event with the live beach-line snapshot (Spec 04 R13).
using SnapshotCallback = std::function<void(double sweep_y, const std::vector<ArcSnapshot>&)>;

struct BuildResult {
    dcel::Dcel diagram;
    int duplicates_removed = 0;
    std::uint64_t site_events_processed = 0;
    std::uint64_t circle_events_processed = 0;
    enum class Status { Ok, TooFewPoints, AllCollinear, UnsupportedOverflow } status = Status::Ok;
};

/**
 * Run Fortune's sweepline on `sites`, emitting Voronoi cells, vertices, and unresolved rays
 * into `BuildResult::diagram`.
 */
BuildResult build(std::vector<geo::Point2> sites, SnapshotCallback on_snapshot = nullptr,
                  BeachLine::Mode mode = BeachLine::Mode::BalancedBST);

}  // namespace fortune

#endif  // DELAUNAY_FORTUNE_FORTUNE_FORTUNE_HPP
