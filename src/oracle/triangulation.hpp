/**
 * @file triangulation.hpp
 * @brief Shared triangulation comparison format and BuildResult (Spec 02, OC-2/OC-3).
 */
#ifndef DELAUNAY_FORTUNE_ORACLE_TRIANGULATION_HPP
#define DELAUNAY_FORTUNE_ORACLE_TRIANGULATION_HPP

#include <algorithm>
#include <set>
#include <utility>
#include <vector>

#include "geo/point.hpp"

namespace oracle {

/// Canonical unordered set of undirected edges (normalized (min, max) site indices).
using EdgeSet = std::set<std::pair<int, int>>;

/// Counter-clockwise triangle referencing indices into Triangulation::sites.
struct Tri {
    int a = -1;
    int b = -1;
    int c = -1;
};

/// Shared comparison format imported by DCEL/Fortune differential tests.
struct Triangulation {
    std::vector<geo::Point2> sites;  // Deduplicated, signed-zero normalized.
    std::vector<Tri> tris;

    EdgeSet edge_set() const {
        EdgeSet edges;
        auto add = [&](int u, int v) {
            if (u > v) {
                std::swap(u, v);
            }
            edges.emplace(u, v);
        };
        for (const Tri& t : tris) {
            add(t.a, t.b);
            add(t.b, t.c);
            add(t.c, t.a);
        }
        return edges;
    }
};

struct BuildResult {
    Triangulation tri;
    int duplicates_removed = 0;
    enum class Status { Ok, TooFewPoints, AllCollinear, UnsupportedOverflow } status = Status::Ok;
};

}  // namespace oracle

#endif  // DELAUNAY_FORTUNE_ORACLE_TRIANGULATION_HPP
