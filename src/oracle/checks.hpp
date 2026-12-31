/**
 * @file checks.hpp
 * @brief Reusable Delaunay, Euler, and edge-set validators (Spec 02, OC-2/OC-3).
 */
#ifndef DELAUNAY_FORTUNE_ORACLE_CHECKS_HPP
#define DELAUNAY_FORTUNE_ORACLE_CHECKS_HPP

#include "oracle/triangulation.hpp"

namespace oracle::checks {

/// Verify every triangle is CCW and no site lies strictly inside any triangle's circumcircle.
bool delaunay_empty_circumcircles(const Triangulation& tri);

/// Verify Euler's formula V - E + F = 2 (counting the outer face) for a Status::Ok triangulation.
bool euler_holds(const Triangulation& tri);

/// Direct equality of canonical undirected edge sets.
bool same_edge_set(const EdgeSet& a, const EdgeSet& b);

/// Edge-set equality between two triangulations (delegates to same_edge_set).
bool same_triangulation(const Triangulation& a, const Triangulation& b);

}  // namespace oracle::checks

#endif  // DELAUNAY_FORTUNE_ORACLE_CHECKS_HPP
