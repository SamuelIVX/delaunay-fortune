/**
 * @file degeneracy.hpp
 * @brief Shared duplicate removal and Simulation-of-Simplicity tie-breaking (Spec 01 R11-R13).
 *
 * Single source of truth imported by both the Bowyer-Watson oracle (Spec 02) and
 * Fortune's sweepline (Spec 05) so both algorithms break every tie identically.
 */
#ifndef DELAUNAY_FORTUNE_GEO_DEGENERACY_HPP
#define DELAUNAY_FORTUNE_GEO_DEGENERACY_HPP

#include <vector>

#include "geo/point.hpp"

namespace geo::degeneracy {

/**
 * Remove exact-duplicate points (normalizing -0.0 to +0.0, even for singletons),
 * preserving first-occurrence order.
 * @param sites Input site list (taken by value).
 * @param removed_out Set to the number of duplicate points removed.
 * @returns Deduplicated sites with signed zeros normalized to +0.0.
 */
std::vector<Point2> dedup(std::vector<Point2> sites, int& removed_out);

/**
 * Simulation-of-Simplicity total, deterministic order on site indices.
 * @returns 0 if site_i == site_j, negative if site_i precedes site_j, positive otherwise.
 */
int sos_compare(int site_i, int site_j, const std::vector<Point2>& sites);

/**
 * Shared cocircular quad diagonal selector for cyclic CCW quad (a, b, c, d).
 * Selects the diagonal incident to the vertex with the minimum sos_compare rank.
 * @returns true iff diagonal (a, c) is selected; false iff diagonal (b, d) is selected.
 */
bool cocircular_diagonal_uses_ac(int a, int b, int c, int d, const std::vector<Point2>& sites);

}  // namespace geo::degeneracy

#endif  // DELAUNAY_FORTUNE_GEO_DEGENERACY_HPP
