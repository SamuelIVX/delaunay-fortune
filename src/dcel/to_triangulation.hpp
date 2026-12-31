/**
 * @file to_triangulation.hpp
 * @brief Lossless conversion from Voronoi DCEL to Delaunay dual edge set (Spec 03 R7, OC-3).
 */
#ifndef DELAUNAY_FORTUNE_DCEL_TO_TRIANGULATION_HPP
#define DELAUNAY_FORTUNE_DCEL_TO_TRIANGULATION_HPP

#include "dcel/dcel.hpp"
#include "oracle/triangulation.hpp"

namespace dcel::to_triangulation {

/**
 * Emit the Delaunay dual edge set for every active Voronoi edge (bounded segments,
 * unbounded rays, and zero-length degenerate diagonal edges) whose two incident faces
 * are both defined (>= 0). Outer box-boundary edges with one undefined face are skipped.
 */
oracle::EdgeSet dual_edges(const Dcel& voronoi);

}  // namespace dcel::to_triangulation

#endif  // DELAUNAY_FORTUNE_DCEL_TO_TRIANGULATION_HPP
