/**
 * @file legalize.hpp
 * @brief Post-sweep cocircular reconciliation, exact Lawson-flip legalization, and face linking.
 */
#ifndef DELAUNAY_FORTUNE_FORTUNE_LEGALIZE_HPP
#define DELAUNAY_FORTUNE_FORTUNE_LEGALIZE_HPP

#include <vector>

#include "dcel/dcel.hpp"
#include "geo/point.hpp"

namespace fortune::legalize {

/**
 * Emit zero-length canonical dual edges for cocircular polygons (4+ sites sharing a single
 * Voronoi vertex) using an O(V log V) sliding (x, y) sweep.
 */
void reconcile_cocircular_diagonals(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                                    const std::vector<dcel::FaceId>& site_faces);

/**
 * Global exact Lawson-flip legalization over the dual triangulation graph.
 * Uses a flat open-addressed edge set and exact `geo::orient2d`/`geo::incircle`.
 * For isolated non-cocircular long-edge flips, recomputes the two replacement circumcenters
 * and reconnects the finite Voronoi edge directly; falls back to union-find endpoint welding
 * for coincident/cocircular flips and cascading multi-flip chains.
 */
void repair_near_tied_edges(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                            const std::vector<dcel::FaceId>& site_faces);

/**
 * Link consecutive active half-edges around each face by matching finite vertex IDs.
 * Skips zero-length degenerate dual markers.
 */
void link_face_cycles(dcel::Dcel& diagram);

}  // namespace fortune::legalize

#endif  // DELAUNAY_FORTUNE_FORTUNE_LEGALIZE_HPP
