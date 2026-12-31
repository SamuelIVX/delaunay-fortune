/**
 * @file to_triangulation.cpp
 * @brief Implementation of Voronoi DCEL to Delaunay dual edge set conversion (Spec 03 R7).
 */
#include "dcel/to_triangulation.hpp"

#include <algorithm>

namespace dcel::to_triangulation {

oracle::EdgeSet dual_edges(const Dcel& voronoi) {
    oracle::EdgeSet out;
    const auto& hedges = voronoi.half_edges();
    const auto& faces = voronoi.faces();
    const FaceId n_faces = static_cast<FaceId>(faces.size());

    for (HalfEdgeId h = 0; h < static_cast<HalfEdgeId>(hedges.size()); ++h) {
        const HalfEdge& he = hedges[h];
        if (!he.active) {
            continue;
        }
        const HalfEdgeId t = he.twin;
        if (t < 0 || t >= static_cast<HalfEdgeId>(hedges.size()) || h > t) {
            continue;
        }
        const FaceId f1 = he.incident_face;
        const FaceId f2 = hedges[t].incident_face;
        if (f1 < 0 || f2 < 0 || f1 >= n_faces || f2 >= n_faces) {
            continue;
        }
        int s1 = faces[f1].site_index;
        int s2 = faces[f2].site_index;
        if (s1 < 0 || s2 < 0 || s1 == s2) {
            continue;
        }
        if (s1 > s2) {
            std::swap(s1, s2);
        }
        out.emplace(s1, s2);
    }
    return out;
}

}  // namespace dcel::to_triangulation
