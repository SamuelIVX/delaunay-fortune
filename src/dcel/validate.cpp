/**
 * @file validate.cpp
 * @brief Implementation of DCEL topology and Euler validator (Spec 03 R6).
 */
#include "dcel/validate.hpp"

#include <cstddef>

namespace dcel::validate {

Report check(const Dcel& dcel) {
    Report rep;
    const auto& verts = dcel.vertices();
    const auto& hedges = dcel.half_edges();
    const auto& faces = dcel.faces();

    if (verts.empty() && hedges.empty() && faces.empty()) {
        return rep;
    }

    const HalfEdgeId n_he = static_cast<HalfEdgeId>(hedges.size());
    bool has_rays = false;
    int active_edges = 0;
    int euler_edges = 0;
    std::vector<bool> vertex_used(verts.size(), false);

    // (a) Twin-of-twin identity, active symmetry, and (b) origin/target consistency.
    for (HalfEdgeId h = 0; h < n_he; ++h) {
        const HalfEdge& he = hedges[h];
        if (!he.active) {
            continue;
        }
        const HalfEdgeId t = he.twin;
        if (t < 0 || t >= n_he) {
            rep.ok = false;
            rep.first_violation = "half-edge " + std::to_string(h) + " has out-of-range twin";
            return rep;
        }
        if (!hedges[t].active) {
            rep.ok = false;
            rep.first_violation =
                "half-edge " + std::to_string(h) + " is active but its twin is inactive";
            return rep;
        }
        if (hedges[t].twin != h) {
            rep.ok = false;
            rep.first_violation = "twin-of-twin mismatch at half-edge " + std::to_string(h);
            return rep;
        }
        if (dcel.origin(t) != dcel.target(h)) {
            rep.ok = false;
            rep.first_violation =
                "origin/target mismatch across twin at half-edge " + std::to_string(h);
            return rep;
        }
        if (he.is_ray) {
            has_rays = true;
        }
        const VertexId orig = he.origin;
        if (orig >= 0 && orig < static_cast<VertexId>(verts.size())) {
            vertex_used[static_cast<std::size_t>(orig)] = true;
        }
        if (h < t) {
            ++active_edges;
            if (orig != hedges[t].origin) {
                ++euler_edges;
            }
        }
    }

    // (c) Every bounded face cycle must close cleanly with consistent incident_face.
    // Fallback to any active non-self-loop half-edge of face f if faces[f].a_boundary was
    // tombstoned.
    std::vector<HalfEdgeId> face_start(faces.size(), -1);
    for (HalfEdgeId h = 0; h < n_he; ++h) {
        if (!hedges[h].active) {
            continue;
        }
        const FaceId fi = hedges[h].incident_face;
        if (fi >= 0 && fi < static_cast<FaceId>(faces.size())) {
            const bool is_self_loop = (dcel.origin(h) == dcel.target(h));
            if (face_start[static_cast<std::size_t>(fi)] == -1 && !is_self_loop) {
                face_start[static_cast<std::size_t>(fi)] = h;
            }
        }
    }

    int bounded_faces = 0;
    for (FaceId f = 0; f < static_cast<FaceId>(faces.size()); ++f) {
        HalfEdgeId start = faces[f].a_boundary;
        if (start == -1 || !dcel.is_active(start)) {
            start = face_start[static_cast<std::size_t>(f)];
        }
        if (start == -1 || !dcel.is_active(start)) {
            continue;
        }
        HalfEdgeId cur = start;
        bool closed = false;
        bool touches_ray = false;
        const std::size_t limit = hedges.size() + 1;
        for (std::size_t step = 0; step < limit; ++step) {
            if (!dcel.is_active(cur)) {
                rep.ok = false;
                rep.first_violation = "open or inactive cycle on face " + std::to_string(f);
                return rep;
            }
            if (hedges[cur].incident_face != f) {
                rep.ok = false;
                rep.first_violation = "incident_face mismatch on face " + std::to_string(f) +
                                      " at half-edge " + std::to_string(cur);
                return rep;
            }
            if (hedges[cur].is_ray) {
                touches_ray = true;
                break;
            }
            cur = hedges[cur].next;
            if (cur == start) {
                closed = true;
                break;
            }
            if (cur == -1) {
                break;
            }
        }
        if (!touches_ray) {
            if (!closed) {
                rep.ok = false;
                rep.first_violation = "bounded face " + std::to_string(f) + " cycle did not close";
                return rep;
            }
            ++bounded_faces;
        }
    }

    int active_verts = 0;
    for (bool used : vertex_used) {
        if (used) {
            ++active_verts;
        }
    }
    rep.v = active_verts;
    rep.e = active_edges;
    rep.f = bounded_faces;

    // (d) Euler's formula V - E + F = 2 over bounded diagrams (+1 for outer face).
    // Zero-length self-loop dual markers (origin == target) do not split faces geometrically.
    if (!has_rays && rep.v > 0 && euler_edges > 0) {
        const int f_with_outer = rep.f + 1;
        if (rep.v - euler_edges + f_with_outer != 2) {
            rep.ok = false;
            rep.first_violation = "Euler violation: V=" + std::to_string(rep.v) +
                                  " E=" + std::to_string(euler_edges) +
                                  " F(with outer)=" + std::to_string(f_with_outer);
            return rep;
        }
    }

    return rep;
}

}  // namespace dcel::validate
