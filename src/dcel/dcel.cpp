/**
 * @file dcel.cpp
 * @brief Implementation of index-based DCEL operations and iterators (Spec 03).
 */
#include "dcel/dcel.hpp"

#include <cstddef>
#include <unordered_set>

namespace dcel {

void Dcel::set_vertex_pos(VertexId v, const geo::Point2& p) {
    if (v >= 0 && v < static_cast<VertexId>(vertices_.size())) {
        vertices_[static_cast<std::size_t>(v)].pos = p;
    }
}

void Dcel::reserve(std::size_t n_vertices, std::size_t n_half_edges, std::size_t n_faces) {
    vertices_.reserve(n_vertices);
    half_edges_.reserve(n_half_edges);
    faces_.reserve(n_faces);
}

VertexId Dcel::add_vertex(const geo::Point2& p) {
    const VertexId id = static_cast<VertexId>(vertices_.size());
    vertices_.push_back(Vertex{p, -1});
    return id;
}

HalfEdgeId Dcel::make_edge(VertexId u, VertexId v, FaceId left, FaceId right) {
    const HalfEdgeId h = static_cast<HalfEdgeId>(half_edges_.size());
    const HalfEdgeId t = h + 1;

    HalfEdge he;
    he.origin = u;
    he.twin = t;
    he.incident_face = left;
    he.is_ray = (v == -1);
    he.active = true;

    HalfEdge tw;
    tw.origin = v;
    tw.twin = h;
    tw.incident_face = right;
    tw.is_ray = (u == -1);
    tw.active = true;

    half_edges_.push_back(he);
    half_edges_.push_back(tw);

    if (u >= 0 && u < static_cast<VertexId>(vertices_.size()) && vertices_[u].an_outgoing == -1) {
        vertices_[u].an_outgoing = h;
    }
    if (v >= 0 && v < static_cast<VertexId>(vertices_.size()) && vertices_[v].an_outgoing == -1) {
        vertices_[v].an_outgoing = t;
    }
    if (left >= 0 && left < static_cast<FaceId>(faces_.size()) &&
        (faces_[left].a_boundary == -1 || (u != v && !is_active(faces_[left].a_boundary)))) {
        faces_[left].a_boundary = h;
    }
    if (right >= 0 && right < static_cast<FaceId>(faces_.size()) &&
        (faces_[right].a_boundary == -1 || (u != v && !is_active(faces_[right].a_boundary)))) {
        faces_[right].a_boundary = t;
    }
    return h;
}

HalfEdgeId Dcel::make_ray(VertexId u, const geo::Point2& dir, FaceId left, FaceId right) {
    const HalfEdgeId h = make_edge(u, -1, left, right);
    half_edges_[h].is_ray = true;
    half_edges_[h].ray_dir = dir;
    const HalfEdgeId t = half_edges_[h].twin;
    half_edges_[t].is_ray = true;
    half_edges_[t].ray_dir = geo::Point2{-dir.x, -dir.y};
    return h;
}

void Dcel::set_origin(HalfEdgeId h, VertexId v) {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return;
    }
    half_edges_[h].origin = v;
    half_edges_[h].is_ray = (v == -1 || target(h) == -1);
    const HalfEdgeId t = half_edges_[h].twin;
    if (t >= 0 && t < static_cast<HalfEdgeId>(half_edges_.size())) {
        half_edges_[t].is_ray = (v == -1 || origin(t) == -1);
    }
    if (v >= 0 && v < static_cast<VertexId>(vertices_.size()) && vertices_[v].an_outgoing == -1) {
        vertices_[v].an_outgoing = h;
    }
}

void Dcel::set_target(HalfEdgeId h, VertexId v) {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return;
    }
    const HalfEdgeId t = half_edges_[h].twin;
    if (t >= 0 && t < static_cast<HalfEdgeId>(half_edges_.size())) {
        half_edges_[t].origin = v;
        half_edges_[t].is_ray = (origin(t) == -1 || origin(h) == -1);
    }
    half_edges_[h].is_ray = (v == -1);
    if (v >= 0 && v < static_cast<VertexId>(vertices_.size()) && vertices_[v].an_outgoing == -1) {
        vertices_[v].an_outgoing = t;
    }
}

void Dcel::set_ray_dir(HalfEdgeId h, const geo::Point2& dir) {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return;
    }
    half_edges_[h].ray_dir = dir;
}

void Dcel::remove_edge(HalfEdgeId h) {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return;
    }
    half_edges_[h].active = false;
    const HalfEdgeId t = half_edges_[h].twin;
    if (t >= 0 && t < static_cast<HalfEdgeId>(half_edges_.size())) {
        half_edges_[t].active = false;
    }
}

bool Dcel::is_active(HalfEdgeId h) const {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return false;
    }
    return half_edges_[h].active;
}

void Dcel::link_next(HalfEdgeId a, HalfEdgeId b) {
    if (a < 0 || a >= static_cast<HalfEdgeId>(half_edges_.size()) || b < 0 ||
        b >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return;
    }
    half_edges_[a].next = b;
    half_edges_[b].prev = a;
}

FaceId Dcel::add_face(int site_index) {
    const FaceId id = static_cast<FaceId>(faces_.size());
    faces_.push_back(Face{site_index, -1});
    return id;
}

HalfEdgeId Dcel::twin(HalfEdgeId h) const {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return -1;
    }
    return half_edges_[h].twin;
}

VertexId Dcel::origin(HalfEdgeId h) const {
    if (h < 0 || h >= static_cast<HalfEdgeId>(half_edges_.size())) {
        return -1;
    }
    return half_edges_[h].origin;
}

VertexId Dcel::target(HalfEdgeId h) const {
    const HalfEdgeId t = twin(h);
    if (t == -1) {
        return -1;
    }
    return origin(t);
}

Dcel::FaceWalk Dcel::face_cycle(FaceId f) const {
    FaceWalk walk;
    walk.dcel = this;
    if (f < 0 || f >= static_cast<FaceId>(faces_.size())) {
        return walk;
    }
    HalfEdgeId start = faces_[f].a_boundary;
    if (!is_active(start)) {
        start = -1;
        HalfEdgeId fallback_self_loop = -1;
        for (HalfEdgeId h = 0; h < static_cast<HalfEdgeId>(half_edges_.size()); ++h) {
            if (half_edges_[h].active && half_edges_[h].incident_face == f) {
                if (origin(h) != target(h)) {
                    start = h;
                    break;
                }
                if (fallback_self_loop == -1) {
                    fallback_self_loop = h;
                }
            }
        }
        if (start == -1) {
            start = fallback_self_loop;
        }
        if (start == -1) {
            return walk;
        }
    }
    walk.start = start;
    HalfEdgeId cur = start;
    const std::size_t limit = half_edges_.size() + 1;
    for (std::size_t step = 0; step < limit; ++step) {
        if (!is_active(cur)) {
            break;
        }
        walk.items.push_back(cur);
        cur = half_edges_[cur].next;
        if (cur == start || cur == -1) {
            break;
        }
    }
    return walk;
}

Dcel::VertexRing Dcel::outgoing(VertexId v) const {
    VertexRing ring;
    ring.dcel = this;
    ring.vertex = v;
    if (v < 0 || v >= static_cast<VertexId>(vertices_.size())) {
        return ring;
    }

    // Attempt rotational walk via twin(h).next starting from an_outgoing.
    std::unordered_set<HalfEdgeId> seen;
    HalfEdgeId start = vertices_[v].an_outgoing;
    if (is_active(start) && half_edges_[start].origin == v) {
        HalfEdgeId cur = start;
        const std::size_t limit = half_edges_.size() + 1;
        for (std::size_t step = 0; step < limit; ++step) {
            if (!is_active(cur) || half_edges_[cur].origin != v) {
                break;
            }
            if (!seen.insert(cur).second) {
                break;
            }
            ring.items.push_back(cur);
            const HalfEdgeId tw = half_edges_[cur].twin;
            if (tw < 0 || tw >= static_cast<HalfEdgeId>(half_edges_.size())) {
                break;
            }
            cur = half_edges_[tw].next;
            if (cur == start || cur == -1) {
                break;
            }
        }
    }

    // Fallback for unlinked hand-built DCELs: collect any remaining active outgoing edges.
    for (HalfEdgeId h = 0; h < static_cast<HalfEdgeId>(half_edges_.size()); ++h) {
        if (half_edges_[h].active && half_edges_[h].origin == v && seen.insert(h).second) {
            ring.items.push_back(h);
        }
    }
    return ring;
}

}  // namespace dcel
