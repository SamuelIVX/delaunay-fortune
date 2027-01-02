/**
 * @file dcel.hpp
 * @brief Index-based doubly-connected edge list (half-edge) for Voronoi diagrams (Spec 03).
 */
#ifndef DELAUNAY_FORTUNE_DCEL_DCEL_HPP
#define DELAUNAY_FORTUNE_DCEL_DCEL_HPP

#include <vector>

#include "geo/point.hpp"

namespace dcel {

using HalfEdgeId = int;  // index; -1 == none
using VertexId = int;    // index; -1 == none (ray endpoint)
using FaceId = int;      // one face per Voronoi cell == one Delaunay site

struct Vertex {
    geo::Point2 pos;
    HalfEdgeId an_outgoing = -1;
};

struct HalfEdge {
    VertexId origin = -1;
    HalfEdgeId twin = -1;
    HalfEdgeId next = -1;  // CCW around incident_face
    HalfEdgeId prev = -1;
    FaceId incident_face = -1;      // Voronoi cell (site) to the left
    bool is_ray = false;            // unbounded: target (origin of twin) is -1
    bool active = true;             // false after remove_edge() tombstone
    geo::Point2 ray_dir{0.0, 0.0};  // non-zero outward direction when is_ray == true
};

struct Face {
    int site_index = -1;
    HalfEdgeId a_boundary = -1;
};

class Dcel {
  public:
    VertexId add_vertex(const geo::Point2& p);
    void set_vertex_pos(VertexId v, const geo::Point2& p);
    void reserve(std::size_t n_vertices, std::size_t n_half_edges, std::size_t n_faces);
    HalfEdgeId make_edge(VertexId u, VertexId v, FaceId left, FaceId right);
    HalfEdgeId make_ray(VertexId u, const geo::Point2& dir, FaceId left, FaceId right);
    void set_origin(HalfEdgeId h, VertexId v);
    void set_target(HalfEdgeId h, VertexId v);
    void set_ray_dir(HalfEdgeId h, const geo::Point2& dir);
    void remove_edge(HalfEdgeId h);  // tombstones h and twin(h) without invalidating IDs
    bool is_active(HalfEdgeId h) const;
    void link_next(HalfEdgeId a, HalfEdgeId b);
    FaceId add_face(int site_index);

    HalfEdgeId twin(HalfEdgeId h) const;
    VertexId origin(HalfEdgeId h) const;
    VertexId target(HalfEdgeId h) const;  // == origin(twin(h))

    /// Range over active half-edges around a face boundary (bounded against open/corrupt cycles).
    struct FaceWalk {
        const Dcel* dcel = nullptr;
        HalfEdgeId start = -1;
        std::vector<HalfEdgeId> items;

        std::vector<HalfEdgeId>::const_iterator begin() const { return items.begin(); }
        std::vector<HalfEdgeId>::const_iterator end() const { return items.end(); }
    };

    /// Range over active outgoing half-edges around a vertex in rotational order.
    struct VertexRing {
        const Dcel* dcel = nullptr;
        VertexId vertex = -1;
        std::vector<HalfEdgeId> items;

        std::vector<HalfEdgeId>::const_iterator begin() const { return items.begin(); }
        std::vector<HalfEdgeId>::const_iterator end() const { return items.end(); }
    };

    FaceWalk face_cycle(FaceId f) const;
    VertexRing outgoing(VertexId v) const;

    const std::vector<Vertex>& vertices() const { return vertices_; }
    const std::vector<HalfEdge>& half_edges() const { return half_edges_; }
    const std::vector<Face>& faces() const { return faces_; }

  private:
    std::vector<Vertex> vertices_;
    std::vector<HalfEdge> half_edges_;
    std::vector<Face> faces_;
};

}  // namespace dcel

#endif  // DELAUNAY_FORTUNE_DCEL_DCEL_HPP
