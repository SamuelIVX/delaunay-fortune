/**
 * @file json_export.cpp
 * @brief Implementation of Fortune-dual JSON export for render_main and the WASM viewer bridge.
 */
#include "viz/json_export.hpp"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

#include "dcel/to_triangulation.hpp"
#include "geo/predicates.hpp"

namespace viz::json {

std::vector<std::array<int, 3>> extract_fortune_triangles(const dcel::Dcel& diagram,
                                                          const std::vector<geo::Point2>& sites) {
    const oracle::EdgeSet edges = dcel::to_triangulation::dual_edges(diagram);
    const std::size_t n = sites.size();
    std::vector<std::vector<int>> adj(n);
    for (const auto& [a, b] : edges) {
        if (a >= 0 && b >= 0 && static_cast<std::size_t>(a) < n &&
            static_cast<std::size_t>(b) < n && a != b) {
            adj[static_cast<std::size_t>(a)].push_back(b);
            adj[static_cast<std::size_t>(b)].push_back(a);
        }
    }
    for (auto& nbrs : adj) {
        std::sort(nbrs.begin(), nbrs.end());
    }

    std::vector<std::array<int, 3>> tris;
    for (const auto& [a, b] : edges) {
        if (a < 0 || b < 0 || static_cast<std::size_t>(a) >= n ||
            static_cast<std::size_t>(b) >= n || a >= b) {
            continue;
        }
        const auto& na = adj[static_cast<std::size_t>(a)];
        const auto& nb = adj[static_cast<std::size_t>(b)];
        std::size_t ia = 0;
        std::size_t ib = 0;
        while (ia < na.size() && ib < nb.size()) {
            if (na[ia] < nb[ib]) {
                ++ia;
            } else if (nb[ib] < na[ia]) {
                ++ib;
            } else {
                const int c = na[ia];
                ++ia;
                ++ib;
                if (c <= b) {
                    continue;
                }
                const auto& pa = sites[static_cast<std::size_t>(a)];
                const auto& pb = sites[static_cast<std::size_t>(b)];
                const auto& pc = sites[static_cast<std::size_t>(c)];
                const geo::Sign o = geo::orient2d(pa, pb, pc);
                if (o == geo::Sign::Zero) {
                    continue;
                }
                // Skip non-empty triangles (e.g. outer face containing a nested vertex).
                bool contains_other = false;
                for (int k : na) {
                    if (k == b || k == c) {
                        continue;
                    }
                    const auto& pk = sites[static_cast<std::size_t>(k)];
                    const geo::Sign o1 = geo::orient2d(pa, pb, pk);
                    const geo::Sign o2 = geo::orient2d(pb, pc, pk);
                    const geo::Sign o3 = geo::orient2d(pc, pa, pk);
                    if (o1 == o && o2 == o && o3 == o) {
                        contains_other = true;
                        break;
                    }
                }
                if (contains_other) {
                    continue;
                }
                if (o == geo::Sign::Positive) {
                    tris.push_back({a, b, c});
                } else {
                    tris.push_back({a, c, b});
                }
            }
        }
    }
    return tris;
}

std::string serialize_json(const dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                           const std::vector<std::array<int, 3>>& tris,
                           const fortune::clip::Box& box, const std::string& provenance) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);

    out << "{\n";
    out << "  \"schema_version\": 1,\n";
    out << "  \"provenance\": \"" << provenance << "\",\n";
    out << "  \"box\": {\"xmin\": " << box.xmin << ", \"ymin\": " << box.ymin
        << ", \"xmax\": " << box.xmax << ", \"ymax\": " << box.ymax << "},\n";

    out << "  \"sites\": [";
    for (std::size_t i = 0; i < sites.size(); ++i) {
        if (i > 0) {
            out << ", ";
        }
        out << "[" << sites[i].x << ", " << sites[i].y << "]";
    }
    out << "],\n";

    const auto& verts = diagram.vertices();
    const auto& faces = diagram.faces();
    out << "  \"cells\": [\n";
    bool first_cell = true;
    for (dcel::FaceId f = 0; f < static_cast<dcel::FaceId>(faces.size()); ++f) {
        const auto cycle = diagram.face_cycle(f);
        if (cycle.items.size() < 3) {
            continue;
        }
        std::vector<geo::Point2> poly;
        for (dcel::HalfEdgeId h : cycle.items) {
            const dcel::VertexId u = diagram.origin(h);
            const dcel::VertexId v = diagram.target(h);
            if (u < 0 || v < 0 || u == v) {
                continue;
            }
            poly.push_back(verts[static_cast<std::size_t>(u)].pos);
        }
        if (poly.size() < 3) {
            continue;
        }
        if (!first_cell) {
            out << ",\n";
        }
        first_cell = false;
        out << "    {\"site\": " << faces[static_cast<std::size_t>(f)].site_index
            << ", \"poly\": [";
        for (std::size_t i = 0; i < poly.size(); ++i) {
            if (i > 0) {
                out << ", ";
            }
            out << "[" << poly[i].x << ", " << poly[i].y << "]";
        }
        out << "]}";
    }
    out << "\n  ],\n";

    out << "  \"delaunay\": [";
    for (std::size_t i = 0; i < tris.size(); ++i) {
        if (i > 0) {
            out << ", ";
        }
        out << "[" << tris[i][0] << ", " << tris[i][1] << ", " << tris[i][2] << "]";
    }
    out << "],\n";

    const auto& hedges = diagram.half_edges();
    out << "  \"voronoi_edges\": [";
    bool first_edge = true;
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::HalfEdgeId t = diagram.twin(h);
        if (t < 0 || h > t) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(h);
        const dcel::VertexId v = diagram.target(h);
        if (u < 0 || v < 0 || u == v) {
            continue;
        }
        if (!first_edge) {
            out << ", ";
        }
        first_edge = false;
        const auto& a = verts[static_cast<std::size_t>(u)].pos;
        const auto& b = verts[static_cast<std::size_t>(v)].pos;
        out << "[" << a.x << ", " << a.y << ", " << b.x << ", " << b.y << "]";
    }
    out << "]\n}\n";
    return out.str();
}

}  // namespace viz::json
