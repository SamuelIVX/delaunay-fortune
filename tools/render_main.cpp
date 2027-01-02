/**
 * @file render_main.cpp
 * @brief CLI tool rendering a sites file to deterministic SVG (Spec 07 R6 / FM1).
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "geo/degeneracy.hpp"
#include "geo/point.hpp"
#include "geo/predicates.hpp"
#include "oracle/bowyer_watson.hpp"
#include "viz/render.hpp"

namespace {

bool validate_cli_path(const std::string& raw, std::string& err) {
    if (raw.empty() || raw.find('\0') != std::string::npos) {
        err = "invalid empty or NUL-containing path";
        return false;
    }
    return true;
}

bool parse_sites_file(const std::string& path, std::vector<geo::Point2>& out, std::string& err) {
    if (!validate_cli_path(path, err)) {
        return false;
    }
    std::ifstream in(path);
    if (!in.is_open()) {
        err = "cannot open input file: " + path;
        return false;
    }

    std::string line;
    int line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        const auto first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') {
            continue;
        }
        std::istringstream iss(line);
        double x = 0.0;
        double y = 0.0;
        std::string extra;
        if (!(iss >> x >> y) || (iss >> extra) || !std::isfinite(x) || !std::isfinite(y)) {
            err = "malformed coordinate at line " + std::to_string(line_no);
            return false;
        }
        out.push_back(geo::Point2{x, y});
    }
    if (in.bad()) {
        err = "read error while parsing input file: " + path;
        return false;
    }
    return true;
}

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
                           const fortune::clip::Box& box) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);

    out << "{\n";
    out << "  \"schema_version\": 1,\n";
    out << "  \"provenance\": \"fortune-dual\",\n";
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

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: render_main <sites_file> <output> [--overlay | --json]\n";
        return EXIT_FAILURE;
    }

    const std::string input_path = argv[1];
    const std::string output_path = argv[2];
    bool overlay = false;
    bool json_out = false;
    for (int i = 3; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--overlay") {
            overlay = true;
        } else if (arg == "--json") {
            json_out = true;
        } else {
            std::cerr << "unknown option: " << arg << "\n";
            return EXIT_FAILURE;
        }
    }

    std::vector<geo::Point2> sites;
    std::string err;
    if (!parse_sites_file(input_path, sites, err)) {
        std::cerr << "error: " << err << "\n";
        return EXIT_FAILURE;
    }

    fortune::BuildResult fres = fortune::build(sites);
    if (fres.status == fortune::BuildResult::Status::UnsupportedOverflow) {
        std::cerr << "error: Voronoi construction overflowed finite double\n";
        return EXIT_FAILURE;
    }

    fortune::clip::Box clip_box{0.0, 0.0, 1.0, 1.0};
    if (!sites.empty()) {
        const auto box = fortune::clip::bounding_box(sites, fres.diagram);
        if (!box.has_value()) {
            std::cerr << "error: bounding box overflowed finite double\n";
            return EXIT_FAILURE;
        }
        clip_box = *box;
        fortune::clip::clip_to_box(sites, fres.diagram, clip_box);
    }

    std::string payload;
    if (json_out) {
        int dups = 0;
        const std::vector<geo::Point2> unique_sites = geo::degeneracy::dedup(sites, dups);
        const auto fortune_tris = extract_fortune_triangles(fres.diagram, unique_sites);
        payload = serialize_json(fres.diagram, unique_sites, fortune_tris, clip_box);
    } else if (overlay) {
        const oracle::BuildResult ores = oracle::triangulate(sites);
        if (ores.status == oracle::BuildResult::Status::UnsupportedOverflow) {
            std::cerr << "error: Delaunay oracle overflowed finite double\n";
            return EXIT_FAILURE;
        }
        payload = viz::render_overlay(fres.diagram, ores.tri, viz::RenderOpts{});
    } else {
        payload = viz::render_voronoi(fres.diagram, sites, viz::RenderOpts{});
    }

    if (!validate_cli_path(output_path, err)) {
        std::cerr << "error: " << err << "\n";
        return EXIT_FAILURE;
    }
    std::ofstream out(output_path, std::ios::binary);
    if (!out.is_open()) {
        std::cerr << "error: cannot open output file: " << output_path << "\n";
        return EXIT_FAILURE;
    }
    out << payload;
    out.close();
    if (!out.good()) {
        std::cerr << "error: failed writing output file: " << output_path << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
