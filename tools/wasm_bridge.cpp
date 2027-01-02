/**
 * @file wasm_bridge.cpp
 * @brief Minimal C-linkage WebAssembly entrypoint for running C++17 Fortune in the browser.
 *
 * Compiled with `-O2 -ffp-contract=off` via `scripts/build-wasm.sh` so Shewchuk's exact
 * adaptive-precision error bounds hold in WebAssembly IEEE-754 `f64` arithmetic.
 */
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "geo/degeneracy.hpp"
#include "geo/point.hpp"
#include "viz/json_export.hpp"

namespace {

constexpr int kMaxWasmSites = 4096;
std::string g_output;

}  // namespace

extern "C" {

/**
 * Compute Voronoi diagram + Fortune-dual Delaunay triangulation from a packed [x0, y0, x1, y1, ...]
 * array of `count` sites. Returns a pointer to a NUL-terminated JSON string valid until the next
 * call, or an `{"error": "..."}` JSON payload on invalid input / overflow.
 */
const char* compute_diagram_json(const double* xy, int count) {
    if (xy == nullptr || count < 3 || count > kMaxWasmSites) {
        g_output = "{\"error\":\"site count must be between 3 and 4096\"}";
        return g_output.c_str();
    }

    std::vector<geo::Point2> sites;
    sites.reserve(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) {
        const double x = xy[static_cast<std::size_t>(i) * 2];
        const double y = xy[static_cast<std::size_t>(i) * 2 + 1];
        if (!std::isfinite(x) || !std::isfinite(y)) {
            g_output = "{\"error\":\"non-finite site coordinate\"}";
            return g_output.c_str();
        }
        sites.push_back(geo::Point2{x, y});
    }

    fortune::BuildResult fres = fortune::build(sites);
    if (fres.status == fortune::BuildResult::Status::UnsupportedOverflow) {
        g_output = "{\"error\":\"Voronoi construction overflowed finite double\"}";
        return g_output.c_str();
    }
    if (fres.status == fortune::BuildResult::Status::TooFewPoints) {
        g_output = "{\"error\":\"fewer than 3 unique sites\"}";
        return g_output.c_str();
    }
    if (fres.status == fortune::BuildResult::Status::AllCollinear) {
        g_output = "{\"error\":\"all sites are collinear\"}";
        return g_output.c_str();
    }

    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        g_output = "{\"error\":\"bounding box overflowed finite double\"}";
        return g_output.c_str();
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);

    int dups = 0;
    const std::vector<geo::Point2> unique_sites = geo::degeneracy::dedup(sites, dups);
    const auto tris = viz::json::extract_fortune_triangles(fres.diagram, unique_sites);
    g_output = viz::json::serialize_json(fres.diagram, unique_sites, tris, *box, "fortune-wasm");
    return g_output.c_str();
}

}  // extern "C"
