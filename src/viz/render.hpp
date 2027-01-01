/**
 * @file render.hpp
 * @brief Read-only deterministic SVG renderer for Voronoi, Delaunay, and sweep overlays (Spec 07).
 */
#ifndef DELAUNAY_FORTUNE_VIZ_RENDER_HPP
#define DELAUNAY_FORTUNE_VIZ_RENDER_HPP

#include <optional>
#include <string>
#include <vector>

#include "dcel/dcel.hpp"
#include "fortune/arc.hpp"
#include "fortune/clip.hpp"
#include "geo/point.hpp"
#include "oracle/triangulation.hpp"

namespace viz {

struct RenderOpts {
    int width = 1000;
    int height = 1000;
    int padding = 20;
    bool draw_voronoi = true;
    bool draw_delaunay = false;
    bool draw_sites = true;
    bool draw_box = true;
    std::optional<double> beachline_y;
    const std::vector<fortune::ArcSnapshot>* beachline = nullptr;
    const std::vector<geo::Point2>* circle_events = nullptr;
    const std::vector<geo::Point2>* site_events = nullptr;
};

struct View {
    double sx = 1.0;
    double sy = -1.0;
    double tx = 0.0;
    double ty = 0.0;
    double ref_x = 0.0;
    double ref_y = 0.0;

    geo::Point2 map(const geo::Point2& p) const {
        return geo::Point2{sx * (p.x - ref_x) + tx, sy * (p.y - ref_y) + ty};
    }
};

/// Compute uniform aspect-preserving world-to-viewport transform fitting world inside padding.
View fit(const fortune::clip::Box& world, const RenderOpts& opts);

/// Render a clipped Voronoi DCEL and its site coordinates as deterministic SVG.
std::string render_voronoi(const dcel::Dcel& clipped, const std::vector<geo::Point2>& sites,
                           const RenderOpts& opts = RenderOpts{});

/// Render a Delaunay triangulation and its sites as deterministic SVG.
std::string render_delaunay(const oracle::Triangulation& tri,
                            const RenderOpts& opts = RenderOpts{});

/// Render both Voronoi and Delaunay layers in visually distinct styles as deterministic SVG.
std::string render_overlay(const dcel::Dcel& clipped, const oracle::Triangulation& dual,
                           const RenderOpts& opts = RenderOpts{});

}  // namespace viz

#endif  // DELAUNAY_FORTUNE_VIZ_RENDER_HPP
