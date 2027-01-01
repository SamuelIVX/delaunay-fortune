/**
 * @file render.cpp
 * @brief Implementation of read-only Voronoi, Delaunay, and beach-line SVG rendering (Spec 07).
 */
#include "viz/render.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "viz/svg_writer.hpp"

namespace viz {
namespace {

fortune::clip::Box default_unit_box() {
    return fortune::clip::Box{0.0, 0.0, 1.0, 1.0};
}

class BoxBuilder {
  public:
    void include(const geo::Point2& p) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y)) {
            return;
        }
        any_ = true;
        xmin_ = std::min(xmin_, p.x);
        xmax_ = std::max(xmax_, p.x);
        ymin_ = std::min(ymin_, p.y);
        ymax_ = std::max(ymax_, p.y);
    }

    void include_y(double y) {
        if (!std::isfinite(y)) {
            return;
        }
        if (!any_) {
            xmin_ = 0.0;
            xmax_ = 1.0;
            ymin_ = std::min(0.0, y);
            ymax_ = std::max(1.0, y);
            any_ = true;
            return;
        }
        ymin_ = std::min(ymin_, y);
        ymax_ = std::max(ymax_, y);
    }

    fortune::clip::Box box() const {
        return any_ ? fortune::clip::Box{xmin_, ymin_, xmax_, ymax_} : default_unit_box();
    }

  private:
    bool any_ = false;
    double xmin_ = std::numeric_limits<double>::infinity();
    double xmax_ = -std::numeric_limits<double>::infinity();
    double ymin_ = std::numeric_limits<double>::infinity();
    double ymax_ = -std::numeric_limits<double>::infinity();
};

void include_optional_overlays(BoxBuilder& bb, const RenderOpts& opts) {
    if (opts.beachline_y.has_value()) {
        bb.include_y(*opts.beachline_y);
    }
    if (opts.site_events != nullptr) {
        for (const auto& p : *opts.site_events) {
            bb.include(p);
        }
    }
    if (opts.circle_events != nullptr) {
        for (const auto& p : *opts.circle_events) {
            bb.include(p);
        }
    }
}

void include_dcel_active_verts(BoxBuilder& bb, const dcel::Dcel& d) {
    const auto& verts = d.vertices();
    const auto& hedges = d.half_edges();
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!hedges[h].active) {
            continue;
        }
        const dcel::VertexId u = hedges[h].origin;
        if (u >= 0 && u < static_cast<dcel::VertexId>(verts.size())) {
            bb.include(verts[static_cast<std::size_t>(u)].pos);
        }
    }
}

void draw_box_outline(SvgWriter& svg, const fortune::clip::Box& world, const View& view) {
    const geo::Point2 bl = view.map({world.xmin, world.ymin});
    const geo::Point2 tr = view.map({world.xmax, world.ymax});
    const double x = std::min(bl.x, tr.x);
    const double y = std::min(bl.y, tr.y);
    const double w = std::fabs(tr.x - bl.x);
    const double h = std::fabs(tr.y - bl.y);
    svg.rect(x, y, w, h, "#64748b", 1.0, "none");
}

void draw_voronoi_edges(SvgWriter& svg, const dcel::Dcel& clipped, const View& view) {
    const auto& verts = clipped.vertices();
    const auto& hedges = clipped.half_edges();
    const dcel::HalfEdgeId n_he = static_cast<dcel::HalfEdgeId>(hedges.size());
    for (dcel::HalfEdgeId h = 0; h < n_he; ++h) {
        const auto& he = hedges[h];
        if (!he.active) {
            continue;
        }
        const dcel::HalfEdgeId t = he.twin;
        if (t < 0 || t >= n_he || h > t) {
            continue;
        }
        const dcel::VertexId u = he.origin;
        const dcel::VertexId v = hedges[t].origin;
        if (u < 0 || v < 0 || u == v) {
            continue;
        }
        const geo::Point2 a = view.map(verts[static_cast<std::size_t>(u)].pos);
        const geo::Point2 b = view.map(verts[static_cast<std::size_t>(v)].pos);
        svg.line(a.x, a.y, b.x, b.y, "#1e293b", 1.2);
    }
}

void draw_delaunay_edges(SvgWriter& svg, const oracle::Triangulation& tri, const View& view) {
    const auto edges = tri.edge_set();
    for (const auto& [u, v] : edges) {
        if (u < 0 || v < 0 || static_cast<std::size_t>(u) >= tri.sites.size() ||
            static_cast<std::size_t>(v) >= tri.sites.size()) {
            continue;
        }
        const geo::Point2 a = view.map(tri.sites[static_cast<std::size_t>(u)]);
        const geo::Point2 b = view.map(tri.sites[static_cast<std::size_t>(v)]);
        svg.line(a.x, a.y, b.x, b.y, "#2563eb", 1.0, "4,3");
    }
}

void draw_sites_layer(SvgWriter& svg, const std::vector<geo::Point2>& sites, const View& view) {
    for (const auto& s : sites) {
        const geo::Point2 p = view.map(s);
        svg.circle(p.x, p.y, 2.5, "#dc2626");
    }
}

void draw_beachline_overlay(SvgWriter& svg, const fortune::clip::Box& world, const View& view,
                            const RenderOpts& opts) {
    if (!opts.beachline_y.has_value()) {
        return;
    }
    const double ly = *opts.beachline_y;
    const geo::Point2 sl = view.map({world.xmin, ly});
    const geo::Point2 sr = view.map({world.xmax, ly});
    svg.line(sl.x, sl.y, sr.x, sr.y, "#059669", 1.2, "6,4");

    if (opts.beachline == nullptr) {
        return;
    }

    constexpr int kSamples = 32;
    for (const auto& arc : *opts.beachline) {
        const double fx = arc.focus.x;
        const double fy = arc.focus.y;
        const double dy = fy - ly;
        // Degenerate arc whose focus lies on the sweep line renders as a vertical ray (FM4).
        if (std::fabs(dy) <= 0.0) {
            const geo::Point2 a = view.map({fx, fy});
            const geo::Point2 b = view.map({fx, std::max(fy, world.ymax)});
            svg.line(a.x, a.y, b.x, b.y, "#10b981", 1.4);
            continue;
        }

        const double x_lo = std::max(world.xmin, arc.x_left);
        const double x_hi = std::min(world.xmax, arc.x_right);
        if (!(x_lo < x_hi) || !std::isfinite(x_lo) || !std::isfinite(x_hi)) {
            continue;
        }

        std::optional<geo::Point2> prev;
        for (int i = 0; i <= kSamples; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(kSamples);
            const double x = x_lo + t * (x_hi - x_lo);
            const double dx = x - fx;
            const double y = ly + 0.5 * dy + (dx * dx) / (2.0 * dy);
            if (!std::isfinite(y)) {
                prev.reset();
                continue;
            }
            const geo::Point2 cur{x, y};
            if (prev.has_value()) {
                const auto clipped = fortune::clip::clip_segment(*prev, cur, world);
                if (clipped.has_value()) {
                    const geo::Point2 a = view.map(clipped->first);
                    const geo::Point2 b = view.map(clipped->second);
                    svg.line(a.x, a.y, b.x, b.y, "#10b981", 1.4);
                }
            }
            prev = cur;
        }
    }
}

void draw_event_markers(SvgWriter& svg, const View& view, const RenderOpts& opts) {
    if (opts.site_events != nullptr) {
        for (const auto& p : *opts.site_events) {
            const geo::Point2 mp = view.map(p);
            svg.circle(mp.x, mp.y, 4.0, "none", "#0284c7", 1.3);
        }
    }
    if (opts.circle_events != nullptr) {
        for (const auto& p : *opts.circle_events) {
            const geo::Point2 mp = view.map(p);
            svg.circle(mp.x, mp.y, 4.5, "none", "#d97706", 1.5);
        }
    }
}

std::string render_scene(const dcel::Dcel* clipped, const oracle::Triangulation* dual,
                         const std::vector<geo::Point2>& sites, const fortune::clip::Box& world,
                         const RenderOpts& opts) {
    const View view = fit(world, opts);
    SvgWriter svg;
    svg.open(opts.width, opts.height);

    if (opts.draw_box) {
        draw_box_outline(svg, world, view);
    }
    if (opts.draw_voronoi && clipped != nullptr) {
        draw_voronoi_edges(svg, *clipped, view);
    }
    if (opts.draw_delaunay && dual != nullptr) {
        draw_delaunay_edges(svg, *dual, view);
    }
    draw_beachline_overlay(svg, world, view, opts);
    if (opts.draw_sites) {
        draw_sites_layer(svg, sites, view);
    }
    draw_event_markers(svg, view, opts);

    svg.close();
    return svg.str();
}

}  // namespace

View fit(const fortune::clip::Box& world, const RenderOpts& opts) {
    const double avail_w = std::max(1.0, static_cast<double>(opts.width - 2 * opts.padding));
    const double avail_h = std::max(1.0, static_cast<double>(opts.height - 2 * opts.padding));
    const double raw_w = world.xmax - world.xmin;
    const double raw_h = world.ymax - world.ymin;
    const bool wide_x = !std::isfinite(raw_w);
    const bool wide_y = !std::isfinite(raw_h);

    const double half_w = std::fabs(0.5 * world.xmax - 0.5 * world.xmin);
    const double half_h = std::fabs(0.5 * world.ymax - 0.5 * world.ymin);
    const double world_w = wide_x ? half_w : std::fabs(raw_w);
    const double world_h = wide_y ? half_h : std::fabs(raw_h);

    auto scale_for = [](double avail, double span, bool halved) {
        if (!(span > 0.0)) {
            return std::numeric_limits<double>::infinity();
        }
        return halved ? (0.5 * (avail / span)) : (avail / span);
    };

    const double sx_cand = scale_for(avail_w, world_w, wide_x);
    const double sy_cand = scale_for(avail_h, world_h, wide_y);
    double s = std::min(sx_cand, sy_cand);
    if (!std::isfinite(s) || s <= 0.0) {
        s = 1.0;
    }

    const double ref_x = wide_x ? (0.5 * world.xmin + 0.5 * world.xmax) : world.xmin;
    const double ref_y = wide_y ? (0.5 * world.ymin + 0.5 * world.ymax) : world.ymin;
    const double tx = wide_x ? (0.5 * static_cast<double>(opts.width))
                             : (0.5 * static_cast<double>(opts.width) - 0.5 * s * world_w);
    const double ty = wide_y ? (0.5 * static_cast<double>(opts.height))
                             : (0.5 * static_cast<double>(opts.height) + 0.5 * s * world_h);

    return View{s, -s, tx, ty, ref_x, ref_y};
}

std::string render_voronoi(const dcel::Dcel& clipped, const std::vector<geo::Point2>& sites,
                           const RenderOpts& opts) {
    BoxBuilder bb;
    for (const auto& s : sites) {
        bb.include(s);
    }
    include_dcel_active_verts(bb, clipped);
    include_optional_overlays(bb, opts);
    const fortune::clip::Box world = bb.box();

    RenderOpts effective = opts;
    effective.draw_delaunay = false;
    return render_scene(&clipped, nullptr, sites, world, effective);
}

std::string render_delaunay(const oracle::Triangulation& tri, const RenderOpts& opts) {
    BoxBuilder bb;
    for (const auto& s : tri.sites) {
        bb.include(s);
    }
    include_optional_overlays(bb, opts);
    const fortune::clip::Box world = bb.box();

    RenderOpts effective = opts;
    effective.draw_voronoi = false;
    effective.draw_delaunay = true;
    return render_scene(nullptr, &tri, tri.sites, world, effective);
}

std::string render_overlay(const dcel::Dcel& clipped, const oracle::Triangulation& dual,
                           const RenderOpts& opts) {
    BoxBuilder bb;
    for (const auto& s : dual.sites) {
        bb.include(s);
    }
    include_dcel_active_verts(bb, clipped);
    include_optional_overlays(bb, opts);
    const fortune::clip::Box world = bb.box();

    RenderOpts effective = opts;
    effective.draw_voronoi = true;
    effective.draw_delaunay = true;
    return render_scene(&clipped, &dual, dual.sites, world, effective);
}

}  // namespace viz
