/**
 * @file viz_test.cpp
 * @brief Unit tests for deterministic SVG rendering and debug overlays (Spec 07 R1-R10).
 */
#include "viz/render.hpp"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "geo/predicates.hpp"
#include "oracle/bowyer_watson.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL: " << msg << "\n";
        ++g_failures;
    }
}

bool contains(const std::string& s, const char* sub) {
    return s.find(sub) != std::string::npos;
}

bool segments_properly_intersect(const geo::Point2& a, const geo::Point2& b, const geo::Point2& c,
                                 const geo::Point2& d) {
    const geo::Sign o1 = geo::orient2d(a, b, c);
    const geo::Sign o2 = geo::orient2d(a, b, d);
    const geo::Sign o3 = geo::orient2d(c, d, a);
    const geo::Sign o4 = geo::orient2d(c, d, b);
    return (o1 != o2) && (o3 != o4) && (o1 != geo::Sign::Zero) && (o2 != geo::Sign::Zero) &&
           (o3 != geo::Sign::Zero) && (o4 != geo::Sign::Zero);
}

std::vector<geo::Point2> sample_uniform(int n, std::uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> dist(-100.0, 100.0);
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        pts.push_back({dist(rng), dist(rng)});
    }
    return pts;
}

// R1 & FM3: Valid SVG with Voronoi edges, sites, box, and zero-site unit-box fallback.
void test_voronoi_svg_and_empty_fallback() {
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
    auto fres = fortune::build(sites);
    check(fres.status == fortune::BuildResult::Status::Ok, "voronoi build ok");
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    check(box.has_value(), "voronoi bounding_box ok");
    if (!box.has_value()) {
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);
    const std::string svg = viz::render_voronoi(fres.diagram, sites);
    check(contains(svg, "<svg"), "voronoi svg opens");
    check(contains(svg, "</svg>"), "voronoi svg closes");
    check(contains(svg, "<line "), "voronoi draws edges");
    check(contains(svg, "<circle "), "voronoi draws sites");
    check(contains(svg, "stroke=\"#64748b\""), "voronoi draws bounding box");

    // Zero-site fallback emits valid minimal SVG with unit box.
    dcel::Dcel empty;
    const std::string empty_svg = viz::render_voronoi(empty, {});
    check(contains(empty_svg, "<svg") && contains(empty_svg, "</svg>"), "empty svg valid");
    check(contains(empty_svg, "stroke=\"#64748b\""), "empty svg draws unit box");
}

// R2 & R3: Delaunay SVG and distinct overlay layer styling.
void test_delaunay_and_overlay() {
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}, {2.0, 1.0}};
    auto fres = fortune::build(sites);
    auto ores = oracle::triangulate(sites);
    check(fres.status == fortune::BuildResult::Status::Ok &&
              ores.status == oracle::BuildResult::Status::Ok,
          "overlay builds ok");
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "overlay bounding_box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);

    const std::string d_svg = viz::render_delaunay(ores.tri);
    check(contains(d_svg, "stroke=\"#2563eb\""), "delaunay edges styled blue");
    check(!contains(d_svg, "stroke=\"#1e293b\""), "delaunay omits voronoi edges");

    const std::string o_svg = viz::render_overlay(fres.diagram, ores.tri);
    check(contains(o_svg, "stroke=\"#1e293b\""), "overlay draws voronoi layer");
    check(contains(o_svg, "stroke=\"#2563eb\""), "overlay draws delaunay layer");
}

// R4 & FM4: Beach-line arcs, sweepline, and vertical-ray degenerate arc.
void test_beachline_overlay() {
    const std::vector<geo::Point2> sites = {{0.0, 4.0}, {4.0, 4.0}, {2.0, 1.0}};
    std::vector<fortune::ArcSnapshot> captured;
    double captured_y = 0.0;
    auto fres = fortune::build(sites, [&](double sy, const std::vector<fortune::ArcSnapshot>& bl) {
        if (captured.empty() && bl.size() >= 2) {
            captured = bl;
            captured_y = sy;
        }
    });
    check(fres.status == fortune::BuildResult::Status::Ok && !captured.empty(),
          "captured beachline snapshot");
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "beachline box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);

    viz::RenderOpts opts;
    opts.beachline_y = captured_y;
    opts.beachline = &captured;
    const std::string svg = viz::render_voronoi(fres.diagram, sites, opts);
    check(contains(svg, "stroke=\"#059669\""), "sweepline drawn");
    check(contains(svg, "stroke=\"#10b981\""), "beachline arcs drawn");
    check(!contains(svg, "nan") && !contains(svg, "inf"), "no nan/inf in beachline svg");
}

// R5: Site and circle event points marked distinctly.
void test_event_markers() {
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
    auto fres = fortune::build(sites);
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "event marker box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);

    const std::vector<geo::Point2> se = {{0.0, 0.0}, {4.0, 0.0}};
    const std::vector<geo::Point2> ce = {{2.0, 1.5}};
    viz::RenderOpts opts;
    opts.site_events = &se;
    opts.circle_events = &ce;
    const std::string svg = viz::render_voronoi(fres.diagram, sites, opts);
    check(contains(svg, "stroke=\"#0284c7\""), "site events marked");
    check(contains(svg, "stroke=\"#d97706\""), "circle events marked");
}

// R7: Render 10,000 sites in under 2.0 seconds.
void test_renders_10k_under_2s() {
    const auto sites = sample_uniform(10000, 20270701ULL);
    auto fres = fortune::build(sites);
    check(fres.status == fortune::BuildResult::Status::Ok, "10k build ok");
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "10k box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);

    const auto t0 = std::chrono::steady_clock::now();
    const std::string svg = viz::render_voronoi(fres.diagram, sites);
    const auto t1 = std::chrono::steady_clock::now();
    const double secs = std::chrono::duration<double>(t1 - t0).count();
    check(!svg.empty() && secs < 2.0, "10k sites rendered under 2.0s");
}

// R8 & FM2: Aspect ratio preserved (|sx| == |sy|), content stays within padded viewport.
void test_aspect_ratio_and_zero_span() {
    viz::RenderOpts opts;
    opts.width = 800;
    opts.height = 400;
    opts.padding = 20;

    const fortune::clip::Box world{0.0, 0.0, 100.0, 20.0};
    const viz::View v = viz::fit(world, opts);
    check(std::fabs(std::fabs(v.sx) - std::fabs(v.sy)) <= 1e-12, "uniform scale preserved");
    const geo::Point2 bl = v.map({world.xmin, world.ymin});
    const geo::Point2 tr = v.map({world.xmax, world.ymax});
    check(bl.x >= opts.padding - 1e-9 && tr.x <= opts.width - opts.padding + 1e-9,
          "x stays within padding");
    check(tr.y >= opts.padding - 1e-9 && bl.y <= opts.height - opts.padding + 1e-9,
          "y stays within padding");

    const fortune::clip::Box zero_w{5.0, 0.0, 5.0, 10.0};
    const viz::View zw = viz::fit(zero_w, opts);
    check(std::isfinite(zw.sx) && std::isfinite(zw.sy) && std::isfinite(zw.tx) &&
              std::isfinite(zw.ty),
          "zero-width box fit stays finite");

    // Subnormal spans whose required scale overflows remain finite.
    const std::vector<geo::Point2> tiny_x = {{0.0, 0.0}, {1e-310, 0.0}};
    const auto tx_res = oracle::triangulate(tiny_x);
    const std::string tx_svg = viz::render_delaunay(tx_res.tri);
    check(!contains(tx_svg, "nan") && !contains(tx_svg, "inf"), "tiny x span svg finite");

    const std::vector<geo::Point2> tiny_y = {{0.0, 0.0}, {0.0, 1e-310}};
    const auto ty_res = oracle::triangulate(tiny_y);
    const std::string ty_svg = viz::render_delaunay(ty_res.tri);
    check(!contains(ty_svg, "nan") && !contains(ty_svg, "inf"), "tiny y span svg finite");

    // Narrow translated world box maps both sites inside the padded viewport.
    const std::vector<geo::Point2> shifted = {{1.0, 0.0}, {std::nextafter(1.0, 2.0), 0.0}};
    const fortune::clip::Box sbox{shifted[0].x, 0.0, shifted[1].x, 0.0};
    const viz::View sv = viz::fit(sbox, opts);
    const geo::Point2 mp0 = sv.map(shifted[0]);
    const geo::Point2 mp1 = sv.map(shifted[1]);
    check(mp0.x >= opts.padding - 1e-9 && mp1.x <= opts.width - opts.padding + 1e-9,
          "narrow translated box stays inside viewport");

    // Small-scale beachline snapshot renders parabolas rather than collapsing to vertical rays.
    const std::vector<geo::Point2> small_bl = {{0.0, 4e-13}, {4e-13, 4e-13}, {2e-13, 1e-13}};
    std::vector<fortune::ArcSnapshot> small_snap;
    double small_y = 0.0;
    auto sfres =
        fortune::build(small_bl, [&](double sy, const std::vector<fortune::ArcSnapshot>& bl) {
            if (!small_snap.empty()) {
                return;
            }
            for (const auto& arc : bl) {
                const double dy = std::fabs(arc.focus.y - sy);
                if (dy > 0.0 && dy <= 1e-12) {
                    small_snap = bl;
                    small_y = sy;
                    break;
                }
            }
        });
    check(!small_snap.empty(), "captured nondegenerate small-scale arc");
    const auto smbox = fortune::clip::bounding_box(small_bl, sfres.diagram, 0.10, 1e-13);
    if (smbox.has_value() && !small_snap.empty()) {
        fortune::clip::clip_to_box(small_bl, sfres.diagram, *smbox);
        viz::RenderOpts sopts;
        sopts.beachline_y = small_y;
        sopts.beachline = &small_snap;
        const std::string ssvg = viz::render_voronoi(sfres.diagram, small_bl, sopts);
        // Confirm at least one green arc segment is non-vertical (x1 != x2).
        bool has_sloped_arc = false;
        std::size_t pos = 0;
        while ((pos = ssvg.find("<line x1=\"", pos)) != std::string::npos) {
            const std::size_t end = ssvg.find("/>", pos);
            if (end == std::string::npos) {
                break;
            }
            const std::string tag = ssvg.substr(pos, end - pos);
            pos = end + 2;
            if (!contains(tag, "stroke=\"#10b981\"")) {
                continue;
            }
            const std::size_t x1s = tag.find("x1=\"") + 4;
            const std::size_t x1e = tag.find('"', x1s);
            const std::size_t x2s = tag.find("x2=\"") + 4;
            const std::size_t x2e = tag.find('"', x2s);
            if (tag.substr(x1s, x1e - x1s) != tag.substr(x2s, x2e - x2s)) {
                has_sloped_arc = true;
                break;
            }
        }
        check(has_sloped_arc && !contains(ssvg, "nan"),
              "small-scale beachline renders curved arcs");
    }

    // Empty diagram with beachline_y preserves unit-box fallback height.
    {
        dcel::Dcel empty;
        viz::RenderOpts eopts;
        eopts.beachline_y = 0.5;
        const std::string esvg = viz::render_voronoi(empty, {}, eopts);
        check(contains(esvg, "height=\"960.000\""), "empty diagram keeps unit-box height");
    }

    // Extreme finite bounds (subtracting xmin/xmax overflows) stay finite.
    {
        const fortune::clip::Box ex_x{-1e308, 0.0, 1e308, 1.0};
        const viz::View vx = viz::fit(ex_x, opts);
        const geo::Point2 lx = vx.map({-1e308, 0.0});
        const geo::Point2 rx = vx.map({1e308, 1.0});
        check(std::isfinite(lx.x) && std::isfinite(lx.y) && std::isfinite(rx.x) &&
                  std::isfinite(rx.y),
              "extreme horizontal bounds map finitely");

        const fortune::clip::Box ex_y{0.0, -1e308, 1.0, 1e308};
        const viz::View vy = viz::fit(ex_y, opts);
        const geo::Point2 ly = vy.map({0.0, -1e308});
        const geo::Point2 ry = vy.map({1.0, 1e308});
        check(std::isfinite(ly.x) && std::isfinite(ly.y) && std::isfinite(ry.x) &&
                  std::isfinite(ry.y),
              "extreme vertical bounds map finitely");
    }

    // Sweepline below clipped box remains inside viewport bounds.
    const std::vector<geo::Point2> bsites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 1.0}};
    auto bfres = fortune::build(bsites);
    const auto bbox = fortune::clip::bounding_box(bsites, bfres.diagram);
    if (bbox.has_value()) {
        fortune::clip::clip_to_box(bsites, bfres.diagram, *bbox);
        viz::RenderOpts bopts;
        bopts.beachline_y = -4.0;
        const std::string bsvg = viz::render_voronoi(bfres.diagram, bsites, bopts);
        check(contains(bsvg, "stroke=\"#059669\"") && !contains(bsvg, "y1=\"1100"),
              "sweepline_y included in viewport bounds");
    }
}

// R9: Byte-for-byte determinism across repeated runs.
void test_determinism() {
    const auto sites = sample_uniform(50, 42ULL);
    auto fres = fortune::build(sites);
    auto ores = oracle::triangulate(sites);
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "determinism box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);
    const std::string a = viz::render_overlay(fres.diagram, ores.tri);
    const std::string b = viz::render_overlay(fres.diagram, ores.tri);
    check(a == b, "svg output byte-for-byte deterministic");
}

// R10: Dual adjacency matches oracle and bounded interior edges properly cross their duals.
void test_dual_adjacency_and_crossing() {
    const std::vector<geo::Point2> sites = sample_uniform(25, 999ULL);
    auto fres = fortune::build(sites);
    auto ores = oracle::triangulate(sites);
    const auto box = fortune::clip::bounding_box(sites, fres.diagram);
    if (!box.has_value()) {
        check(false, "duality box missing");
        return;
    }
    fortune::clip::clip_to_box(sites, fres.diagram, *box);
    const auto dual = dcel::to_triangulation::dual_edges(fres.diagram);
    check(dual == ores.tri.edge_set(), "full dual adjacency matches oracle");

    // Verify proper crossing for bounded interior Voronoi edges whose endpoints straddle the
    // Delaunay segment.
    const auto& verts = fres.diagram.vertices();
    const auto& hedges = fres.diagram.half_edges();
    const auto& faces = fres.diagram.faces();
    int crossed = 0;
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        const auto& he = hedges[h];
        if (!he.active || he.twin < 0 || h > he.twin) {
            continue;
        }
        const dcel::FaceId f1 = he.incident_face;
        const dcel::FaceId f2 = hedges[he.twin].incident_face;
        if (f1 < 0 || f2 < 0) {
            continue;
        }
        const geo::Point2& s1 = sites[static_cast<std::size_t>(faces[f1].site_index)];
        const geo::Point2& s2 = sites[static_cast<std::size_t>(faces[f2].site_index)];
        const geo::Point2& v1 = verts[static_cast<std::size_t>(he.origin)].pos;
        const geo::Point2& v2 = verts[static_cast<std::size_t>(hedges[he.twin].origin)].pos;
        const geo::Sign o1 = geo::orient2d(s1, s2, v1);
        const geo::Sign o2 = geo::orient2d(s1, s2, v2);
        if (o1 != geo::Sign::Zero && o2 != geo::Sign::Zero && o1 != o2) {
            check(segments_properly_intersect(s1, s2, v1, v2),
                  "interior voronoi edge crosses dual delaunay edge");
            ++crossed;
        }
    }
    check(crossed > 0, "at least one interior dual crossing verified");
}

}  // namespace

int main() {
    test_voronoi_svg_and_empty_fallback();
    test_delaunay_and_overlay();
    test_beachline_overlay();
    test_event_markers();
    test_renders_10k_under_2s();
    test_aspect_ratio_and_zero_span();
    test_determinism();
    test_dual_adjacency_and_crossing();
    if (g_failures != 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return EXIT_FAILURE;
    }
    std::cout << "viz_test: all checks passed.\n";
    return 0;
}
