/**
 * @file clip_test.cpp
 * @brief Unit tests for unbounded Voronoi cell clipping (Spec 06 R1-R10).
 */
#include "fortune/clip.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
#include "oracle/bowyer_watson.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL: " << msg << "\n";
        ++g_failures;
    }
}

bool approx(double a, double b, double tol = 1e-9) {
    return std::fabs(a - b) <= tol;
}

// R1: bounding_box encloses all sites AND finite Voronoi vertices with frac/min_abs margins.
void test_bounding_box_margin() {
    // Near-collinear triangle produces a far Voronoi vertex outside the site bounding box.
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 0.001}};
    auto res = fortune::build(sites);
    check(res.status == fortune::BuildResult::Status::Ok, "near-collinear build ok");

    const auto box_opt = fortune::clip::bounding_box(sites, res.diagram, 0.10, 1.0);
    check(box_opt.has_value(), "bounding_box returns value");
    if (!box_opt.has_value()) {
        return;
    }
    const auto& box = *box_opt;

    for (const auto& s : sites) {
        check(s.x > box.xmin && s.x < box.xmax, "site x strictly inside box");
        check(s.y > box.ymin && s.y < box.ymax, "site y strictly inside box");
    }
    for (const auto& v : res.diagram.vertices()) {
        check(v.pos.x > box.xmin && v.pos.x < box.xmax, "vertex x strictly inside box");
        check(v.pos.y > box.ymin && v.pos.y < box.ymax, "vertex y strictly inside box");
    }

    // Zero-span cluster still expands by min_abs = 1.0.
    const std::vector<geo::Point2> single = {{5.0, -3.0}};
    dcel::Dcel empty;
    const auto sbox = fortune::clip::bounding_box(single, empty, 0.10, 1.0);
    check(sbox.has_value(), "zero-span bounding_box present");
    if (sbox.has_value()) {
        check(approx(sbox->xmin, 4.0) && approx(sbox->xmax, 6.0), "zero-span x margin");
        check(approx(sbox->ymin, -4.0) && approx(sbox->ymax, -2.0), "zero-span y margin");
    }

    // Extreme finite vertex overflow returns std::nullopt.
    dcel::Dcel overflow_dcel;
    overflow_dcel.add_vertex({1.7e308, 0.0});
    check(!fortune::clip::bounding_box(sites, overflow_dcel, 0.10, 1.0).has_value(),
          "overflow vertex returns nullopt");
}

// R2: ray_box_intersection resolves rays to exact boundary vertices.
void test_ray_resolved_to_box() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto hit = fortune::clip::ray_box_intersection({5.0, 5.0}, {1.0, 0.0}, box);
    check(hit.has_value() && approx(hit->x, 10.0) && approx(hit->y, 5.0), "ray hits right edge");

    const auto miss = fortune::clip::ray_box_intersection({-5.0, 5.0}, {-1.0, 0.0}, box);
    check(!miss.has_value(), "disjoint ray returns nullopt");

    const auto zero_dir = fortune::clip::ray_box_intersection({5.0, 5.0}, {0.0, 0.0}, box);
    check(!zero_dir.has_value(), "zero-dir ray returns nullopt");
}

// R3: Exterior segment endpoint clipped cleanly using Liang-Barsky.
void test_exterior_segment_clipped() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto seg = fortune::clip::clip_segment({-5.0, 5.0}, {5.0, 5.0}, box);
    check(seg.has_value() && approx(seg->first.x, 0.0) && approx(seg->first.y, 5.0) &&
              approx(seg->second.x, 5.0) && approx(seg->second.y, 5.0),
          "segment clipped to box");
}

// R4: Fully exterior edge removed cleanly without leaving dangling rays.
void test_fully_exterior_edge_removed() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    check(!fortune::clip::clip_segment({-5.0, 12.0}, {15.0, 12.0}, box).has_value(),
          "fully exterior segment rejected");
    // Corner-only touch is degenerate and returns std::nullopt.
    check(!fortune::clip::clip_segment({-1.0, 1.0}, {1.0, -1.0}, box).has_value(),
          "corner-only touch rejected");

    dcel::Dcel d;
    const dcel::FaceId f0 = d.add_face(0);
    const dcel::FaceId f1 = d.add_face(1);
    const dcel::VertexId v0 = d.add_vertex({-5.0, -5.0});
    const dcel::VertexId v1 = d.add_vertex({-2.0, -5.0});
    const dcel::HalfEdgeId h = d.make_edge(v0, v1, f0, f1);
    fortune::clip::clip_to_box({{2.0, 5.0}, {8.0, 5.0}}, d, box);
    check(!d.is_active(h), "fully exterior edge tombstoned");
}

// R5, R6, R7: Boundary cells closed with corners, validator + Euler pass, corners owned by nearest.
void test_boundary_closure_and_validator() {
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
    auto res = fortune::build(sites);
    check(res.status == fortune::BuildResult::Status::Ok, "triangle build ok");

    const auto box_opt = fortune::clip::bounding_box(sites, res.diagram);
    check(box_opt.has_value(), "triangle bounding_box present");
    if (!box_opt.has_value()) {
        return;
    }
    fortune::clip::clip_to_box(sites, res.diagram, *box_opt);

    for (const auto& he : res.diagram.half_edges()) {
        if (he.active) {
            check(!he.is_ray, "no unresolved ray after clip");
        }
    }

    const auto rep = dcel::validate::check(res.diagram);
    check(rep.ok, "triangle clipped DCEL valid");

    // Every corner belongs to its nearest site's face.
    const geo::Point2 bl{box_opt->xmin, box_opt->ymin};
    bool found_bl_on_site0 = false;
    for (const auto h : res.diagram.face_cycle(0)) {
        const auto& p = res.diagram.vertices()[static_cast<std::size_t>(res.diagram.origin(h))].pos;
        if (approx(p.x, bl.x) && approx(p.y, bl.y)) {
            found_bl_on_site0 = true;
        }
    }
    check(found_bl_on_site0, "bottom-left corner assigned to site 0");
}

// R8: OC-3 dual edges unchanged after clipping to vertex-enclosing box.
void test_oc3_preserved_after_clipping() {
    std::mt19937_64 rng(20260601ULL);
    for (int trial = 0; trial < 20; ++trial) {
        const auto sites = test_gen::gen_uniform(rng, 25);
        auto res = fortune::build(sites);
        check(res.status == fortune::BuildResult::Status::Ok, "random build ok");
        const auto box = fortune::clip::bounding_box(sites, res.diagram);
        check(box.has_value(), "random bounding_box present");
        if (!box.has_value()) {
            continue;
        }

        const auto pre_dual = dcel::to_triangulation::dual_edges(res.diagram);
        fortune::clip::clip_to_box(sites, res.diagram, *box);
        const auto post_dual = dcel::to_triangulation::dual_edges(res.diagram);
        const auto oracle_res = oracle::triangulate(sites);
        check(oracle_res.status == oracle::BuildResult::Status::Ok, "oracle ok");
        check(pre_dual == post_dual, "pre/post dual unchanged");
        check(post_dual == oracle_res.tri.edge_set(), "post dual matches oracle");
        check(dcel::validate::check(res.diagram).ok, "random clipped DCEL valid");
    }

    // Degenerate matrix cases with n >= 3 and non-all-collinear.
    for (const auto& tc : test_gen::full_degeneracy_matrix()) {
        if (tc.category == "all_collinear" || tc.category == "exact_duplicates") {
            continue;
        }
        auto res = fortune::build(tc.sites);
        check(res.status == fortune::BuildResult::Status::Ok, "degenerate build ok");
        const auto box = fortune::clip::bounding_box(tc.sites, res.diagram);
        check(box.has_value(), "degenerate bounding_box present");
        if (!box.has_value()) {
            continue;
        }
        fortune::clip::clip_to_box(tc.sites, res.diagram, *box);
        const auto oracle_res = oracle::triangulate(tc.sites);
        check(oracle_res.status == oracle::BuildResult::Status::Ok, "degenerate oracle ok");
        check(dcel::to_triangulation::dual_edges(res.diagram) == oracle_res.tri.edge_set(),
              "degenerate dual matches oracle");
        check(dcel::validate::check(res.diagram).ok, "degenerate clipped DCEL valid");
    }
}

// R9: Single-site whole-box cell, two-site bisector, and all-collinear stay valid & closed.
void test_degenerate_low_n_and_collinear() {
    // n == 1 (whole-box single-site cell)
    {
        const std::vector<geo::Point2> one = {{1.0, 2.0}};
        dcel::Dcel d;
        d.add_face(0);
        const auto box = fortune::clip::bounding_box(one, d);
        check(box.has_value(), "n==1 bounding_box present");
        if (box.has_value()) {
            fortune::clip::clip_to_box(one, d, *box);
            const auto rep = dcel::validate::check(d);
            check(rep.ok && rep.v == 4 && rep.e == 4 && rep.f == 1, "n==1 whole-box valid");
        }
    }
    // n == 2 (doubly-infinite bisector line)
    {
        const std::vector<geo::Point2> two = {{0.0, 0.0}, {4.0, 0.0}};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        const auto box = fortune::clip::bounding_box(two, d);
        check(box.has_value(), "n==2 bounding_box present");
        if (box.has_value()) {
            fortune::clip::clip_to_box(two, d, *box);
            const auto rep = dcel::validate::check(d);
            check(rep.ok && rep.f == 2, "n==2 bisector valid");
        }
    }
    // all_collinear (sequence of parallel doubly-infinite bisectors)
    {
        const std::vector<geo::Point2> col = {{0.0, 0.0}, {2.0, 0.0}, {4.0, 0.0}};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        const dcel::FaceId f2 = d.add_face(2);
        d.make_edge(-1, -1, f0, f1);
        d.make_edge(-1, -1, f1, f2);
        const auto box = fortune::clip::bounding_box(col, d);
        check(box.has_value(), "all_collinear bounding_box present");
        if (box.has_value()) {
            fortune::clip::clip_to_box(col, d, *box);
            const auto rep = dcel::validate::check(d);
            check(rep.ok && rep.f == 3, "all_collinear valid");
        }
    }
}

// R10: Parallel rays and rays through box corners resolve deterministically with no NaN.
void test_parallel_and_corner_rays() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto p_x = fortune::clip::ray_box_intersection({2.0, 5.0}, {0.0, 3.0}, box);
    check(p_x.has_value() && approx(p_x->x, 2.0) && approx(p_x->y, 10.0), "vertical ray hits top");

    const auto p_y = fortune::clip::ray_box_intersection({2.0, 5.0}, {-4.0, 0.0}, box);
    check(p_y.has_value() && approx(p_y->x, 0.0) && approx(p_y->y, 5.0), "horiz ray hits left");

    const auto corner = fortune::clip::ray_box_intersection({2.0, 2.0}, {1.0, 1.0}, box);
    check(corner.has_value() && approx(corner->x, 10.0) && approx(corner->y, 10.0),
          "ray hits top-right corner");

    const auto on_edge = fortune::clip::ray_box_intersection({0.0, 2.0}, {0.0, 1.0}, box);
    check(on_edge.has_value() && approx(on_edge->x, 0.0) && approx(on_edge->y, 10.0),
          "ray along edge hits corner");
}

// Regression tests for CodeRabbit review findings (small/huge scales, subnormal dirs, tight box,
// deduplicated sites, boundary bisectors, zero-length clipped rays, distant ownership).
void test_edge_scales_and_tight_box() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};

    // Subnormal direction component must not reject valid exit.
    const auto sub_ray = fortune::clip::ray_box_intersection({5.0, 5.0}, {1e-310, 1.0}, box);
    check(sub_ray.has_value() && approx(sub_ray->x, 5.0) && approx(sub_ray->y, 10.0),
          "subnormal dx ray exits top");

    const auto sub_only = fortune::clip::ray_box_intersection({5.0, 5.0}, {1e-310, 0.0}, box);
    check(sub_only.has_value() && approx(sub_only->x, 10.0) && approx(sub_only->y, 5.0),
          "subnormal-only ray exits right");

    // Interior segment with subnormal dx must remain accepted.
    const auto sub_seg = fortune::clip::clip_segment({0.0, 1.0}, {1e-310, 2.0}, box);
    check(sub_seg.has_value() && approx(sub_seg->first.y, 1.0) && approx(sub_seg->second.y, 2.0),
          "subnormal dx segment accepted");

    // Huge single site bounding_box does not collapse to zero width.
    {
        const std::vector<geo::Point2> huge = {{1e20, 0.0}};
        dcel::Dcel d;
        d.add_face(0);
        const auto hbox = fortune::clip::bounding_box(huge, d);
        check(hbox.has_value() && hbox->xmin < hbox->xmax && hbox->ymin < hbox->ymax,
              "huge single-site box has positive span");
    }

    // Tiny-scale two-site bisector keeps distinct corners and edges.
    {
        const std::vector<geo::Point2> tiny = {{0.0, 0.0}, {4e-13, 0.0}};
        const fortune::clip::Box tbox{-1e-13, -1e-13, 5e-13, 1e-13};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        fortune::clip::clip_to_box(tiny, d, tbox);
        const auto rep = dcel::validate::check(d);
        check(rep.ok && rep.f == 2, "tiny-scale two-site valid");
    }

    // Large-scale two-site bisector sorts perimeter parameters properly.
    {
        const std::vector<geo::Point2> large = {{0.0, 0.0}, {4e12, 0.0}};
        const fortune::clip::Box lbox{-1e12, -1e12, 5e12, 1e12};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        fortune::clip::clip_to_box(large, d, lbox);
        const auto rep = dcel::validate::check(d);
        check(rep.ok && rep.f == 2, "large-scale two-site valid");
    }

    // Extreme-scale (1e200) nearest-site distance comparison must not overflow.
    {
        const std::vector<geo::Point2> big = {{0.0, 0.0}, {1e200, 0.0}};
        const fortune::clip::Box bbox{-1e199, -1e199, 1.1e200, 1e199};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        fortune::clip::clip_to_box(big, d, bbox);
        const auto rep = dcel::validate::check(d);
        check(rep.ok && rep.f == 2, "1e200 two-site valid");
    }

    // Tight box dropping all exterior rays leaves one rectangular cell with valid face_cycle(0).
    {
        const std::vector<geo::Point2> tri = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
        auto res = fortune::build(tri);
        check(res.status == fortune::BuildResult::Status::Ok, "tight-box build ok");
        const fortune::clip::Box tight{0.0, 0.0, 1.0, 1.0};
        fortune::clip::clip_to_box(tri, res.diagram, tight);
        const auto rep = dcel::validate::check(res.diagram);
        check(rep.ok && rep.v == 4 && rep.e == 4 && rep.f == 1, "tight-box Euler ok");
        check(res.diagram.face_cycle(0).items.size() == 4, "tight-box face 0 has 4 edges");
    }

    // Near-collinear height 1e-10 preserves distant boundary ownership.
    {
        const std::vector<geo::Point2> flat = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 1e-10}};
        auto res = fortune::build(flat);
        check(res.status == fortune::BuildResult::Status::Ok, "1e-10 flat build ok");
        const auto fbox = fortune::clip::bounding_box(flat, res.diagram);
        check(fbox.has_value(), "1e-10 flat box present");
        if (fbox.has_value()) {
            fortune::clip::clip_to_box(flat, res.diagram, *fbox);
            check(dcel::validate::check(res.diagram).ok, "1e-10 flat clipped DCEL valid");
        }
    }

    // Duplicate input sites match fortune::build() deduplicated indices.
    {
        const std::vector<geo::Point2> dup = {{0.0, 0.0}, {0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
        auto res = fortune::build(dup);
        check(res.status == fortune::BuildResult::Status::Ok, "dup build ok");
        const auto dbox = fortune::clip::bounding_box(dup, res.diagram);
        check(dbox.has_value(), "dup box present");
        if (dbox.has_value()) {
            fortune::clip::clip_to_box(dup, res.diagram, *dbox);
            check(dcel::validate::check(res.diagram).ok, "dup clipped DCEL valid");
        }
    }

    // Outward ray starting on boundary with zero-length hit is removed instead of self-looping.
    {
        const std::vector<geo::Point2> tri = {{0.0, 0.0}, {4.0, 1.0}, {1.0, 4.0}};
        auto res = fortune::build(tri);
        check(res.status == fortune::BuildResult::Status::Ok, "boundary-vertex build ok");
        const fortune::clip::Box bvbox{1.7, 1.7, 5.0, 5.0};
        fortune::clip::clip_to_box(tri, res.diagram, bvbox);
        check(dcel::validate::check(res.diagram).ok, "boundary-vertex clipped DCEL valid");
    }

    // Bisector lying directly on a box boundary edge is replaced by one perimeter edge.
    {
        const std::vector<geo::Point2> two = {{0.0, 0.0}, {4.0, 0.0}};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        fortune::clip::clip_to_box(two, d, {-1.0, -1.0, 2.0, 1.0});
        const auto rep = dcel::validate::check(d);
        check(rep.ok && rep.v == 4 && rep.e == 4 && rep.f == 1, "coincident bisector valid");
    }

    // Reversed site order and shifted box (both sites outside) still resolve tie from interior.
    {
        const std::vector<geo::Point2> two_rev = {{4.0, 0.0}, {0.0, 0.0}};
        dcel::Dcel d1;
        d1.make_edge(-1, -1, d1.add_face(0), d1.add_face(1));
        fortune::clip::clip_to_box(two_rev, d1, {-1.0, -1.0, 2.0, 1.0});
        const auto r1 = dcel::validate::check(d1);
        check(r1.ok && r1.v == 4 && r1.e == 4 && r1.f == 1, "reversed tie inside box valid");

        dcel::Dcel d2;
        d2.make_edge(-1, -1, d2.add_face(0), d2.add_face(1));
        fortune::clip::clip_to_box(two_rev, d2, {-1.0, 1.0, 2.0, 3.0});
        const auto r2 = dcel::validate::check(d2);
        check(r2.ok && r2.v == 4 && r2.e == 4 && r2.f == 1, "reversed tie shifted box valid");
    }

    // Ultra-flat triangle (height 1e-14) preserves distinct upper boundary intersections.
    {
        const std::vector<geo::Point2> ultra = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 1e-14}};
        auto res = fortune::build(ultra);
        check(res.status == fortune::BuildResult::Status::Ok, "1e-14 ultra-flat build ok");
        const auto ubox = fortune::clip::bounding_box(ultra, res.diagram);
        check(ubox.has_value(), "1e-14 ultra-flat box present");
        if (ubox.has_value()) {
            fortune::clip::clip_to_box(ultra, res.diagram, *ubox);
            check(dcel::validate::check(res.diagram).ok, "1e-14 ultra-flat DCEL valid");
            check(res.diagram.face_cycle(2).items.size() == 3, "1e-14 site 2 has 3 edges");
        }
    }

    // Unused duplicate tombstoned vertices do not break perimeter edge emission.
    {
        const std::vector<geo::Point2> two = {{0.0, 0.0}, {4.0, 0.0}};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        const dcel::VertexId dead1 = d.add_vertex({5.0, -1.0});
        const dcel::VertexId dead2 = d.add_vertex({5.0, -1.0});
        const dcel::HalfEdgeId dead_e = d.make_edge(dead1, dead2, f0, f1);
        d.remove_edge(dead_e);
        fortune::clip::clip_to_box(two, d, {-1.0, -1.0, 5.0, 1.0});
        const auto rep = dcel::validate::check(d);
        check(rep.ok && rep.f == 2, "unused duplicate vertices ignored");
    }
}

}  // namespace

int main() {
    test_bounding_box_margin();
    test_ray_resolved_to_box();
    test_exterior_segment_clipped();
    test_fully_exterior_edge_removed();
    test_boundary_closure_and_validator();
    test_oc3_preserved_after_clipping();
    test_degenerate_low_n_and_collinear();
    test_parallel_and_corner_rays();
    test_edge_scales_and_tight_box();
    if (g_failures != 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return EXIT_FAILURE;
    }
    std::cout << "clip_test: all checks passed.\n";
    return 0;
}
