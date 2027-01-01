/**
 * @file clip_test.cpp
 * @brief Unit tests for unbounded Voronoi cell clipping (Spec 06 R1-R10).
 */
#include "fortune/clip.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
#include "oracle/bowyer_watson.hpp"

namespace {

bool approx(double a, double b, double tol = 1e-9) {
    return std::fabs(a - b) <= tol;
}

// R1: bounding_box encloses all sites AND finite Voronoi vertices with frac/min_abs margins.
void test_bounding_box_margin() {
    // Near-collinear triangle produces a far Voronoi vertex outside the site bounding box.
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {2.0, 0.0}, {1.0, 0.001}};
    auto res = fortune::build(sites);
    assert(res.status == fortune::BuildResult::Status::Ok);

    const auto box_opt = fortune::clip::bounding_box(sites, res.diagram, 0.10, 1.0);
    assert(box_opt.has_value());
    const auto& box = *box_opt;

    for (const auto& s : sites) {
        assert(s.x > box.xmin && s.x < box.xmax);
        assert(s.y > box.ymin && s.y < box.ymax);
    }
    for (const auto& v : res.diagram.vertices()) {
        assert(v.pos.x > box.xmin && v.pos.x < box.xmax);
        assert(v.pos.y > box.ymin && v.pos.y < box.ymax);
    }

    // Zero-span cluster still expands by min_abs = 1.0.
    const std::vector<geo::Point2> single = {{5.0, -3.0}};
    dcel::Dcel empty;
    const auto sbox = fortune::clip::bounding_box(single, empty, 0.10, 1.0);
    assert(sbox.has_value());
    assert(approx(sbox->xmin, 4.0) && approx(sbox->xmax, 6.0));
    assert(approx(sbox->ymin, -4.0) && approx(sbox->ymax, -2.0));

    // Extreme finite vertex overflow returns std::nullopt.
    dcel::Dcel overflow_dcel;
    overflow_dcel.add_vertex({1.7e308, 0.0});
    assert(!fortune::clip::bounding_box(sites, overflow_dcel, 0.10, 1.0).has_value());
}

// R2: ray_box_intersection resolves rays to exact boundary vertices.
void test_ray_resolved_to_box() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto hit = fortune::clip::ray_box_intersection({5.0, 5.0}, {1.0, 0.0}, box);
    assert(hit.has_value());
    assert(approx(hit->x, 10.0) && approx(hit->y, 5.0));

    const auto miss = fortune::clip::ray_box_intersection({-5.0, 5.0}, {-1.0, 0.0}, box);
    assert(!miss.has_value());

    const auto zero_dir = fortune::clip::ray_box_intersection({5.0, 5.0}, {0.0, 0.0}, box);
    assert(!zero_dir.has_value());
}

// R3: Exterior segment endpoint clipped cleanly using Liang-Barsky.
void test_exterior_segment_clipped() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto seg = fortune::clip::clip_segment({-5.0, 5.0}, {5.0, 5.0}, box);
    assert(seg.has_value());
    assert(approx(seg->first.x, 0.0) && approx(seg->first.y, 5.0));
    assert(approx(seg->second.x, 5.0) && approx(seg->second.y, 5.0));
}

// R4: Fully exterior edge removed cleanly without leaving dangling rays.
void test_fully_exterior_edge_removed() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    assert(!fortune::clip::clip_segment({-5.0, 12.0}, {15.0, 12.0}, box).has_value());
    // Corner-only touch is degenerate and returns std::nullopt.
    assert(!fortune::clip::clip_segment({-1.0, 1.0}, {1.0, -1.0}, box).has_value());

    dcel::Dcel d;
    const dcel::FaceId f0 = d.add_face(0);
    const dcel::FaceId f1 = d.add_face(1);
    const dcel::VertexId v0 = d.add_vertex({-5.0, -5.0});
    const dcel::VertexId v1 = d.add_vertex({-2.0, -5.0});
    const dcel::HalfEdgeId h = d.make_edge(v0, v1, f0, f1);
    fortune::clip::clip_to_box({{2.0, 5.0}, {8.0, 5.0}}, d, box);
    assert(!d.is_active(h));
}

// R5, R6, R7: Boundary cells closed with corners, validator + Euler pass, corners owned by nearest.
void test_boundary_closure_and_validator() {
    const std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
    auto res = fortune::build(sites);
    assert(res.status == fortune::BuildResult::Status::Ok);

    const auto box_opt = fortune::clip::bounding_box(sites, res.diagram);
    assert(box_opt.has_value());
    fortune::clip::clip_to_box(sites, res.diagram, *box_opt);

    for (const auto& he : res.diagram.half_edges()) {
        if (he.active) {
            assert(!he.is_ray);
        }
    }

    const auto rep = dcel::validate::check(res.diagram);
    assert(rep.ok);

    // Every corner belongs to its nearest site's face.
    const geo::Point2 bl{box_opt->xmin, box_opt->ymin};
    bool found_bl_on_site0 = false;
    for (const auto h : res.diagram.face_cycle(0)) {
        const auto& p = res.diagram.vertices()[static_cast<std::size_t>(res.diagram.origin(h))].pos;
        if (approx(p.x, bl.x) && approx(p.y, bl.y)) {
            found_bl_on_site0 = true;
        }
    }
    assert(found_bl_on_site0);
}

// R8: OC-3 dual edges unchanged after clipping to vertex-enclosing box.
void test_oc3_preserved_after_clipping() {
    std::mt19937_64 rng(20260601ULL);
    for (int trial = 0; trial < 20; ++trial) {
        const auto sites = test_gen::gen_uniform(rng, 25);
        auto res = fortune::build(sites);
        assert(res.status == fortune::BuildResult::Status::Ok);
        const auto box = fortune::clip::bounding_box(sites, res.diagram);
        assert(box.has_value());

        const auto pre_dual = dcel::to_triangulation::dual_edges(res.diagram);
        fortune::clip::clip_to_box(sites, res.diagram, *box);
        const auto post_dual = dcel::to_triangulation::dual_edges(res.diagram);
        const auto oracle_res = oracle::triangulate(sites);
        assert(oracle_res.status == oracle::BuildResult::Status::Ok);
        assert(pre_dual == post_dual);
        assert(post_dual == oracle_res.tri.edge_set());
        assert(dcel::validate::check(res.diagram).ok);
    }

    // Degenerate matrix cases with n >= 3 and non-all-collinear.
    for (const auto& tc : test_gen::full_degeneracy_matrix()) {
        if (tc.category == "all_collinear" || tc.category == "exact_duplicates") {
            continue;
        }
        auto res = fortune::build(tc.sites);
        assert(res.status == fortune::BuildResult::Status::Ok);
        const auto box = fortune::clip::bounding_box(tc.sites, res.diagram);
        assert(box.has_value());
        fortune::clip::clip_to_box(tc.sites, res.diagram, *box);
        const auto oracle_res = oracle::triangulate(tc.sites);
        assert(oracle_res.status == oracle::BuildResult::Status::Ok);
        assert(dcel::to_triangulation::dual_edges(res.diagram) == oracle_res.tri.edge_set());
        assert(dcel::validate::check(res.diagram).ok);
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
        assert(box.has_value());
        fortune::clip::clip_to_box(one, d, *box);
        const auto rep = dcel::validate::check(d);
        assert(rep.ok && rep.v == 4 && rep.e == 4 && rep.f == 1);
    }
    // n == 2 (doubly-infinite bisector line)
    {
        const std::vector<geo::Point2> two = {{0.0, 0.0}, {4.0, 0.0}};
        dcel::Dcel d;
        const dcel::FaceId f0 = d.add_face(0);
        const dcel::FaceId f1 = d.add_face(1);
        d.make_edge(-1, -1, f0, f1);
        const auto box = fortune::clip::bounding_box(two, d);
        assert(box.has_value());
        fortune::clip::clip_to_box(two, d, *box);
        const auto rep = dcel::validate::check(d);
        assert(rep.ok && rep.f == 2);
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
        assert(box.has_value());
        fortune::clip::clip_to_box(col, d, *box);
        const auto rep = dcel::validate::check(d);
        assert(rep.ok && rep.f == 3);
    }
}

// R10: Parallel rays and rays through box corners resolve deterministically with no NaN.
void test_parallel_and_corner_rays() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};
    const auto p_x = fortune::clip::ray_box_intersection({2.0, 5.0}, {0.0, 3.0}, box);
    assert(p_x.has_value() && approx(p_x->x, 2.0) && approx(p_x->y, 10.0));

    const auto p_y = fortune::clip::ray_box_intersection({2.0, 5.0}, {-4.0, 0.0}, box);
    assert(p_y.has_value() && approx(p_y->x, 0.0) && approx(p_y->y, 5.0));

    const auto corner = fortune::clip::ray_box_intersection({2.0, 2.0}, {1.0, 1.0}, box);
    assert(corner.has_value() && approx(corner->x, 10.0) && approx(corner->y, 10.0));

    const auto on_edge = fortune::clip::ray_box_intersection({0.0, 2.0}, {0.0, 1.0}, box);
    assert(on_edge.has_value() && approx(on_edge->x, 0.0) && approx(on_edge->y, 10.0));
}

// Regression tests for CodeRabbit review findings (small/huge scales, subnormal dirs, tight box).
void test_edge_scales_and_tight_box() {
    const fortune::clip::Box box{0.0, 0.0, 10.0, 10.0};

    // Subnormal direction component must not reject valid Y exit.
    const auto sub_ray = fortune::clip::ray_box_intersection({5.0, 5.0}, {1e-310, 1.0}, box);
    assert(sub_ray.has_value() && approx(sub_ray->x, 5.0) && approx(sub_ray->y, 10.0));

    // Interior segment with subnormal dx must remain accepted.
    const auto sub_seg = fortune::clip::clip_segment({0.0, 1.0}, {1e-310, 2.0}, box);
    assert(sub_seg.has_value() && approx(sub_seg->first.y, 1.0) && approx(sub_seg->second.y, 2.0));
    (void)sub_seg;

    // Huge single site bounding_box does not collapse to zero width.
    {
        const std::vector<geo::Point2> huge = {{1e20, 0.0}};
        dcel::Dcel d;
        d.add_face(0);
        const auto hbox = fortune::clip::bounding_box(huge, d);
        assert(hbox.has_value() && hbox->xmin < hbox->xmax && hbox->ymin < hbox->ymax);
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
        assert(rep.ok && rep.f == 2);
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
        assert(rep.ok && rep.f == 2);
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
        assert(rep.ok && rep.f == 2);
    }

    // Tight box dropping all exterior rays leaves one rectangular cell with valid face_cycle(0).
    {
        const std::vector<geo::Point2> tri = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}};
        auto res = fortune::build(tri);
        assert(res.status == fortune::BuildResult::Status::Ok);
        const fortune::clip::Box tight{0.0, 0.0, 1.0, 1.0};
        fortune::clip::clip_to_box(tri, res.diagram, tight);
        const auto rep = dcel::validate::check(res.diagram);
        assert(rep.ok && rep.v == 4 && rep.e == 4 && rep.f == 1);
        assert(res.diagram.face_cycle(0).items.size() == 4);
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
    std::cout << "clip_test: all checks passed.\n";
    return 0;
}
