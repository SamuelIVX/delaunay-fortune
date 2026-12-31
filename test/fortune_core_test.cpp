/**
 * @file fortune_core_test.cpp
 * @brief Unit and differential tests for Spec 04 Fortune's sweepline core (OC-3).
 */
#include "fortune/fortune.hpp"

#include <cmath>
#include <iostream>
#include <random>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/breakpoint.hpp"
#include "fortune/event_queue.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* name) {
    if (!cond) {
        std::cerr << "FAIL: " << name << "\n";
        ++g_failures;
    }
}

void test_event_queue_order() {
    fortune::EventQueue q;
    fortune::Event e1;
    e1.kind = fortune::Event::Kind::Site;
    e1.point = {2.0, 5.0};
    fortune::Event e2;
    e2.kind = fortune::Event::Kind::Site;
    e2.point = {1.0, 5.0};
    fortune::Event e3;
    e3.kind = fortune::Event::Kind::Circle;
    e3.point = {1.0, 5.0};
    fortune::Event e4;
    e4.kind = fortune::Event::Kind::Site;
    e4.point = {0.0, 10.0};

    q.push(e1);
    q.push(e3);
    q.push(e2);
    q.push(e4);

    check(q.pop().point.y == 10.0, "pops greatest y first");
    const auto p2 = q.pop();
    check(p2.point.x == 1.0 && p2.kind == fortune::Event::Kind::Site,
          "tie breaks by x then Site before Circle");
    const auto p3 = q.pop();
    check(p3.point.x == 1.0 && p3.kind == fortune::Event::Kind::Circle, "Circle after Site");
    check(q.pop().point.x == 2.0, "larger x last");
}

void test_breakpoint_roots_and_equal_y() {
    // Verified analytic case: fl=(0,2), fr=(2,1), sweep_y=0 -> root = 4 - sqrt(10) ~ 0.837722.
    const double x1 = fortune::breakpoint::x_of({0.0, 2.0}, {2.0, 1.0}, 0.0);
    check(std::fabs(x1 - (4.0 - std::sqrt(10.0))) < 1e-12, "breakpoint selects left-to-right root");

    // Reversed foci: fl=(2,1), fr=(0,2), sweep_y=0 -> root = 4 + sqrt(10) ~ 7.162278.
    const double x2 = fortune::breakpoint::x_of({2.0, 1.0}, {0.0, 2.0}, 0.0);
    check(std::fabs(x2 - (4.0 + std::sqrt(10.0))) < 1e-12, "breakpoint selects reversed root");

    // Equal focus y -> exact midpoint.
    const double xm = fortune::breakpoint::x_of({1.0, 5.0}, {5.0, 5.0}, 2.0);
    check(xm == 3.0, "breakpoint equal focus y is midpoint");

    // Site directly on sweepline -> vertical ray at that site's x.
    const double xv = fortune::breakpoint::x_of({1.0, 5.0}, {4.0, 2.0}, 2.0);
    check(xv == 4.0, "breakpoint right focus on sweepline");

    // Translated large-x configuration: fl=(1e9,2), fr=(1e9,1), sweep_y=0 -> 1e9 - sqrt(2).
    const double xt = fortune::breakpoint::x_of({1e9, 2.0}, {1e9, 1.0}, 0.0);
    check(std::fabs(xt - (1e9 - std::sqrt(2.0))) < 1e-6, "breakpoint translated frame precision");

    // Distinct heights whose sweep distances round equal: returns finite ~0.5 for (0,1)->(1,1+u)
    // and far negative value (~ -1.8e16) for reversed order (1,1+u)->(0,1).
    const double u = std::ldexp(1.0, -52);
    const double xe = fortune::breakpoint::x_of({0.0, 1.0}, {1.0, 1.0 + u}, -1.0);
    check(std::isfinite(xe) && std::fabs(xe - 0.5) < 1e-12,
          "breakpoint equal rounded sweep distance");
    const double xrev = fortune::breakpoint::x_of({1.0, 1.0 + u}, {0.0, 1.0}, -1.0);
    check(std::isfinite(xrev) && xrev < -1e15, "breakpoint reversed nearly-equal height");

    // Near-equal height cancellation resistance with sweep_y = 0.
    const double xc = fortune::breakpoint::x_of({0.0, 1.0}, {1.0, 1.0 + u}, 0.0);
    check(std::isfinite(xc) && std::fabs(xc - 0.5) < 1e-12,
          "breakpoint cancellation-resistant root");

    // Very small coordinates (underflow guard via local scaling).
    const double s = 1e-90;
    const double xs = fortune::breakpoint::x_of({0.0, 2.0 * s}, {2.0 * s, s}, 0.0);
    check(std::fabs(xs - (4.0 - std::sqrt(10.0)) * s) < 1e-12 * s,
          "breakpoint small-scale underflow guard");

    // Skewed large-x / tiny-y coordinates (coefficient rescaling before discriminant).
    const double xsk = fortune::breakpoint::x_of({0.0, 2e-100}, {2e74, 1e-100}, 0.0);
    check(std::fabs(xsk - 1.171572875e74) < 1e66, "breakpoint skewed discriminant rescaling");
}

void test_circle_vertex_and_snapshot_callback() {
    // Single acute triangle: one Voronoi vertex at exact circumcenter (0.5, 0.5).
    std::vector<geo::Point2> tri = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    double last_y = 1e300;
    bool monotonic = true;
    int callbacks = 0;
    auto res = fortune::build(tri, [&](double sy, const std::vector<fortune::ArcSnapshot>& snap) {
        if (sy > last_y) {
            monotonic = false;
        }
        last_y = sy;
        if (snap.empty()) {
            monotonic = false;
        }
        ++callbacks;
    });
    check(res.status == fortune::BuildResult::Status::Ok, "triangle build Ok");
    check(res.site_events_processed == 3, "3 site events");
    check(res.circle_events_processed <= 1, "at most 2n-5 circle events");
    check(res.diagram.vertices().size() == 1, "single Voronoi vertex");
    if (res.diagram.vertices().size() == 1) {
        const auto pos = res.diagram.vertices()[0].pos;
        check(std::fabs(pos.x - 0.5) < 1e-12 && std::fabs(pos.y - 0.5) < 1e-12,
              "circleEventRecordsCircumcenterVoronoiVertex");
    }
    check(callbacks > 0 && monotonic, "on_snapshot invoked with non-increasing sweep_y");

    // Check OC-3 match against oracle.
    auto ora = oracle::triangulate(tri);
    check(oracle::checks::same_edge_set(dcel::to_triangulation::dual_edges(res.diagram),
                                        ora.tri.edge_set()),
          "triangle dual matches oracle");

    // Verify outgoing ray between (0,0) and (1,0) extends downward (ray_dir.y < 0).
    bool found_down_ray = false;
    for (const auto& he : res.diagram.half_edges()) {
        if (!he.active || !he.is_ray || he.origin == -1) {
            continue;
        }
        const auto f_a = he.incident_face;
        const auto f_b = res.diagram.half_edges()[static_cast<std::size_t>(he.twin)].incident_face;
        if ((f_a == 0 && f_b == 1) || (f_a == 1 && f_b == 0)) {
            if (he.ray_dir.y < 0.0) {
                found_down_ray = true;
            }
        }
    }
    check(found_down_ray, "ray between (0,0) and (1,0) extends downward");

    // Top-site tie regression: {{-1,1},{1,1},{0,0}} -> ray between top sites extends upward.
    auto top_res = fortune::build({{-1.0, 1.0}, {1.0, 1.0}, {0.0, 0.0}});
    bool found_up_ray = false;
    for (const auto& he : top_res.diagram.half_edges()) {
        if (he.active && he.is_ray && he.origin != -1 && he.incident_face == 0 &&
            top_res.diagram.half_edges()[static_cast<std::size_t>(he.twin)].incident_face == 1) {
            if (he.ray_dir.y > 0.0) {
                found_up_ray = true;
            }
        }
    }
    check(found_up_ray, "top-site ray extends upward after origin attached");

    // Bounded interior face traversal regression: site (0,1) in {{-2,0},{2,0},{0,3},{0,1}}.
    auto bnd_res = fortune::build({{-2.0, 0.0}, {2.0, 0.0}, {0.0, 3.0}, {0.0, 1.0}});
    int bnd_edges = 0;
    for (dcel::HalfEdgeId h : bnd_res.diagram.face_cycle(3)) {
        (void)h;
        ++bnd_edges;
    }
    check(bnd_edges == 3, "bounded interior Voronoi face has 3 linked edges");

    // Ray normalization regression: {{0,2},{-1,0},{2,-1}} validates with non-zero ray_dir.
    auto rn_res = fortune::build({{0.0, 2.0}, {-1.0, 0.0}, {2.0, -1.0}});
    check(dcel::validate::check(rn_res.diagram).ok, "ray normalization validates");
    for (const auto& he : rn_res.diagram.half_edges()) {
        if (he.active && he.is_ray) {
            check(he.ray_dir.x != 0.0 || he.ray_dir.y != 0.0, "ray has non-zero ray_dir");
        }
    }

    // Callback monotonicity regression on accepted rounding ties.
    double prev_y = 1e300;
    bool tie_mono = true;
    const std::vector<geo::Point2> tie_pts = {
        {435.0, -665e-6}, {-222.0, -893e-6}, {-769.0, -747e-6}};
    auto on_tie = [&](double sy, const std::vector<fortune::ArcSnapshot>&) {
        if (sy > prev_y) {
            tie_mono = false;
        }
        prev_y = sy;
    };
    auto tie_res = fortune::build(tie_pts, on_tie);
    check(tie_res.status == fortune::BuildResult::Status::Ok && tie_mono,
          "callback sweep_y monotonic on rounding tie");

    // Outward ray regression: {{0,0},{4,0},{1,3}} ray between 0 and 2 leaves (2,1) with (-3,1).
    auto out_res = fortune::build({{0.0, 0.0}, {4.0, 0.0}, {1.0, 3.0}});
    bool found_out_02 = false;
    for (const auto& he : out_res.diagram.half_edges()) {
        if (!he.active || !he.is_ray || he.origin == -1) {
            continue;
        }
        const auto fa = he.incident_face;
        const auto fb =
            out_res.diagram.half_edges()[static_cast<std::size_t>(he.twin)].incident_face;
        if ((fa == 0 && fb == 2) || (fa == 2 && fb == 0)) {
            if (he.ray_dir.x < 0.0 && he.ray_dir.y > 0.0) {
                found_out_02 = true;
            }
        }
    }
    check(found_out_02, "ray between (0,0) and (1,3) points outward (-3,1)");

    // Skewed large-x / tiny-y differential regression.
    std::vector<geo::Point2> sk_pts = {{8.6e73, 1.3e-101},
                                       {-6.2e73, 9.3e-101},
                                       {8.9e73, 5.3e-101},
                                       {6e72, -3.9e-101}};
    auto sk_ora = oracle::triangulate(sk_pts);
    auto sk_fort = fortune::build(sk_pts);
    check(sk_fort.status == fortune::BuildResult::Status::Ok &&
              oracle::checks::same_edge_set(dcel::to_triangulation::dual_edges(sk_fort.diagram),
                                            sk_ora.tri.edge_set()),
          "skewed large-x tiny-y build matches oracle");
    const double u = std::ldexp(1.0, -52);
    std::vector<geo::Point2> ne_pts = {{0.0, 1.0}, {1.0, 1.0 + u}, {0.25, 0.0}, {-1.0, -1.0}};
    auto ne_ora = oracle::triangulate(ne_pts);
    auto ne_fort = fortune::build(ne_pts);
    check(ne_fort.status == fortune::BuildResult::Status::Ok &&
              oracle::checks::same_edge_set(dcel::to_triangulation::dual_edges(ne_fort.diagram),
                                            ne_ora.tri.edge_set()),
          "nearly-equal height pair matches oracle");
}

void test_diverging_triple_and_bst_vs_list() {
    // CCW (diverging) triple whose circumcircle bottom lies below the lower sites:
    // Fortune must NOT enqueue a false circle event for the diverging order.
    std::vector<geo::Point2> pts = {{0.0, 10.0}, {2.0, 9.0}, {4.0, 10.0}, {2.0, 4.0}};
    auto ora = oracle::triangulate(pts);
    auto r_bst = fortune::build(pts, nullptr, fortune::BeachLine::Mode::BalancedBST);
    auto r_lst = fortune::build(pts, nullptr, fortune::BeachLine::Mode::LinkedList);
    check(r_bst.status == fortune::BuildResult::Status::Ok, "bst Ok");
    check(r_lst.status == fortune::BuildResult::Status::Ok, "list Ok");
    const auto d_bst = dcel::to_triangulation::dual_edges(r_bst.diagram);
    const auto d_lst = dcel::to_triangulation::dual_edges(r_lst.diagram);
    check(oracle::checks::same_edge_set(d_bst, d_lst),
          "linkedListAndBstBeachLineProduceIdenticalOutput");
    check(oracle::checks::same_edge_set(d_bst, ora.tri.edge_set()),
          "diverging triple case matches oracle");
}

void test_differential_random_general_position() {
    std::mt19937_64 rng(202604ULL);
    std::uniform_real_distribution<double> dist(-1000.0, 1000.0);

    // Core Spec 04 R8 acceptance: differential match vs oracle across random inputs.
    // Run 1000 cases in-test for fast CI while covering sizes 4..80 thoroughly.
    const int trials = 1000;
    int mismatches = 0;
    for (int t = 0; t < trials; ++t) {
        const int n = 4 + (t % 77);
        std::vector<geo::Point2> pts;
        pts.reserve(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            pts.push_back({dist(rng), dist(rng)});
        }
        auto ora = oracle::triangulate(pts);
        if (ora.status != oracle::BuildResult::Status::Ok) {
            continue;
        }
        auto fort = fortune::build(pts);
        if (fort.status != fortune::BuildResult::Status::Ok) {
            ++mismatches;
            std::cerr << "Status mismatch at trial " << t << " (n=" << n << ")\n";
            break;
        }
        if (fort.circle_events_processed > static_cast<std::uint64_t>(2 * n - 5)) {
            check(false, "circle events exceed 2n-5");
            break;
        }
        const auto val = dcel::validate::check(fort.diagram);
        if (!val.ok) {
            ++mismatches;
            std::cerr << "DCEL invalid at trial " << t << ": " << val.first_violation << "\n";
            break;
        }
        // Assert opposite twin ray directions and consistent next-edge vertex links.
        for (const auto& he : fort.diagram.half_edges()) {
            if (!he.active) {
                continue;
            }
            if (he.next != -1 &&
                fort.diagram.target(he.twin == -1 ? -1 : fort.diagram.twin(he.twin)) !=
                    fort.diagram.origin(he.next)) {
                ++mismatches;
                std::cerr << "Broken next link at trial " << t << "\n";
                break;
            }
            if (he.is_ray) {
                const auto& tw = fort.diagram.half_edges()[static_cast<std::size_t>(he.twin)];
                if (he.ray_dir.x != -tw.ray_dir.x || he.ray_dir.y != -tw.ray_dir.y) {
                    ++mismatches;
                    std::cerr << "Twin ray_dir not opposite at trial " << t << "\n";
                    break;
                }
            }
        }
        if (mismatches > 0) {
            break;
        }
        const auto dual = dcel::to_triangulation::dual_edges(fort.diagram);
        if (!oracle::checks::same_edge_set(dual, ora.tri.edge_set())) {
            ++mismatches;
            std::cerr << "Edge mismatch at trial " << t << " (n=" << n << ", dual=" << dual.size()
                      << ", ora=" << ora.tri.edge_set().size() << ")\n";
            break;
        }
    }
    check(mismatches == 0, "fortuneMatchesOracle_randomGeneralPosition");

    // Wide, shallow distribution regression (tests relative circle-bottom calculation).
    std::uniform_real_distribution<double> xdist(-1000.0, 1000.0);
    std::uniform_real_distribution<double> ydist(-1e-5, 1e-5);
    int shallow_mismatches = 0;
    for (int t = 0; t < 100; ++t) {
        std::vector<geo::Point2> pts;
        pts.reserve(20);
        for (int i = 0; i < 20; ++i) {
            pts.push_back({xdist(rng), ydist(rng)});
        }
        auto ora = oracle::triangulate(pts);
        if (ora.status != oracle::BuildResult::Status::Ok) {
            continue;
        }
        auto fort = fortune::build(pts);
        if (fort.status != fortune::BuildResult::Status::Ok ||
            !oracle::checks::same_edge_set(dcel::to_triangulation::dual_edges(fort.diagram),
                                           ora.tri.edge_set())) {
            ++shallow_mismatches;
            break;
        }
    }
    check(shallow_mismatches == 0, "wideShallowDistributionMatchesOracle");
}

}  // namespace

int main() {
    test_event_queue_order();
    test_breakpoint_roots_and_equal_y();
    test_circle_vertex_and_snapshot_callback();
    test_diverging_triple_and_bst_vs_list();
    test_differential_random_general_position();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "fortune_core_test: all checks passed.\n";
    return 0;
}
