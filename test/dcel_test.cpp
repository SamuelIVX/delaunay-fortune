/**
 * @file dcel_test.cpp
 * @brief Unit tests for Spec 03 index-based DCEL, validator, and dual_edges (OC-3).
 */
#include "dcel/dcel.hpp"

#include <iostream>
#include <set>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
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

void test_empty_dcel() {
    dcel::Dcel d;
    auto rep = dcel::validate::check(d);
    check(rep.ok && rep.v == 0 && rep.e == 0 && rep.f == 0, "empty DCEL validates");
    check(dcel::to_triangulation::dual_edges(d).empty(), "empty dual_edges empty");
}

void test_hand_built_triangle_face_and_euler() {
    dcel::Dcel d;
    const auto v0 = d.add_vertex({0.0, 0.0});
    const auto v1 = d.add_vertex({2.0, 0.0});
    const auto v2 = d.add_vertex({1.0, 2.0});
    const auto f0 = d.add_face(0);

    // Bounded triangle face with outer face = -1.
    const auto e0 = d.make_edge(v0, v1, f0, -1);
    const auto e1 = d.make_edge(v1, v2, f0, -1);
    const auto e2 = d.make_edge(v2, v0, f0, -1);
    d.link_next(e0, e1);
    d.link_next(e1, e2);
    d.link_next(e2, e0);

    // R1: twin-of-twin identity.
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(d.half_edges().size()); ++h) {
        check(d.twin(d.twin(h)) == h, "twinOfTwinIsSelf_forEveryHalfEdge");
        check(d.origin(d.twin(h)) == d.target(h), "originTargetConsistentAcrossTwins");
    }

    // R2: face cycle closes and shares incident_face.
    std::set<dcel::HalfEdgeId> seen;
    for (dcel::HalfEdgeId h : d.face_cycle(f0)) {
        seen.insert(h);
        check(d.half_edges()[h].incident_face == f0, "face cycle shares incident_face");
    }
    check(seen.size() == 3, "bounded face cycle has 3 edges");

    // R4: outgoing enumerates each edge once.
    std::set<dcel::HalfEdgeId> out_v0;
    for (dcel::HalfEdgeId h : d.outgoing(v0)) {
        check(d.origin(h) == v0, "outgoing has matching origin");
        out_v0.insert(h);
    }
    check(out_v0.size() == 2, "outgoing vertex ring has 2 edges");

    // R6: validator and Euler (V=3, E=3, F=1 bounded + 1 outer = 2 -> 3-3+2=2).
    auto rep = dcel::validate::check(d);
    check(rep.ok && rep.v == 3 && rep.e == 3 && rep.f == 1, "hand-built triangle validates");

    // R7: edges with only one defined face are skipped by dual_edges.
    check(dcel::to_triangulation::dual_edges(d).empty(), "outer box edges skipped in dual_edges");

    // R10: value copy preserves topology without dangling references.
    dcel::Dcel copy = d;
    auto copy_rep = dcel::validate::check(copy);
    check(copy_rep.ok && copy_rep.v == 3 && copy_rep.e == 3 && copy_rep.f == 1,
          "copied DCEL validates");
}

void test_ray_duality_and_oracle_cross_check() {
    // 4 points in general position: 3 outer points + 1 interior point (site 3).
    // Oracle produces 6 Delaunay edges: 3 hull edges (0-1, 1-2, 2-0) + 3 spokes (0-3, 1-3, 2-3).
    std::vector<geo::Point2> sites = {{0.0, 0.0}, {4.0, 0.0}, {2.0, 4.0}, {2.0, 1.0}};
    auto ora = oracle::triangulate(sites);
    check(ora.status == oracle::BuildResult::Status::Ok, "oracle Ok");

    // Construct matching Voronoi DCEL: 3 bounded edges separating site 3 from 0,1,2,
    // plus 3 unbounded ray edges separating (0,1), (1,2), (2,0).
    dcel::Dcel d;
    const auto v0 = d.add_vertex({1.0, 0.5});
    const auto v1 = d.add_vertex({3.0, 0.5});
    const auto v2 = d.add_vertex({2.0, 2.5});

    const auto f0 = d.add_face(0);
    const auto f1 = d.add_face(1);
    const auto f2 = d.add_face(2);
    const auto f3 = d.add_face(3);

    // Bounded triangle around site 3.
    const auto b0 = d.make_edge(v0, v1, f3, f0);
    const auto b1 = d.make_edge(v1, v2, f3, f1);
    const auto b2 = d.make_edge(v2, v0, f3, f2);
    d.link_next(b0, b1);
    d.link_next(b1, b2);
    d.link_next(b2, b0);

    // Unbounded ray edges (hull duals) with stored outward ray_dir.
    const auto r01 = d.make_ray(v0, {0.0, -1.0}, f0, f1);
    const auto r12 = d.make_ray(v1, {1.0, 1.0}, f1, f2);
    const auto r20 = d.make_ray(v2, {-1.0, 1.0}, f2, f0);

    // Link each unbounded cell's bounded segment into its outgoing ray so validate::check
    // sees the face touches a ray cleanly.
    d.link_next(d.twin(b0), r01);
    d.link_next(d.twin(b1), r12);
    d.link_next(d.twin(b2), r20);

    check(d.half_edges()[r01].is_ray && d.target(r01) == -1, "ray has null target");
    check(d.half_edges()[r12].is_ray && d.half_edges()[r12].ray_dir.x == 1.0, "ray stores ray_dir");
    check(d.half_edges()[r20].is_ray, "third ray marked");

    // R5/R6: validator accepts ray edges without breaking bounded-face checks.
    auto rep = dcel::validate::check(d);
    check(rep.ok, "ray DCEL validates");

    // R7/R9: dual_edges includes both bounded edges and rays -> exact match with oracle.
    const auto dual = dcel::to_triangulation::dual_edges(d);
    check(oracle::checks::same_edge_set(dual, ora.tri.edge_set()),
          "dualIncludesAllConvexHullEdges_andMatchesOracle");
}

void test_tombstone_removal_and_mutations() {
    dcel::Dcel d;
    const auto v0 = d.add_vertex({0.0, 0.0});
    const auto v1 = d.add_vertex({1.0, 0.0});
    const auto v2 = d.add_vertex({2.0, 0.0});
    const auto f0 = d.add_face(0);
    const auto f1 = d.add_face(1);

    const auto h = d.make_edge(v0, v1, f0, f1);
    d.set_target(h, v2);
    check(d.target(h) == v2 && d.origin(d.twin(h)) == v2, "set_target updates twin origin");
    d.set_origin(h, v1);
    check(d.origin(h) == v1, "set_origin updates origin");
    d.set_ray_dir(h, {0.5, 0.5});
    check(d.half_edges()[h].ray_dir.x == 0.5, "set_ray_dir updates direction");

    d.remove_edge(h);
    check(!d.is_active(h) && !d.is_active(d.twin(h)), "remove_edge tombstones both twins");
    check(dcel::to_triangulation::dual_edges(d).empty(), "removed edge skipped by dual_edges");
}

void test_validator_catches_open_cycle() {
    dcel::Dcel d;
    const auto v0 = d.add_vertex({0.0, 0.0});
    const auto v1 = d.add_vertex({1.0, 0.0});
    const auto f0 = d.add_face(0);
    const auto h = d.make_edge(v0, v1, f0, -1);
    (void)h;
    auto rep = dcel::validate::check(d);
    check(!rep.ok && !rep.first_violation.empty(), "validator reports open bounded cycle");
}

}  // namespace

int main() {
    test_empty_dcel();
    test_hand_built_triangle_face_and_euler();
    test_ray_duality_and_oracle_cross_check();
    test_tombstone_removal_and_mutations();
    test_validator_catches_open_cycle();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "dcel_test: all checks passed.\n";
    return 0;
}
