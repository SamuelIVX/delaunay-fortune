/**
 * @file fortune_degeneracy_test.cpp
 * @brief Unit and matrix tests for Spec 05 degeneracy handling & lazy invalidation.
 */
#include <iostream>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/beachline.hpp"
#include "fortune/event_queue.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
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

void test_lazy_invalidation_and_tie_order() {
    // R1/R2: bumping generation on removal invalidates stale events.
    std::vector<geo::Point2> pts = {{0, 5}, {2, 3}, {4, 5}};
    fortune::BeachLine bl(pts);
    const fortune::ArcId a0 = bl.insert_initial(0);
    const auto old_gen = bl.arc(a0).generation;
    bl.remove(a0);
    check(!bl.is_alive(a0), "removed arc not alive");
    check(bl.arc(a0).generation != old_gen, "removal bumps generation");

    // R7: equal (y, x) events have deterministic total order (Site before Circle, then id).
    fortune::EventQueue q;
    fortune::Event c1;
    c1.kind = fortune::Event::Kind::Circle;
    c1.point = {1.0, 2.0};
    c1.site_index = 10;
    fortune::Event c2;
    c2.kind = fortune::Event::Kind::Circle;
    c2.point = {1.0, 2.0};
    c2.site_index = 20;
    fortune::Event s1;
    s1.kind = fortune::Event::Kind::Site;
    s1.point = {1.0, 2.0};
    s1.site_index = 30;
    q.push(c1);
    q.push(c2);
    q.push(s1);
    check(q.pop().site_index == 30, "Site pops before Circle on tie");
    check(q.pop().site_index == 10, "earlier Circle id pops first on tie");
    check(q.pop().site_index == 20, "later Circle id pops second on tie");
}

void test_status_and_metadata() {
    // R4: all-collinear returns AllCollinear matching oracle.
    auto ora_col = oracle::triangulate(test_gen::all_collinear());
    auto fort_col = fortune::build(test_gen::all_collinear());
    check(ora_col.status == oracle::BuildResult::Status::AllCollinear &&
              fort_col.status == fortune::BuildResult::Status::AllCollinear,
          "allCollinearMatchesOracle");

    // R5: duplicates_removed matches oracle.
    auto ora_dup = oracle::triangulate(test_gen::exact_duplicates());
    auto fort_dup = fortune::build(test_gen::exact_duplicates());
    check(ora_dup.duplicates_removed == fort_dup.duplicates_removed &&
              fort_dup.duplicates_removed == 3,
          "duplicateSitesDedupedMatchingOracleCount");

    // R8: single site returns TooFewPoints cleanly without neighbor lookup.
    auto fort_one = fortune::build({{1.0, 2.0}});
    check(fort_one.status == fortune::BuildResult::Status::TooFewPoints,
          "firstSiteEventInitializesSingleArc");
}

void test_degeneracy_matrix() {
    for (const auto& row : test_gen::full_degeneracy_matrix()) {
        const auto ora = oracle::triangulate(row.sites);
        const auto fort = fortune::build(row.sites);
        if (ora.status == oracle::BuildResult::Status::AllCollinear) {
            check(fort.status == fortune::BuildResult::Status::AllCollinear, row.category.c_str());
            continue;
        }
        const bool ok = fort.status == fortune::BuildResult::Status::Ok &&
                        ora.duplicates_removed == fort.duplicates_removed &&
                        oracle::checks::same_edge_set(
                            dcel::to_triangulation::dual_edges(fort.diagram), ora.tri.edge_set());
        if (!ok) {
            std::cerr << "FAIL matrix category: " << row.category << "\n";
            ++g_failures;
        }
    }

    // Verify welded cocircular junctions keep finite face boundaries traversable (F3).
    auto sq_res = fortune::build(test_gen::square_grid(4));
    check(dcel::validate::check(sq_res.diagram).ok, "square_grid(4) DCEL validates after weld");
    auto ring_res = fortune::build(test_gen::exact_cocircular_ring());
    check(dcel::validate::check(ring_res.diagram).ok,
          "exact_cocircular_ring DCEL validates after weld");
}

}  // namespace

int main() {
    test_lazy_invalidation_and_tie_order();
    test_status_and_metadata();
    test_degeneracy_matrix();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "fortune_degeneracy_test: all checks passed.\n";
    return 0;
}
