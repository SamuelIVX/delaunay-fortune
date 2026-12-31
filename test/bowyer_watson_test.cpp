/**
 * @file bowyer_watson_test.cpp
 * @brief Unit tests for Spec 02 Bowyer-Watson oracle and checks (OC-2).
 */
#include "oracle/bowyer_watson.hpp"

#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <vector>

#include "geo/degeneracy.hpp"
#include "geo/predicates.hpp"
#include "oracle/checks.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* name) {
    if (!cond) {
        std::cerr << "FAIL: " << name << "\n";
        ++g_failures;
    }
}

// Verify convex-hull coverage independently (Spec 02 R1):
// (1) no duplicate directed edges, (2) boundary edges form one closed cycle,
// (3) every site lies on or left of every directed boundary edge.
bool covers_convex_hull(const oracle::Triangulation& tri) {
    if (tri.tris.empty()) {
        return false;
    }
    std::map<std::pair<int, int>, int> directed_count;
    for (const oracle::Tri& t : tri.tris) {
        if (++directed_count[{t.a, t.b}] > 1 || ++directed_count[{t.b, t.c}] > 1 ||
            ++directed_count[{t.c, t.a}] > 1) {
            return false;
        }
    }
    std::map<int, int> next_v;
    std::map<int, int> in_deg;
    for (const auto& entry : directed_count) {
        const int u = entry.first.first;
        const int v = entry.first.second;
        if (directed_count.find({v, u}) != directed_count.end()) {
            continue;
        }
        if (next_v.count(u) > 0) {
            return false;  // Boundary vertex with out-degree > 1.
        }
        next_v[u] = v;
        ++in_deg[v];
        for (const geo::Point2& p : tri.sites) {
            if (geo::orient2d(tri.sites[u], tri.sites[v], p) == geo::Sign::Negative) {
                return false;
            }
        }
    }
    if (next_v.empty()) {
        return false;
    }
    for (const auto& entry : next_v) {
        if (in_deg[entry.first] != 1) {
            return false;
        }
    }
    const int start = next_v.begin()->first;
    int cur = start;
    std::size_t steps = 0;
    do {
        cur = next_v[cur];
        ++steps;
    } while (cur != start && steps <= next_v.size());
    return cur == start && steps == next_v.size();
}

void test_status_and_edge_cases() {
    using oracle::BuildResult;

    auto r0 = oracle::triangulate({});
    check(r0.status == BuildResult::Status::TooFewPoints && r0.tri.tris.empty(), "empty too few");

    auto r1 = oracle::triangulate({{1, 1}, {1, 1}, {1, 1}, {1, 1}, {1, 1}});
    check(r1.status == BuildResult::Status::TooFewPoints && r1.duplicates_removed == 4 &&
              r1.tri.tris.empty(),
          "duplicates collapse to too few");

    auto r2 = oracle::triangulate({{0, 0}, {1, 0}});
    check(r2.status == BuildResult::Status::TooFewPoints, "two points too few");

    auto rcol = oracle::triangulate({{0, 0}, {1, 1}, {2, 2}, {3, 3}});
    check(rcol.status == BuildResult::Status::AllCollinear && rcol.tri.tris.empty(),
          "all collinear reported");

    auto rovf = oracle::triangulate({{0, 0}, {1e76, 0}, {0, 1}});
    check(rovf.status == BuildResult::Status::UnsupportedOverflow && rovf.tri.tris.empty(),
          "out-of-domain returns UnsupportedOverflow");
}

void test_near_collinear_hull_not_suppressed() {
    // Regression from PR #1 review: finite super-triangle could erase this real triangle.
    auto res = oracle::triangulate({{0.0, 0.0}, {1.0, 0.0}, {2.0, 1.0 / 128.0}});
    check(res.status == oracle::BuildResult::Status::Ok, "near-collinear Ok");
    check(res.tri.tris.size() == 1, "near-collinear preserves triangle");
    check(oracle::checks::delaunay_empty_circumcircles(res.tri), "near-collinear Delaunay");
    check(oracle::checks::euler_holds(res.tri), "near-collinear Euler");
    check(covers_convex_hull(res.tri), "near-collinear hull coverage");
}

void test_degeneracy_categories() {
    using geo::Point2;

    // Regular 4x4 grid.
    std::vector<Point2> grid;
    for (int y = 0; y < 4; ++y) {
        for (int x = 0; x < 4; ++x) {
            grid.push_back({static_cast<double>(x), static_cast<double>(y)});
        }
    }
    auto rg = oracle::triangulate(grid);
    check(rg.status == oracle::BuildResult::Status::Ok, "grid Ok");
    check(oracle::checks::delaunay_empty_circumcircles(rg.tri), "grid Delaunay");
    check(oracle::checks::euler_holds(rg.tri), "grid Euler");
    check(covers_convex_hull(rg.tri), "grid hull coverage");

    // Exact cocircular ring: 8 integer points on x^2 + y^2 = 25.
    std::vector<Point2> ring = {{5, 0},  {3, 4},   {0, 5},  {-3, 4},
                                {-5, 0}, {-3, -4}, {0, -5}, {3, -4}};
    auto rr1 = oracle::triangulate(ring);
    auto rr2 = oracle::triangulate(ring);
    check(rr1.status == oracle::BuildResult::Status::Ok, "ring Ok");
    check(oracle::checks::delaunay_empty_circumcircles(rr1.tri), "ring Delaunay");
    check(oracle::checks::euler_holds(rr1.tri), "ring Euler");
    check(covers_convex_hull(rr1.tri), "ring hull coverage");
    check(oracle::checks::same_triangulation(rr1.tri, rr2.tri), "ring deterministic");

    // Verify every interior edge of the exact cocircular ring satisfies canonical diagonal rule.
    std::map<std::pair<int, int>, int> ring_opp;
    for (const oracle::Tri& t : rr1.tri.tris) {
        ring_opp[{t.a, t.b}] = t.c;
        ring_opp[{t.b, t.c}] = t.a;
        ring_opp[{t.c, t.a}] = t.b;
    }
    for (const auto& entry : ring_opp) {
        const int b = entry.first.first;
        const int d = entry.first.second;
        if (b > d) {
            continue;
        }
        auto opp = ring_opp.find({d, b});
        if (opp == ring_opp.end()) {
            continue;
        }
        const int a = entry.second;
        const int c = opp->second;
        if (geo::incircle(rr1.tri.sites[a], rr1.tri.sites[b], rr1.tri.sites[c], rr1.tri.sites[d]) ==
            geo::Sign::Zero) {
            check(!geo::degeneracy::cocircular_diagonal_uses_ac(a, b, c, d, rr1.tri.sites),
                  "ring interior edge is canonical diagonal");
        }
    }

    // Unit square cocircular diagonal matches Spec 01 R13 directly.
    std::vector<Point2> sq = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    auto rsq = oracle::triangulate(sq);
    const bool expect_ac = geo::degeneracy::cocircular_diagonal_uses_ac(0, 1, 2, 3, sq);
    const auto edges = rsq.tri.edge_set();
    check(expect_ac ? edges.count({0, 2}) == 1 : edges.count({1, 3}) == 1,
          "square matches cocircular_diagonal_uses_ac");

    // Collinear run plus off-line point.
    std::vector<Point2> colrun = {{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {2, 2}};
    auto rcr = oracle::triangulate(colrun);
    check(rcr.status == oracle::BuildResult::Status::Ok, "collinear run Ok");
    check(oracle::checks::delaunay_empty_circumcircles(rcr.tri), "collinear run Delaunay");
    check(oracle::checks::euler_holds(rcr.tri), "collinear run Euler");
    check(covers_convex_hull(rcr.tri), "collinear run hull coverage");

    // Exact duplicates + signed zero duplicates mixed with valid sites.
    std::vector<Point2> dups = {{0, 0}, {-0.0, 0.0}, {1, 0}, {1, 0}, {0, 1}, {1, 1}};
    auto rd = oracle::triangulate(dups);
    check(rd.status == oracle::BuildResult::Status::Ok && rd.duplicates_removed == 2, "dups count");
    check(oracle::checks::delaunay_empty_circumcircles(rd.tri), "dups Delaunay");
    check(oracle::checks::euler_holds(rd.tri), "dups Euler");
    check(covers_convex_hull(rd.tri), "dups hull coverage");
}

void test_random_and_edge_set_equality() {
    std::mt19937_64 rng(202602ULL);
    std::uniform_real_distribution<double> dist(-100.0, 100.0);

    for (int trial = 0; trial < 20; ++trial) {
        const int n = 5 + trial * 3;
        std::vector<geo::Point2> pts;
        pts.reserve(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) {
            pts.push_back({dist(rng), dist(rng)});
        }
        auto res = oracle::triangulate(pts);
        check(res.status == oracle::BuildResult::Status::Ok, "random Ok");
        check(oracle::checks::delaunay_empty_circumcircles(res.tri), "random Delaunay");
        check(oracle::checks::euler_holds(res.tri), "random Euler");
        check(covers_convex_hull(res.tri), "random hull coverage");
    }

    // Confirm covers_convex_hull rejects an incomplete triangulation (missing bottom triangle).
    oracle::Triangulation incomplete;
    incomplete.sites = {{0, 0}, {2, 0}, {2, 2}, {0, 2}, {1, 1}};
    incomplete.tris = {{1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
    check(!covers_convex_hull(incomplete), "covers_convex_hull rejects missing triangle");

    // same_edge_set / same_triangulation checks.
    oracle::Triangulation a;
    a.sites = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    a.tris = {{0, 1, 2}, {0, 2, 3}};
    oracle::Triangulation b;
    b.sites = a.sites;
    b.tris = {{3, 0, 2}, {2, 0, 1}};
    check(oracle::checks::same_triangulation(a, b), "same_triangulation ignores order");
    oracle::Triangulation c = a;
    c.tris = {{0, 1, 3}, {1, 2, 3}};
    check(!oracle::checks::same_triangulation(a, c), "same_triangulation detects flipped diagonal");
}

}  // namespace

int main() {
    test_status_and_edge_cases();
    test_near_collinear_hull_not_suppressed();
    test_degeneracy_categories();
    test_random_and_edge_set_equality();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "bowyer_watson_test: all checks passed.\n";
    return 0;
}
