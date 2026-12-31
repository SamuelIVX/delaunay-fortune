/**
 * @file degeneracy_test.cpp
 * @brief Unit tests for shared dedup, SoS total order, and cocircular diagonal selector (R11-R13).
 */
#include "geo/degeneracy.hpp"

#include <cmath>
#include <iostream>
#include <vector>

namespace {

int g_failures = 0;

void check(bool cond, const char* name) {
    if (!cond) {
        std::cerr << "FAIL: " << name << "\n";
        ++g_failures;
    }
}

void test_dedup() {
    using geo::Point2;

    int removed = -1;
    auto empty = geo::degeneracy::dedup({}, removed);
    check(empty.empty() && removed == 0, "dedup empty");

    // Singleton with -0.0 must normalize to +0.0.
    auto single = geo::degeneracy::dedup({{-0.0, -0.0}}, removed);
    check(single.size() == 1 && removed == 0 && !std::signbit(single[0].x) &&
              !std::signbit(single[0].y),
          "dedup singleton normalizes signed zero");

    // Mixed duplicates including -0.0 == +0.0, preserving first-occurrence order.
    std::vector<Point2> input = {{1.0, 2.0}, {-0.0, 3.0}, {1.0, 2.0}, {0.0, 3.0}, {4.0, 5.0}};
    auto out = geo::degeneracy::dedup(input, removed);
    check(removed == 2 && out.size() == 3, "dedup removes exact and signed-zero duplicates");
    check(out[0] == Point2{1.0, 2.0} && out[1] == Point2{0.0, 3.0} && out[2] == Point2{4.0, 5.0},
          "dedup preserves first-occurrence order");
    check(!std::signbit(out[1].x), "dedup normalizes -0.0 in non-singleton");
}

void test_sos_compare() {
    using geo::Point2;

    std::vector<Point2> sites = {{2.0, 0.0}, {0.0, 5.0}, {-0.0, 5.0}, {0.0, 1.0}};
    // Reflexivity.
    for (int i = 0; i < static_cast<int>(sites.size()); ++i) {
        check(geo::degeneracy::sos_compare(i, i, sites) == 0, "sos reflexive");
    }
    // Antisymmetry.
    for (int i = 0; i < static_cast<int>(sites.size()); ++i) {
        for (int j = 0; j < static_cast<int>(sites.size()); ++j) {
            check(geo::degeneracy::sos_compare(i, j, sites) ==
                      -geo::degeneracy::sos_compare(j, i, sites),
                  "sos antisymmetric");
        }
    }
    // Exact order: (0,1) < (0,5) idx 1 < (-0.0,5) idx 2 < (2,0).
    check(geo::degeneracy::sos_compare(3, 1, sites) < 0, "sos y tie-break");
    check(geo::degeneracy::sos_compare(1, 2, sites) < 0, "sos index tie-break on signed zero");
    check(geo::degeneracy::sos_compare(2, 0, sites) < 0, "sos x order");
}

void test_cocircular_diagonal_uses_ac() {
    using geo::Point2;

    // Unit square CCW: a=(0,0), b=(1,0), c=(1,1), d=(0,1).
    // Minimum sos_compare rank is vertex 0 -> diagonal (a, c).
    std::vector<Point2> s1 = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    check(geo::degeneracy::cocircular_diagonal_uses_ac(0, 1, 2, 3, s1),
          "cocircular picks diagonal incident to min rank (a,c)");
    // Rotated indexing: (b,c,d,a) has min rank at 0 (4th arg) -> diagonal (b, d) i.e. false.
    check(!geo::degeneracy::cocircular_diagonal_uses_ac(1, 2, 3, 0, s1),
          "cocircular rotated picks same geometric diagonal");
}

}  // namespace

int main() {
    test_dedup();
    test_sos_compare();
    test_cocircular_diagonal_uses_ac();

    if (g_failures > 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return 1;
    }
    std::cout << "degeneracy_test: all checks passed.\n";
    return 0;
}
