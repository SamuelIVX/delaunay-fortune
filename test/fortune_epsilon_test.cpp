/**
 * @file fortune_epsilon_test.cpp
 * @brief Regression tests for machine-epsilon degeneracy cases from the 2027-01-01 audit (F1).
 */
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "FAIL: " << msg << "\n";
        ++g_failures;
    }
}

bool check_matches_oracle(const std::vector<geo::Point2>& pts, fortune::BeachLine::Mode mode,
                          const std::string& label, bool validate_clipped = false) {
    const auto ores = oracle::triangulate(pts);
    if (ores.status != oracle::BuildResult::Status::Ok) {
        check(false, label + ": unexpected oracle non-Ok status");
        return false;
    }
    auto fres = fortune::build(pts, nullptr, mode);
    if (fres.status != fortune::BuildResult::Status::Ok) {
        check(false, label + ": fortune non-Ok status");
        return false;
    }
    const auto dual = dcel::to_triangulation::dual_edges(fres.diagram);
    const auto exp = ores.tri.edge_set();
    if (!oracle::checks::same_edge_set(dual, exp)) {
        check(false, label + ": edge_set mismatch (fortune=" + std::to_string(dual.size()) +
                         " oracle=" + std::to_string(exp.size()) + ")");
        return false;
    }
    if (validate_clipped) {
        fortune::clip::Box box{pts[0].x, pts[0].y, pts[0].x, pts[0].y};
        for (const auto& p : pts) {
            box.xmin = std::min(box.xmin, p.x);
            box.xmax = std::max(box.xmax, p.x);
            box.ymin = std::min(box.ymin, p.y);
            box.ymax = std::max(box.ymax, p.y);
        }
        const double pad = std::max({1.0, box.xmax - box.xmin, box.ymax - box.ymin});
        fortune::clip::clip_to_box(
            pts, fres.diagram, {box.xmin - pad, box.ymin - pad, box.xmax + pad, box.ymax + pad});
        const auto vr = dcel::validate::check(fres.diagram);
        if (!vr.ok) {
            check(false, label + ": clipped DCEL validate FAIL: " + vr.first_violation);
            return false;
        }
    }
    return true;
}

void test_audit_4pt_minimal() {
    const std::vector<geo::Point2> pts = {
        {0x1.4c795f86a0054p+0, 0x1.0000000000001p+0},
        {-0x1.fdb10855d895p-1, 0x1p+0},
        {-0x1.afb282ed09a4p+0, 0x1p+0},
        {-0x1.b6ad0f986ff42p+1, 0x1.0000000000001p+0},
    };
    check_matches_oracle(pts, fortune::BeachLine::Mode::BalancedBST, "audit_4pt BST");
    check_matches_oracle(pts, fortune::BeachLine::Mode::LinkedList, "audit_4pt LL");
}

void test_one_ulp_y_ties() {
    std::mt19937_64 rng(20270101ULL);
    std::uniform_real_distribution<double> xdist(-10.0, 10.0);
    std::uniform_int_distribution<int> ulp(0, 1);
    const double y0 = 1.0;
    const double y1 = std::nextafter(y0, 2.0);

    int passed = 0;
    int total = 0;
    for (int n : {10, 30, 100}) {
        for (int trial = 0; trial < 20; ++trial) {
            std::vector<geo::Point2> pts;
            pts.reserve(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i) {
                pts.push_back({xdist(rng), ulp(rng) == 0 ? y0 : y1});
            }
            ++total;
            if (check_matches_oracle(pts, fortune::BeachLine::Mode::BalancedBST,
                                     "1ulp_y_tie n=" + std::to_string(n) +
                                         " trial=" + std::to_string(trial),
                                     /*validate_clipped=*/true)) {
                ++passed;
            }
        }
    }
    std::cout << "1ulp_y_ties: " << passed << "/" << total << "\n";
}

void test_near_cocircular_eps() {
    std::mt19937_64 rng(20270102ULL);
    std::uniform_real_distribution<double> ang(0.0, 6.28318530717958647692);

    int passed = 0;
    int total = 0;
    for (double jit : {1e-14, 1e-15}) {
        std::uniform_real_distribution<double> jdist(-jit, jit);
        for (int n : {20, 100}) {
            for (int trial = 0; trial < 20; ++trial) {
                std::vector<geo::Point2> pts;
                pts.reserve(static_cast<std::size_t>(n));
                for (int i = 0; i < n; ++i) {
                    const double th = ang(rng);
                    pts.push_back(
                        {10.0 * std::cos(th) + jdist(rng), 10.0 * std::sin(th) + jdist(rng)});
                }
                ++total;
                if (check_matches_oracle(pts, fortune::BeachLine::Mode::BalancedBST,
                                         "near_cocircular jit=" + std::to_string(jit) + " n=" +
                                             std::to_string(n) + " trial=" + std::to_string(trial),
                                         /*validate_clipped=*/true)) {
                    ++passed;
                }
            }
        }
    }
    std::cout << "near_cocircular_eps: " << passed << "/" << total << "\n";
}

void test_near_horizontal_line() {
    std::mt19937_64 rng(20270103ULL);
    std::uniform_real_distribution<double> xdist(-10.0, 10.0);
    std::uniform_real_distribution<double> ydist(-1e-13, 1e-13);

    int passed = 0;
    int total = 0;
    for (int n : {40, 100}) {
        for (int trial = 0; trial < 20; ++trial) {
            std::vector<geo::Point2> pts;
            pts.reserve(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i) {
                pts.push_back({xdist(rng), 1.0 + ydist(rng)});
            }
            ++total;
            if (check_matches_oracle(pts, fortune::BeachLine::Mode::BalancedBST,
                                     "near_horiz n=" + std::to_string(n) +
                                         " trial=" + std::to_string(trial))) {
                ++passed;
            }
        }
    }
    std::cout << "near_horizontal_line: " << passed << "/" << total << "\n";
}

void test_1e15_shifted() {
    std::mt19937_64 rng(42ULL);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    int passed = 0;
    const int total = 20;
    for (int trial = 0; trial < total; ++trial) {
        std::vector<geo::Point2> pts;
        pts.reserve(30);
        for (int i = 0; i < 30; ++i) {
            pts.push_back({1e15 + u(rng), 1e15 + u(rng)});
        }
        if (check_matches_oracle(pts, fortune::BeachLine::Mode::BalancedBST,
                                 "1e15_shifted n=30 trial=" + std::to_string(trial))) {
            ++passed;
        }
    }
    std::cout << "1e15_shifted: " << passed << "/" << total << "\n";
}

}  // namespace

int main() {
    test_audit_4pt_minimal();
    test_one_ulp_y_ties();
    test_near_cocircular_eps();
    test_near_horizontal_line();
    test_1e15_shifted();
    if (g_failures != 0) {
        std::cerr << g_failures << " epsilon regression check(s) failed.\n";
        return EXIT_FAILURE;
    }
    std::cout << "fortune_epsilon_test: all checks passed.\n";
    return EXIT_SUCCESS;
}
