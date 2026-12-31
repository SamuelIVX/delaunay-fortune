/**
 * @file degenerate_inputs.hpp
 * @brief Reusable degenerate and adversarial input generators for Specs 05 and 08.
 */
#ifndef DELAUNAY_FORTUNE_TEST_GENERATORS_DEGENERATE_INPUTS_HPP
#define DELAUNAY_FORTUNE_TEST_GENERATORS_DEGENERATE_INPUTS_HPP

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "geo/point.hpp"

namespace test_gen {

struct NamedCase {
    std::string category;
    std::vector<geo::Point2> sites;
};

inline std::vector<geo::Point2> square_grid(int side = 4) {
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(side * side));
    for (int y = 0; y < side; ++y) {
        for (int x = 0; x < side; ++x) {
            pts.push_back({static_cast<double>(x), static_cast<double>(y)});
        }
    }
    return pts;
}

inline std::vector<geo::Point2> hex_grid(int rows = 4, int cols = 4) {
    std::vector<geo::Point2> pts;
    const double h = std::sqrt(3.0) * 0.5;
    for (int r = 0; r < rows; ++r) {
        const double x_off = (r % 2 != 0) ? 0.5 : 0.0;
        for (int c = 0; c < cols; ++c) {
            pts.push_back({static_cast<double>(c) + x_off, static_cast<double>(r) * h});
        }
    }
    return pts;
}

inline std::vector<geo::Point2> exact_cocircular_ring() {
    // 8 exact integer points on x^2 + y^2 = 25.
    return {{5, 0}, {3, 4}, {0, 5}, {-3, 4}, {-5, 0}, {-3, -4}, {0, -5}, {3, -4}};
}

inline std::vector<geo::Point2> concentric_cocircular_rings() {
    std::vector<geo::Point2> pts = exact_cocircular_ring();
    // Second exact integer ring on x^2 + y^2 = 100.
    pts.push_back({10, 0});
    pts.push_back({6, 8});
    pts.push_back({0, 10});
    pts.push_back({-6, 8});
    pts.push_back({-10, 0});
    pts.push_back({-6, -8});
    pts.push_back({0, -10});
    pts.push_back({6, -8});
    return pts;
}

inline std::vector<geo::Point2> collinear_run() {
    return {{0, 0}, {1, 0}, {2, 0}, {3, 0}, {4, 0}, {2, 2}};
}

inline std::vector<geo::Point2> all_collinear() {
    return {{0, 0}, {1, 1}, {2, 2}, {3, 3}, {4, 4}};
}

inline std::vector<geo::Point2> exact_duplicates() {
    return {{0, 0}, {-0.0, 0.0}, {2, 0}, {2, 0}, {1, 2}, {0, 2}, {1, 2}};
}

inline std::vector<geo::Point2> near_duplicates() {
    const double eps = 1e-8;
    return {{0, 0}, {eps, 0}, {4, 0}, {4, eps}, {2, 3}, {2 + eps, 3}};
}

inline std::vector<geo::Point2> two_topmost_y_ties() {
    return {{-2, 5}, {2, 5}, {-1, 2}, {1, 1}, {0, -2}};
}

inline std::vector<geo::Point2> three_topmost_y_ties() {
    return {{-3, 5}, {0, 5}, {3, 5}, {-1, 1}, {2, 0}, {0, -3}};
}

inline std::vector<NamedCase> full_degeneracy_matrix() {
    return {
        {"square_grid", square_grid(4)},
        {"hex_grid", hex_grid(4, 4)},
        {"single_cocircular_ring", exact_cocircular_ring()},
        {"concentric_cocircular_rings", concentric_cocircular_rings()},
        {"collinear_run", collinear_run()},
        {"all_collinear", all_collinear()},
        {"exact_duplicates", exact_duplicates()},
        {"near_duplicates", near_duplicates()},
        {"two_topmost_y_ties", two_topmost_y_ties()},
        {"three_topmost_y_ties", three_topmost_y_ties()},
    };
}

// Adversarial fuzz generators for Specs 05 and 08.
inline std::vector<geo::Point2> gen_uniform(std::mt19937_64& rng, int n) {
    std::uniform_real_distribution<double> dist(-1000.0, 1000.0);
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        pts.push_back({dist(rng), dist(rng)});
    }
    return pts;
}

inline std::vector<geo::Point2> gen_grid_snapped(std::mt19937_64& rng, int n) {
    std::uniform_int_distribution<int> idist(-8, 8);
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        pts.push_back({static_cast<double>(idist(rng)), static_cast<double>(idist(rng))});
    }
    return pts;
}

inline std::vector<geo::Point2> gen_cocircular_perturbed(std::mt19937_64& rng, int n) {
    std::uniform_real_distribution<double> ang(0.0, 6.28318530717958647692);
    std::uniform_real_distribution<double> jit(-1e-9, 1e-9);
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double th = ang(rng);
        pts.push_back({10.0 * std::cos(th) + jit(rng), 10.0 * std::sin(th) + jit(rng)});
    }
    return pts;
}

inline std::vector<geo::Point2> gen_collinear_perturbed(std::mt19937_64& rng, int n) {
    std::uniform_real_distribution<double> xdist(-100.0, 100.0);
    std::uniform_real_distribution<double> jit(-1e-9, 1e-9);
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double x = xdist(rng);
        pts.push_back({x, 0.5 * x + jit(rng)});
    }
    return pts;
}

}  // namespace test_gen

#endif  // DELAUNAY_FORTUNE_TEST_GENERATORS_DEGENERATE_INPUTS_HPP
