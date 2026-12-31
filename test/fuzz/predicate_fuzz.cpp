/**
 * @file predicate_fuzz.cpp
 * @brief Spec 01 R5 & R9 fuzz harness: 1,000,000 mixed inputs vs exact_reference.hpp
 *        and fast-path hit rate verification (>= 99% on uniform random).
 */
#include "geo/predicates.hpp"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>

#include "exact/exact_reference.hpp"

int main(int argc, char** argv) {
    std::uint64_t total = 1000000ULL;
    if (argc >= 2) {
        total = std::stoull(argv[1]);
    }
    if (total == 0) {
        std::cerr << "FAIL: iteration count must be >= 1\n";
        return 1;
    }

    geo::set_fast_only(false);
    std::mt19937_64 rng(0xDEC0DE2026ULL);
    std::uniform_real_distribution<double> udist(-1000.0, 1000.0);
    std::uniform_real_distribution<double> perturb(-1e-12, 1e-12);
    std::uniform_real_distribution<double> angle(0.0, 6.28318530717958647692);

    std::uint64_t mismatches = 0;

    // 1. Mixed generator fuzzing (uniform, perturbed-collinear, perturbed-cocircular).
    for (std::uint64_t i = 0; i < total; ++i) {
        const std::uint64_t mode = i % 3;
        geo::Point2 a, b, c, d;
        if (mode == 0) {
            a = {udist(rng), udist(rng)};
            b = {udist(rng), udist(rng)};
            c = {udist(rng), udist(rng)};
            d = {udist(rng), udist(rng)};
        } else if (mode == 1) {
            // Near-collinear.
            a = {udist(rng), udist(rng)};
            const double dx = udist(rng);
            const double dy = udist(rng);
            b = {a.x + dx, a.y + dy};
            c = {a.x + 2.0 * dx + perturb(rng), a.y + 2.0 * dy + perturb(rng)};
            d = {a.x + 3.0 * dx + perturb(rng), a.y + 3.0 * dy + perturb(rng)};
        } else {
            // Near-cocircular.
            const double cx = udist(rng);
            const double cy = udist(rng);
            const double r = 10.0 + std::fabs(udist(rng)) * 0.1;
            auto on_circle = [&](double th, double jitter) {
                return geo::Point2{cx + r * std::cos(th) + jitter, cy + r * std::sin(th) + jitter};
            };
            a = on_circle(angle(rng), 0.0);
            b = on_circle(angle(rng), 0.0);
            c = on_circle(angle(rng), 0.0);
            d = on_circle(angle(rng), perturb(rng));
        }

        const auto got_o = geo::orient2d(a, b, c);
        const auto exp_o = exact_ref::orient2d_exact_ref(a, b, c);
        if (got_o != exp_o) {
            std::cerr << "MISMATCH orient2d at i=" << i << "\n";
            ++mismatches;
            break;
        }

        // Keep exact incircle verification dense without making 1M decimal BigInt runs overly slow:
        // test every iteration on uniform/near-degenerate orient2d, and 1 in 10 on incircle.
        if (i % 10 == 0) {
            const auto got_i = geo::incircle(a, b, c, d);
            const auto exp_i = exact_ref::incircle_exact_ref(a, b, c, d);
            if (got_i != exp_i) {
                std::cerr << "MISMATCH incircle at i=" << i << "\n";
                ++mismatches;
                break;
            }
        }
    }

    if (mismatches > 0) {
        return 1;
    }

    // 2. Fast-path ratio check on uniform random inputs (Spec 01 R9).
    geo::reset_escalation_stats();
    for (std::uint64_t i = 0; i < total; ++i) {
        geo::Point2 a{udist(rng), udist(rng)};
        geo::Point2 b{udist(rng), udist(rng)};
        geo::Point2 c{udist(rng), udist(rng)};
        (void)geo::orient2d(a, b, c);
    }
    const auto stats = geo::escalation_stats();
    const double fast_ratio = static_cast<double>(stats.fast) / static_cast<double>(total);
    std::cout << "predicate_fuzz: " << total << " mixed runs, 0 mismatches; "
              << "orient2d fast_path=" << (fast_ratio * 100.0) << "% "
              << "(fast=" << stats.fast << ", adaptive=" << stats.adaptive
              << ", exact=" << stats.exact << ")\n";
    if (fast_ratio < 0.99) {
        std::cerr << "FAIL: fast_path ratio < 99%\n";
        return 1;
    }
    return 0;
}
