/**
 * @file differential_test.cpp
 * @brief Reusable Fortune-vs-oracle differential harness (Spec 05, reused by Spec 08).
 */
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace {

bool statuses_match(oracle::BuildResult::Status os, fortune::BuildResult::Status fs) {
    using OS = oracle::BuildResult::Status;
    using FS = fortune::BuildResult::Status;
    return (os == OS::Ok && fs == FS::Ok) || (os == OS::TooFewPoints && fs == FS::TooFewPoints) ||
           (os == OS::AllCollinear && fs == FS::AllCollinear) ||
           (os == OS::UnsupportedOverflow && fs == FS::UnsupportedOverflow);
}

bool compare_once(const std::vector<geo::Point2>& pts, std::string& diag) {
    const auto ora = oracle::triangulate(pts);
    const auto fort = fortune::build(pts);
    if (!statuses_match(ora.status, fort.status)) {
        diag = "status mismatch";
        return false;
    }
    if (ora.duplicates_removed != fort.duplicates_removed) {
        diag = "duplicates_removed mismatch: oracle=" + std::to_string(ora.duplicates_removed) +
               " fortune=" + std::to_string(fort.duplicates_removed);
        return false;
    }
    if (ora.status == oracle::BuildResult::Status::Ok) {
        const auto dual = dcel::to_triangulation::dual_edges(fort.diagram);
        const auto exp = ora.tri.edge_set();
        if (!oracle::checks::same_edge_set(dual, exp)) {
            diag = "edge_set mismatch: dual=" + std::to_string(dual.size()) +
                   " oracle=" + std::to_string(exp.size());
            return false;
        }
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    std::uint64_t count = 2000;
    if (argc >= 2) {
        count = std::stoull(argv[1]);
    }
    if (count == 0) {
        std::cerr << "FAIL: count must be >= 1\n";
        return 1;
    }

    // 1. Run full degeneracy matrix.
    for (const auto& row : test_gen::full_degeneracy_matrix()) {
        std::string diag;
        if (!compare_once(row.sites, diag)) {
            std::cerr << "FAIL matrix [" << row.category << "]: " << diag << "\n";
            return 1;
        }
    }

    // 2. Run mixed random + adversarial fuzz.
    std::mt19937_64 rng(202605ULL);
    std::uint64_t mismatches = 0;
    for (std::uint64_t i = 0; i < count; ++i) {
        const int n = 4 + static_cast<int>(i % 25);
        std::vector<geo::Point2> pts;
        switch (i % 4) {
            case 0:
                pts = test_gen::gen_uniform(rng, n);
                break;
            case 1:
                pts = test_gen::gen_grid_snapped(rng, n);
                break;
            case 2:
                pts = test_gen::gen_cocircular_perturbed(rng, n);
                break;
            default:
                pts = test_gen::gen_collinear_perturbed(rng, n);
                break;
        }
        std::string diag;
        if (!compare_once(pts, diag)) {
            std::cerr << "MISMATCH at i=" << i << " (mode=" << (i % 4) << ", n=" << n
                      << "): " << diag << "\n";
            ++mismatches;
            break;
        }
    }
    if (mismatches > 0) {
        return 1;
    }
    std::cout << "differential_test: matrix + " << count << " mixed runs, 0 mismatches.\n";
    return 0;
}
