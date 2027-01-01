/**
 * @file evidence.hpp
 * @brief Shared types and entrypoints for Spec 08 evidence artifacts.
 */
#ifndef DELAUNAY_FORTUNE_TEST_EVIDENCE_EVIDENCE_HPP
#define DELAUNAY_FORTUNE_TEST_EVIDENCE_EVIDENCE_HPP

#include <cstddef>
#include <cstdint>
#include <functional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "geo/point.hpp"

namespace evidence {

struct Generator {
    std::string name;
    std::string config;  // Serialized generator parameters for reproducibility (R7).
    std::function<std::vector<geo::Point2>(std::mt19937_64&)> gen;
};

struct FuzzResult {
    std::uint64_t seed = 0;
    std::vector<std::pair<std::string, std::string>> generator_configs;
    std::uint64_t runs = 0;
    std::uint64_t overflows = 0;
    std::uint64_t mismatches = 0;
    std::vector<std::string> failure_paths;
};

struct MatrixRow {
    std::string category;
    bool passed = false;
    std::string note;
};

struct TimingRow {
    std::string algo;
    std::string dist;
    int n = 0;
    double median_s = 0.0;
    double p05_s = 0.0;
    double p95_s = 0.0;
    std::size_t peak_bytes = 0;
};

struct GrowthFit {
    std::string algo;
    std::string dist;
    double slope = 0.0;
    double cv = 0.0;
    std::string verdict;  // "consistent", "inconclusive", or "failed"
};

struct RobustCase {
    std::vector<geo::Point2> input;
    bool fast_wrong = false;
    bool robust_ok = false;
    std::string note;
};

std::vector<Generator> default_generators();
FuzzResult run_fuzz(const std::vector<Generator>& gens, std::uint64_t count, std::uint64_t seed,
                    const std::string& failure_dir = "reports/failures");
std::string persist_failure(const std::string& failure_dir, const std::string& generator_name,
                            std::uint64_t seed, std::uint64_t case_index,
                            const std::vector<geo::Point2>& sites, const std::string& reason);

std::vector<MatrixRow> run_degeneracy_matrix();
std::size_t query_peak_rss_bytes();
std::vector<TimingRow> run_timing_sweep(const std::vector<int>& ns, int trials);
std::vector<GrowthFit> fit_growth(const std::vector<TimingRow>& rows);
RobustCase demonstrate_robust_vs_fast();

std::string generate_report(const FuzzResult& fuzz, const std::vector<MatrixRow>& matrix,
                            const std::vector<TimingRow>& timings, const RobustCase& robust);

}  // namespace evidence

#endif  // DELAUNAY_FORTUNE_TEST_EVIDENCE_EVIDENCE_HPP
