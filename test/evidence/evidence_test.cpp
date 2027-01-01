/**
 * @file evidence_test.cpp
 * @brief Unit tests covering Spec 08 evidence harness requirements (R1-R10).
 */
#include "evidence/evidence.hpp"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "geo/predicates.hpp"

namespace {

int g_failures = 0;

void check(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL: " << msg << "\n";
        ++g_failures;
    }
}

void test_fuzz_and_reproducibility() {
    const auto gens = evidence::default_generators();
    check(gens.size() == 5, "five default fuzz generators");

    const auto r1 = evidence::run_fuzz(gens, 200, 12345ULL);
    const auto r2 = evidence::run_fuzz(gens, 200, 12345ULL);
    check(r1.runs == 200 && r1.mismatches == 0, "fuzz 200 ok with zero mismatches");
    check(r1.runs == r2.runs && r1.overflows == r2.overflows && r1.mismatches == r2.mismatches,
          "fuzz reproducible from seed");
}

void test_failure_persistence() {
    const std::string dir = "reports/failures_test_tmp";
    std::filesystem::remove_all(dir);
    const std::string path =
        evidence::persist_failure(dir, "injected_bad", 99ULL, 1ULL, {{0, 0}, {1, 0}}, "test");
    check(std::filesystem::exists(path), "failure artifact created on disk");
    std::filesystem::remove_all(dir);
}

void test_degeneracy_matrix() {
    const auto rows = evidence::run_degeneracy_matrix();
    check(rows.size() == 10, "degeneracy matrix has 10 categories");
    for (const auto& r : rows) {
        check(r.passed, r.category.c_str());
    }
}

void test_timing_and_rss() {
    const auto rss = evidence::query_peak_rss_bytes();
    check(rss > 0, "peak RSS bytes positive");

    const auto timings = evidence::run_timing_sweep({10, 100}, 2);
    check(!timings.empty(), "timing sweep returns rows");
}

void test_robust_vs_fast_restores_mode() {
    geo::set_fast_only(false);
    const auto rc = evidence::demonstrate_robust_vs_fast();
    check(!geo::fast_only(), "geo::fast_only() restored to false after demonstrate");
    check(rc.fast_wrong && rc.robust_ok, "fast-only fails where robust matches oracle");
}

void test_report_sections() {
    const auto fuzz = evidence::run_fuzz(evidence::default_generators(), 25, 7ULL);
    const auto matrix = evidence::run_degeneracy_matrix();
    const auto timings = evidence::run_timing_sweep({10, 100}, 1);
    const auto robust = evidence::demonstrate_robust_vs_fast();
    const std::string md = evidence::generate_report(fuzz, matrix, timings, robust);

    check(md.find("## 1. Differential Fuzzing Campaign") != std::string::npos, "section 1 present");
    check(md.find("## 2. Degeneracy Survival Matrix") != std::string::npos, "section 2 present");
    check(md.find("## 3. Performance & Peak RSS Scaling") != std::string::npos,
          "section 3 present");
    check(md.find("## 4. Robust vs Fast-Only Demonstration") != std::string::npos,
          "section 4 present");
    check(md.find("## 5. Practice Caveat") != std::string::npos, "section 5 present");
}

}  // namespace

int main() {
    test_fuzz_and_reproducibility();
    test_failure_persistence();
    test_degeneracy_matrix();
    test_timing_and_rss();
    test_robust_vs_fast_restores_mode();
    test_report_sections();
    if (g_failures != 0) {
        std::cerr << g_failures << " test(s) failed.\n";
        return EXIT_FAILURE;
    }
    std::cout << "evidence_test: all checks passed.\n";
    return 0;
}
