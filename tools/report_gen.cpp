/**
 * @file report_gen.cpp
 * @brief Markdown evidence report generator and CLI runner (Spec 08 R7/R9).
 */
#include "evidence/evidence.hpp"

#include <cerrno>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifndef EVIDENCE_REPORT_GEN_CLI_ONLY
namespace evidence {

std::string generate_report(const FuzzResult& fuzz, const std::vector<MatrixRow>& matrix,
                            const std::vector<TimingRow>& timings, const RobustCase& robust) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(6);

    out << "# Delaunay–Fortune Evidence Report\n\n";
    out << "## 1. Differential Fuzzing Campaign\n\n";
    out << "- Seed: `" << fuzz.seed << "`\n";
    out << "- Compared runs (`Status::Ok`): `" << fuzz.runs << "`\n";
    out << "- Overflows (counted separately): `" << fuzz.overflows << "`\n";
    out << "- Mismatches: `" << fuzz.mismatches << "`\n\n";
    out << "| Generator | Config |\n|---|---|\n";
    for (const auto& [name, cfg] : fuzz.generator_configs) {
        out << "| " << name << " | " << cfg << " |\n";
    }
    if (!fuzz.failure_paths.empty()) {
        out << "\n### Persisted Failures\n";
        for (const auto& p : fuzz.failure_paths) {
            out << "- `" << p << "`\n";
        }
    }

    out << "\n## 2. Degeneracy Survival Matrix\n\n";
    out << "| Category | Passed | Note |\n|---|---|---|\n";
    for (const auto& r : matrix) {
        out << "| " << r.category << " | " << (r.passed ? "PASS" : "FAIL") << " | " << r.note
            << " |\n";
    }

    out << "\n## 3. Performance & Peak RSS Scaling\n\n";
    out << "| Algo | Dist | n | median (s) | p05 (s) | p95 (s) | peak RSS (bytes) |\n"
        << "|---|---|---:|---:|---:|---:|---:|\n";
    for (const auto& t : timings) {
        out << "| " << t.algo << " | " << t.dist << " | " << t.n << " | " << t.median_s << " | "
            << t.p05_s << " | " << t.p95_s << " | " << t.peak_bytes << " |\n";
    }

    const auto fits = fit_growth(timings);
    if (!fits.empty()) {
        out << "\n### Log-Log OLS Growth Fit (`n >= 1000`)\n\n";
        out << "| Algo | Dist | Slope | CV (`t/(n log2 n)`) | Verdict |\n"
            << "|---|---|---:|---:|---|\n";
        for (const auto& f : fits) {
            out << "| " << f.algo << " | " << f.dist << " | " << f.slope << " | " << f.cv << " | "
                << f.verdict << " |\n";
        }
    }

    out << "\n## 4. Robust vs Fast-Only Demonstration\n\n";
    out << "- Input size: `" << robust.input.size() << "`\n";
    out << "- `fast_wrong`: `" << (robust.fast_wrong ? "true" : "false") << "`\n";
    out << "- `robust_ok`: `" << (robust.robust_ok ? "true" : "false") << "`\n";
    out << "- Note: " << robust.note << "\n";

    out << "\n## 5. Practice Caveat\n\n";
    out << "Although Fortune's sweepline achieves asymptotic `O(n log n)` worst-case complexity, "
        << "randomized incremental / Bowyer–Watson implementations often outperform it in "
        << "wall-clock practice due to lower constant factors and simpler cache behavior.\n";

    return out.str();
}

}  // namespace evidence
#endif

#ifndef EVIDENCE_REPORT_GEN_LIB_ONLY
namespace {

bool parse_u64_arg(const char* raw, std::uint64_t& out) {
    if (raw == nullptr || raw[0] == '\0' || raw[0] == '-') {
        return false;
    }
    errno = 0;
    char* end = nullptr;
    const unsigned long long v = std::strtoull(raw, &end, 10);
    if (errno != 0 || end == raw || *end != '\0') {
        return false;
    }
    out = static_cast<std::uint64_t>(v);
    return true;
}

bool parse_positive_int_arg(const char* raw, int& out) {
    std::uint64_t v = 0;
    if (!parse_u64_arg(raw, v) || v == 0 ||
        v > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
        return false;
    }
    out = static_cast<int>(v);
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    std::uint64_t count = 100000;
    std::uint64_t seed = 20270808ULL;
    int trials = 5;
    std::string out_path = "reports/latest.md";

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--count" && i + 1 < argc) {
            if (!parse_u64_arg(argv[++i], count) || count == 0) {
                std::cerr << "error: --count must be a positive integer\n";
                return EXIT_FAILURE;
            }
        } else if (arg == "--seed" && i + 1 < argc) {
            if (!parse_u64_arg(argv[++i], seed)) {
                std::cerr << "error: --seed must be an unsigned integer\n";
                return EXIT_FAILURE;
            }
        } else if (arg == "--trials" && i + 1 < argc) {
            if (!parse_positive_int_arg(argv[++i], trials)) {
                std::cerr << "error: --trials must be a positive integer\n";
                return EXIT_FAILURE;
            }
        } else if (arg == "--out" && i + 1 < argc) {
            out_path = argv[++i];
        } else {
            std::cerr << "usage: report_gen [--count N] [--seed S] [--trials T] [--out PATH]\n";
            return EXIT_FAILURE;
        }
    }

    const auto fuzz = evidence::run_fuzz(evidence::default_generators(), count, seed);
    const auto matrix = evidence::run_degeneracy_matrix();
    const auto timings = evidence::run_timing_sweep({10, 100, 1000, 10000}, trials);
    const auto robust = evidence::demonstrate_robust_vs_fast();
    const std::string md = evidence::generate_report(fuzz, matrix, timings, robust);

    std::ofstream out(out_path, std::ios::binary);
    if (!out.is_open()) {
        std::cerr << "error: cannot open output file: " << out_path << "\n";
        return EXIT_FAILURE;
    }
    out << md;
    out.close();
    if (!out.good()) {
        std::cerr << "error: failed writing report: " << out_path << "\n";
        return EXIT_FAILURE;
    }

    bool matrix_ok = true;
    for (const auto& r : matrix) {
        if (!r.passed) {
            matrix_ok = false;
            break;
        }
    }
    const bool all_ok =
        fuzz.mismatches == 0 && matrix_ok && robust.robust_ok && robust.fast_wrong;
    return all_ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
#endif
