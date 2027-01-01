/**
 * @file fuzz_campaign.cpp
 * @brief Seeded differential fuzzing campaign verifying OC-3 pre/post-clip (Spec 08 R1/R2/R8/R9).
 */
#include "evidence/evidence.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <random>
#include <string>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/clip.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace evidence {
namespace {

std::vector<geo::Point2> gen_clustered(std::mt19937_64& rng, int n) {
    std::uniform_int_distribution<int> cluster_pick(0, 3);
    std::normal_distribution<double> spread(0.0, 2.0);
    const geo::Point2 centers[4] = {{-500.0, -500.0}, {500.0, -500.0},
                                    {-500.0, 500.0}, {500.0, 500.0}};
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const auto& c = centers[cluster_pick(rng)];
        pts.push_back({c.x + spread(rng), c.y + spread(rng)});
    }
    return pts;
}

}  // namespace

std::vector<Generator> default_generators() {
    return {
        {"uniform", "n in [5, 25], U(-1000, 1000)",
         [](std::mt19937_64& rng) {
             std::uniform_int_distribution<int> nd(5, 25);
             return test_gen::gen_uniform(rng, nd(rng));
         }},
        {"clustered", "n in [8, 28], 4 centers at (+-500, +-500), N(0, 2)",
         [](std::mt19937_64& rng) {
             std::uniform_int_distribution<int> nd(8, 28);
             return gen_clustered(rng, nd(rng));
         }},
        {"grid_snapped", "n in [5, 25], integer grid [-8, 8]^2",
         [](std::mt19937_64& rng) {
             std::uniform_int_distribution<int> nd(5, 25);
             return test_gen::gen_grid_snapped(rng, nd(rng));
         }},
        {"cocircular_perturbed", "n in [5, 20], r=10, jitter U(-1e-9, 1e-9)",
         [](std::mt19937_64& rng) {
             std::uniform_int_distribution<int> nd(5, 20);
             return test_gen::gen_cocircular_perturbed(rng, nd(rng));
         }},
        {"collinear_perturbed", "n in [5, 20], y=0.5x, jitter U(-1e-9, 1e-9)",
         [](std::mt19937_64& rng) {
             std::uniform_int_distribution<int> nd(5, 20);
             return test_gen::gen_collinear_perturbed(rng, nd(rng));
         }},
    };
}

std::string persist_failure(const std::string& failure_dir, const std::string& generator_name,
                            std::uint64_t seed, std::uint64_t case_index,
                            const std::vector<geo::Point2>& sites, const std::string& reason) {
    std::filesystem::create_directories(failure_dir);
    const std::string path = failure_dir + "/failure_" + std::to_string(seed) + "_" +
                             std::to_string(case_index) + ".txt";
    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) {
        return "";
    }
    out << "# generator=" << generator_name << " seed=" << seed << " index=" << case_index << "\n"
        << "# reason=" << reason << "\n"
        << std::setprecision(17);
    for (const auto& p : sites) {
        out << p.x << " " << p.y << "\n";
    }
    out.close();
    return out.good() ? path : "";
}

FuzzResult run_fuzz(const std::vector<Generator>& gens, std::uint64_t count, std::uint64_t seed,
                    const std::string& failure_dir) {
    FuzzResult res;
    res.seed = seed;
    for (const auto& g : gens) {
        res.generator_configs.emplace_back(g.name, g.config);
    }
    if (gens.empty() || count == 0) {
        return res;
    }

    std::mt19937_64 rng(seed);
    std::uint64_t attempt = 0;
    const std::uint64_t max_attempts = count * 10 + 1000;

    while (res.runs < count && attempt < max_attempts) {
        const auto& g = gens[static_cast<std::size_t>(attempt % gens.size())];
        const auto sites = g.gen(rng);
        ++attempt;

        const auto ores = oracle::triangulate(sites);
        auto fres = fortune::build(sites);

        if (ores.status == oracle::BuildResult::Status::UnsupportedOverflow ||
            fres.status == fortune::BuildResult::Status::UnsupportedOverflow) {
            ++res.overflows;
            continue;
        }
        if (ores.status != oracle::BuildResult::Status::Ok ||
            fres.status != fortune::BuildResult::Status::Ok) {
            // Non-Ok degenerate cases (e.g., TooFewPoints/AllCollinear) are checked in matrix.
            if (static_cast<int>(ores.status) != static_cast<int>(fres.status)) {
                ++res.mismatches;
                const std::string p =
                    persist_failure(failure_dir, g.name, seed, attempt, sites, "status mismatch");
                if (!p.empty()) {
                    res.failure_paths.push_back(p);
                }
            }
            continue;
        }

        const auto box = fortune::clip::bounding_box(sites, fres.diagram);
        if (!box.has_value()) {
            ++res.overflows;
            continue;
        }

        ++res.runs;
        const auto expected = ores.tri.edge_set();
        const auto pre_dual = dcel::to_triangulation::dual_edges(fres.diagram);
        if (!oracle::checks::same_edge_set(pre_dual, expected)) {
            ++res.mismatches;
            const std::string p =
                persist_failure(failure_dir, g.name, seed, attempt, sites, "pre-clip dual");
            if (!p.empty()) {
                res.failure_paths.push_back(p);
            }
            continue;
        }

        fortune::clip::clip_to_box(sites, fres.diagram, *box);
        const auto post_dual = dcel::to_triangulation::dual_edges(fres.diagram);
        if (!oracle::checks::same_edge_set(post_dual, expected)) {
            ++res.mismatches;
            const std::string p =
                persist_failure(failure_dir, g.name, seed, attempt, sites, "post-clip dual");
            if (!p.empty()) {
                res.failure_paths.push_back(p);
            }
        }
    }
    return res;
}

}  // namespace evidence
