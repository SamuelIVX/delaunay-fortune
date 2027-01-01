/**
 * @file benchmark.cpp
 * @brief Performance scaling sweep, peak RSS measurement, and OLS growth fit (Spec 08 R4/R5/R10).
 */
#include "evidence/evidence.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>
#include <sys/resource.h>
#include <vector>

#include "fortune/fortune.hpp"
#include "oracle/bowyer_watson.hpp"

namespace evidence {
namespace {

std::vector<geo::Point2> make_dist(const std::string& dist, int n, std::mt19937_64& rng) {
    std::vector<geo::Point2> pts;
    pts.reserve(static_cast<std::size_t>(n));
    if (dist == "clustered") {
        std::uniform_int_distribution<int> c(0, 3);
        std::normal_distribution<double> s(0.0, 2.0);
        const geo::Point2 centers[4] = {{-500.0, -500.0}, {500.0, -500.0},
                                        {-500.0, 500.0}, {500.0, 500.0}};
        for (int i = 0; i < n; ++i) {
            const auto& ct = centers[c(rng)];
            pts.push_back({ct.x + s(rng), ct.y + s(rng)});
        }
    } else {
        std::uniform_real_distribution<double> u(-1000.0, 1000.0);
        for (int i = 0; i < n; ++i) {
            pts.push_back({u(rng), u(rng)});
        }
    }
    return pts;
}

double percentile(std::vector<double> vals, double q) {
    if (vals.empty()) {
        return 0.0;
    }
    std::sort(vals.begin(), vals.end());
    const double idx = q * static_cast<double>(vals.size() - 1);
    const auto lo = static_cast<std::size_t>(std::floor(idx));
    const auto hi = static_cast<std::size_t>(std::ceil(idx));
    const double frac = idx - static_cast<double>(lo);
    return vals[lo] * (1.0 - frac) + vals[hi] * frac;
}

}  // namespace

std::size_t query_peak_rss_bytes() {
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) != 0) {
        return 0;
    }
#ifdef __APPLE__
    return static_cast<std::size_t>(ru.ru_maxrss);
#else
    return static_cast<std::size_t>(ru.ru_maxrss) * 1024U;
#endif
}

std::vector<TimingRow> run_timing_sweep(const std::vector<int>& ns, int trials) {
    std::vector<TimingRow> rows;
    if (trials < 1) {
        trials = 1;
    }
    const std::vector<std::string> dists = {"uniform", "clustered"};

    for (const auto& dist : dists) {
        for (int n : ns) {
            std::vector<double> f_times;
            f_times.reserve(static_cast<std::size_t>(trials));
            std::mt19937_64 rng(20270801ULL + static_cast<std::uint64_t>(n));

            for (int t = 0; t < trials; ++t) {
                const auto pts = make_dist(dist, n, rng);
                const auto t0 = std::chrono::steady_clock::now();
                const auto res = fortune::build(pts);
                (void)res;
                const auto t1 = std::chrono::steady_clock::now();
                f_times.push_back(std::chrono::duration<double>(t1 - t0).count());
            }
            rows.push_back({"fortune", dist, n, percentile(f_times, 0.50),
                            percentile(f_times, 0.05), percentile(f_times, 0.95),
                            query_peak_rss_bytes()});

            // Cap O(n^2) oracle at n <= 10,000 so sweeps finish in practical time.
            if (n <= 10000) {
                std::vector<double> o_times;
                o_times.reserve(static_cast<std::size_t>(trials));
                for (int t = 0; t < trials; ++t) {
                    const auto pts = make_dist(dist, n, rng);
                    const auto t0 = std::chrono::steady_clock::now();
                    const auto res = oracle::triangulate(pts);
                    (void)res;
                    const auto t1 = std::chrono::steady_clock::now();
                    o_times.push_back(std::chrono::duration<double>(t1 - t0).count());
                }
                rows.push_back({"oracle", dist, n, percentile(o_times, 0.50),
                                percentile(o_times, 0.05), percentile(o_times, 0.95),
                                query_peak_rss_bytes()});
            }
        }
    }
    return rows;
}

std::vector<GrowthFit> fit_growth(const std::vector<TimingRow>& rows) {
    std::vector<GrowthFit> fits;
    const std::vector<std::pair<std::string, std::string>> pairs = {
        {"fortune", "uniform"},
        {"fortune", "clustered"},
        {"oracle", "uniform"},
        {"oracle", "clustered"},
    };

    for (const auto& [algo, dist] : pairs) {
        std::vector<double> xs;
        std::vector<double> ys;
        std::vector<double> norm;
        for (const auto& r : rows) {
            if (r.algo != algo || r.dist != dist || r.n < 1000 || r.median_s <= 0.0) {
                continue;
            }
            const double nd = static_cast<double>(r.n);
            xs.push_back(std::log(nd));
            ys.push_back(std::log(r.median_s));
            norm.push_back(r.median_s / (nd * std::log2(nd)));
        }
        if (xs.size() < 2) {
            continue;
        }
        double mx = 0.0;
        double my = 0.0;
        for (std::size_t i = 0; i < xs.size(); ++i) {
            mx += xs[i];
            my += ys[i];
        }
        mx /= static_cast<double>(xs.size());
        my /= static_cast<double>(ys.size());
        double num = 0.0;
        double den = 0.0;
        for (std::size_t i = 0; i < xs.size(); ++i) {
            const double dx = xs[i] - mx;
            num += dx * (ys[i] - my);
            den += dx * dx;
        }
        const double slope = (den > 0.0) ? (num / den) : 0.0;

        double mnorm = 0.0;
        for (double v : norm) {
            mnorm += v;
        }
        mnorm /= static_cast<double>(norm.size());
        double var = 0.0;
        for (double v : norm) {
            const double dv = v - mnorm;
            var += dv * dv;
        }
        const double cv =
            (mnorm > 0.0) ? (std::sqrt(var / static_cast<double>(norm.size())) / mnorm) : 0.0;

        std::string verdict = "inconclusive";
        if (algo == "fortune") {
            if (slope >= 0.85 && slope <= 1.25 && cv <= 0.35) {
                verdict = "consistent";
            } else if (slope > 1.5) {
                verdict = "failed";
            }
        } else if (algo == "oracle" && dist == "clustered") {
            if (slope >= 1.75 && slope <= 2.25) {
                verdict = "consistent";
            } else if (slope < 1.5) {
                verdict = "failed";
            }
        }
        fits.push_back({algo, dist, slope, cv, verdict});
    }
    return fits;
}

}  // namespace evidence
