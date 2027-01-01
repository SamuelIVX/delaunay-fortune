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
#include <sys/wait.h>
#include <unistd.h>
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

struct WorkerStats {
    double median_s = 0.0;
    double p05_s = 0.0;
    double p95_s = 0.0;
};

std::size_t ru_maxrss_to_bytes(const struct rusage& ru) {
#ifdef __APPLE__
    return static_cast<std::size_t>(ru.ru_maxrss);
#else
    return static_cast<std::size_t>(ru.ru_maxrss) * 1024U;
#endif
}

template <typename Fn>
TimingRow run_isolated_workload(const std::string& algo, const std::string& dist, int n, int trials,
                                Fn&& run_one) {
    TimingRow row{algo, dist, n, 0.0, 0.0, 0.0, 0};
    int fds[2] = {-1, -1};
    if (pipe(fds) != 0) {
        return row;
    }

    const pid_t pid = fork();
    if (pid == 0) {
        close(fds[0]);
        std::vector<double> times;
        times.reserve(static_cast<std::size_t>(trials));
        std::mt19937_64 rng(20270801ULL + static_cast<std::uint64_t>(n) +
                            (algo == "oracle" ? 99991ULL : 0ULL));
        for (int t = 0; t < trials; ++t) {
            const auto pts = make_dist(dist, n, rng);
            const auto t0 = std::chrono::steady_clock::now();
            run_one(pts);
            const auto t1 = std::chrono::steady_clock::now();
            times.push_back(std::chrono::duration<double>(t1 - t0).count());
        }
        WorkerStats stats{percentile(times, 0.50), percentile(times, 0.05),
                          percentile(times, 0.95)};
        const ssize_t written = write(fds[1], &stats, sizeof(stats));
        (void)written;
        close(fds[1]);
        _exit(0);
    }

    close(fds[1]);
    if (pid > 0) {
        WorkerStats stats{};
        const ssize_t nread = read(fds[0], &stats, sizeof(stats));
        int status = 0;
        struct rusage ru{};
        wait4(pid, &status, 0, &ru);
        if (nread == static_cast<ssize_t>(sizeof(stats)) && WIFEXITED(status) &&
            WEXITSTATUS(status) == 0) {
            row.median_s = stats.median_s;
            row.p05_s = stats.p05_s;
            row.p95_s = stats.p95_s;
            row.peak_bytes = ru_maxrss_to_bytes(ru);
        }
    }
    close(fds[0]);
    return row;
}

}  // namespace

std::size_t query_peak_rss_bytes() {
    struct rusage ru{};
    if (getrusage(RUSAGE_SELF, &ru) != 0) {
        return 0;
    }
    return ru_maxrss_to_bytes(ru);
}

std::vector<TimingRow> run_timing_sweep(const std::vector<int>& ns, int trials) {
    std::vector<TimingRow> rows;
    if (trials < 1) {
        trials = 1;
    }
    const std::vector<std::string> dists = {"uniform", "clustered"};

    for (const auto& dist : dists) {
        for (int n : ns) {
            rows.push_back(run_isolated_workload("fortune", dist, n, trials,
                                                 [](const std::vector<geo::Point2>& pts) {
                                                     const auto res = fortune::build(pts);
                                                     (void)res;
                                                 }));

            // Cap O(n^2) oracle at n <= 10,000 so sweeps finish in practical time.
            if (n <= 10000) {
                rows.push_back(run_isolated_workload("oracle", dist, n, trials,
                                                     [](const std::vector<geo::Point2>& pts) {
                                                         const auto res = oracle::triangulate(pts);
                                                         (void)res;
                                                     }));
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
