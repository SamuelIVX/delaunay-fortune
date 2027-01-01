/**
 * @file robust_vs_fast.cpp
 * @brief Demonstrates a concrete input where fast-only fails and robust matches oracle (Spec 08
 * R6).
 */
#include "evidence/evidence.hpp"

#include <cmath>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "dcel/validate.hpp"
#include "fortune/fortune.hpp"
#include "geo/predicates.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace evidence {
namespace {

class FastOnlyGuard {
  public:
    explicit FastOnlyGuard(bool enable) : prev_(geo::fast_only()) { geo::set_fast_only(enable); }
    ~FastOnlyGuard() { geo::set_fast_only(prev_); }

    FastOnlyGuard(const FastOnlyGuard&) = delete;
    FastOnlyGuard& operator=(const FastOnlyGuard&) = delete;

  private:
    bool prev_;
};

std::vector<geo::Point2> build_cancellation_case() {
    // Near-collinear 6-point set along y = x with +-1e-14 perpendicular jitter:
    // Stage A plain-double orient2d loses sign precision and produces a wrong dual/invalid DCEL,
    // while adaptive+exact Stage B/C matches the robust oracle (Spec 08 R6).
    return {
        {1.9325575999982858, 1.9325575999982865}, {1.3778244813367815, 1.3778244813367853},
        {1.8548885678287974, 1.8548885678287883}, {1.4692429121659671, 1.4692429121659707},
        {1.0478119819387557, 1.0478119819387539}, {1.017659254145211, 1.0176592541452159},
    };
}

}  // namespace

RobustCase demonstrate_robust_vs_fast() {
    RobustCase out;
    out.input = build_cancellation_case();

    // Always compute the oracle with robust predicates enabled first (Spec 08 R6),
    // restoring caller's original mode on return or exception.
    FastOnlyGuard outer_guard(false);
    const auto ores = oracle::triangulate(out.input);
    const auto robust_fres = fortune::build(out.input);
    if (ores.status == oracle::BuildResult::Status::Ok &&
        robust_fres.status == fortune::BuildResult::Status::Ok) {
        const auto robust_dual = dcel::to_triangulation::dual_edges(robust_fres.diagram);
        out.robust_ok = oracle::checks::same_edge_set(robust_dual, ores.tri.edge_set());
    }

    // Run Fortune's with Stage A fast-only enabled, guaranteed restored via RAII.
    try {
        FastOnlyGuard guard(true);
        const auto fast_fres = fortune::build(out.input);
        if (fast_fres.status != fortune::BuildResult::Status::Ok) {
            out.fast_wrong = true;
            out.note = "fast-only returned non-Ok status";
        } else {
            const auto fast_dual = dcel::to_triangulation::dual_edges(fast_fres.diagram);
            const auto vrep = dcel::validate::check(fast_fres.diagram);
            out.fast_wrong =
                !vrep.ok || !oracle::checks::same_edge_set(fast_dual, ores.tri.edge_set());
            out.note = out.fast_wrong ? "fast-only diverged from robust oracle (cancellation)"
                                      : "fast-only matched on this input";
        }
    } catch (...) {
        out.fast_wrong = true;
        out.note = "fast-only threw exception";
    }

    return out;
}

}  // namespace evidence
