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
        {1.9325575999982858, 1.9325575999982865},
        {1.3778244813367815, 1.3778244813367853},
        {1.8548885678287974, 1.8548885678287883},
        {1.4692429121659671, 1.4692429121659707},
        {1.0478119819387557, 1.0478119819387539},
        {1.017659254145211, 1.0176592541452159},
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

    // Verify if the default shifted grid didn't trigger fast_wrong; probe exact Shewchuk-style
    // near-cocircular tie with an explicit radius perturbation where plain double flips sign.
    if (!out.fast_wrong) {
        const double shift = 1e7;
        const std::vector<geo::Point2> alt = {
            {shift, shift},
            {shift + 1.0, shift},
            {shift + 1.0, shift + 1.0},
            {shift, shift + 1.0 + 1e-9},
            {shift + 0.5, shift + 0.5 + 1e-10},
        };
        const auto aores = oracle::triangulate(alt);
        const auto arob = fortune::build(alt);
        bool alt_rob_ok = aores.status == oracle::BuildResult::Status::Ok &&
                          arob.status == fortune::BuildResult::Status::Ok &&
                          oracle::checks::same_edge_set(
                              dcel::to_triangulation::dual_edges(arob.diagram),
                              aores.tri.edge_set());
        if (alt_rob_ok) {
            FastOnlyGuard guard(true);
            const auto afast = fortune::build(alt);
            const bool alt_fast_bad =
                afast.status != fortune::BuildResult::Status::Ok ||
                !dcel::validate::check(afast.diagram).ok ||
                !oracle::checks::same_edge_set(
                    dcel::to_triangulation::dual_edges(afast.diagram), aores.tri.edge_set());
            if (alt_fast_bad) {
                out.input = alt;
                out.robust_ok = true;
                out.fast_wrong = true;
                out.note = "fast-only diverged on shifted near-cocircular input";
            }
        }
    }

    return out;
}

}  // namespace evidence
