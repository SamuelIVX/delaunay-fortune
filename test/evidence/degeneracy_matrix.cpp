/**
 * @file degeneracy_matrix.cpp
 * @brief Runs the 10-category degeneracy survival matrix (Spec 08 R3).
 */
#include "evidence/evidence.hpp"

#include <string>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/fortune.hpp"
#include "generators/degenerate_inputs.hpp"
#include "oracle/bowyer_watson.hpp"
#include "oracle/checks.hpp"

namespace evidence {

std::vector<MatrixRow> run_degeneracy_matrix() {
    std::vector<MatrixRow> rows;
    for (const auto& tc : test_gen::full_degeneracy_matrix()) {
        const auto ores = oracle::triangulate(tc.sites);
        const auto fres = fortune::build(tc.sites);

        MatrixRow row;
        row.category = tc.category;

        if (ores.duplicates_removed != fres.duplicates_removed) {
            row.passed = false;
            row.note = "duplicates_removed mismatch (oracle=";
            row.note += std::to_string(ores.duplicates_removed);
            row.note += ", fortune=";
            row.note += std::to_string(fres.duplicates_removed);
            row.note += ")";
            rows.push_back(row);
            continue;
        }

        if (ores.status == oracle::BuildResult::Status::Ok &&
            fres.status == fortune::BuildResult::Status::Ok) {
            const auto dual = dcel::to_triangulation::dual_edges(fres.diagram);
            row.passed = oracle::checks::same_edge_set(dual, ores.tri.edge_set());
            row.note = row.passed
                           ? "dual == oracle, dups=" + std::to_string(fres.duplicates_removed)
                           : "edge set mismatch";
        } else if (ores.status == oracle::BuildResult::Status::AllCollinear &&
                   fres.status == fortune::BuildResult::Status::AllCollinear) {
            row.passed = true;
            row.note = "AllCollinear matched";
        } else if (ores.status == oracle::BuildResult::Status::TooFewPoints &&
                   fres.status == fortune::BuildResult::Status::TooFewPoints) {
            row.passed = true;
            row.note = "TooFewPoints matched";
        } else {
            row.passed = false;
            row.note = "status mismatch";
        }
        rows.push_back(row);
    }
    return rows;
}

}  // namespace evidence
