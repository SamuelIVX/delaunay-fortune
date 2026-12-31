/**
 * @file validate.hpp
 * @brief Topology and Euler validator for dcel::Dcel (Spec 03 R6).
 */
#ifndef DELAUNAY_FORTUNE_DCEL_VALIDATE_HPP
#define DELAUNAY_FORTUNE_DCEL_VALIDATE_HPP

#include <string>

#include "dcel/dcel.hpp"

namespace dcel::validate {

struct Report {
    bool ok = true;
    std::string first_violation;
    int v = 0;
    int e = 0;
    int f = 0;
};

/**
 * Verify (a) twin-of-twin identity, (b) origin/target consistency across twins,
 * (c) closed cycles for every bounded face with matching incident_face, and
 * (d) Euler's formula V - E + F = 2 over bounded diagrams.
 */
Report check(const Dcel& dcel);

}  // namespace dcel::validate

#endif  // DELAUNAY_FORTUNE_DCEL_VALIDATE_HPP
