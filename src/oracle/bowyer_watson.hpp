/**
 * @file bowyer_watson.hpp
 * @brief Bowyer-Watson incremental Delaunay oracle using a symbolic vertex at infinity (Spec 02).
 */
#ifndef DELAUNAY_FORTUNE_ORACLE_BOWYER_WATSON_HPP
#define DELAUNAY_FORTUNE_ORACLE_BOWYER_WATSON_HPP

#include <vector>

#include "geo/point.hpp"
#include "oracle/triangulation.hpp"

namespace oracle {

/**
 * Compute the Delaunay triangulation of 2D sites using Bowyer-Watson with a symbolic
 * vertex at infinity (no finite bounding super-triangle that could suppress hull triangles).
 *
 * Supported coordinate domain: finite coordinates with |x|, |y| <= 1e75.
 * Returns Status::UnsupportedOverflow for out-of-domain inputs, Status::TooFewPoints for
 * < 3 deduplicated sites, and Status::AllCollinear when all deduplicated sites are collinear.
 */
BuildResult triangulate(std::vector<geo::Point2> sites);

}  // namespace oracle

#endif  // DELAUNAY_FORTUNE_ORACLE_BOWYER_WATSON_HPP
