/**
 * @file json_export.hpp
 * @brief Shared JSON serializer exporting Fortune's own Voronoi DCEL and dual triangulation.
 */
#ifndef DELAUNAY_FORTUNE_VIZ_JSON_EXPORT_HPP
#define DELAUNAY_FORTUNE_VIZ_JSON_EXPORT_HPP

#include <array>
#include <string>
#include <vector>

#include "dcel/dcel.hpp"
#include "fortune/clip.hpp"
#include "geo/point.hpp"

namespace viz::json {

/**
 * Extract empty CCW Delaunay triangles directly from Fortune's own dual graph.
 * `sites` must be in the exact deduplicated order used by `fortune::build`.
 */
std::vector<std::array<int, 3>> extract_fortune_triangles(const dcel::Dcel& diagram,
                                                          const std::vector<geo::Point2>& sites);

/**
 * Serialize a clipped Voronoi diagram and its Fortune-dual Delaunay triangles to the
 * viewer JSON schema (`schema_version: 1`).
 */
std::string serialize_json(const dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                           const std::vector<std::array<int, 3>>& tris,
                           const fortune::clip::Box& box,
                           const std::string& provenance = "fortune-dual");

}  // namespace viz::json

#endif  // DELAUNAY_FORTUNE_VIZ_JSON_EXPORT_HPP
