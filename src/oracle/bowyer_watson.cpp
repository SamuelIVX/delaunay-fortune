/**
 * @file bowyer_watson.cpp
 * @brief Bowyer-Watson incremental Delaunay oracle with symbolic vertex at infinity (Spec 02).
 *
 * Uses a single symbolic vertex kInf = -1 representing infinity, so every convex-hull edge
 * (u -> v) pairs with a ghost triangle (v, u, kInf). No finite bounding super-triangle is
 * constructed, so no real hull triangle can ever be suppressed on near-collinear inputs.
 */
#include "oracle/bowyer_watson.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include "geo/degeneracy.hpp"
#include "geo/predicates.hpp"

namespace oracle {
namespace {

constexpr int kInf = -1;
constexpr double kMaxSupportedCoord = 1e75;

Tri make_tri(int a, int b, int c) {
    // Normalize kInf into slot c when present.
    if (a == kInf) {
        return Tri{b, c, a};
    }
    if (b == kInf) {
        return Tri{c, a, b};
    }
    return Tri{a, b, c};
}

bool strictly_between_collinear(int p, int u, int v, const std::vector<geo::Point2>& sites) {
    const int rp_u = geo::degeneracy::sos_compare(p, u, sites);
    const int rp_v = geo::degeneracy::sos_compare(p, v, sites);
    return (rp_u > 0 && rp_v < 0) || (rp_u < 0 && rp_v > 0);
}

bool in_cavity(const Tri& t, int p, const std::vector<geo::Point2>& sites) {
    if (t.c == kInf) {
        // Ghost triangle (v, u, kInf) is opposite directed hull edge u -> v.
        const int u = t.b;
        const int v = t.a;
        const geo::Sign o = geo::orient2d(sites[u], sites[v], sites[p]);
        if (o == geo::Sign::Negative) {
            return true;
        }
        if (o == geo::Sign::Zero) {
            return strictly_between_collinear(p, u, v, sites);
        }
        return false;
    }

    const geo::Sign s = geo::incircle(sites[t.a], sites[t.b], sites[t.c], sites[p]);
    return s == geo::Sign::Positive;
}

// Deterministic canonical flip pass over cocircular quads using Spec 01 R13.
// For any shared interior edge (b, d) separating CCW triangles (a, b, d) and (c, d, b)
// forming CCW quad (a, b, c, d), if incircle == 0 and cocircular_diagonal_uses_ac is true,
// flip diagonal (b, d) -> (a, c).
void canonicalize_cocircular_diagonals(std::vector<Tri>& tris,
                                       const std::vector<geo::Point2>& sites) {
    // Build directed half-edge map once: (u, v) -> (triangle_index, opposite_vertex).
    std::map<std::pair<int, int>, std::pair<std::size_t, int>> half_edges;
    for (std::size_t i = 0; i < tris.size(); ++i) {
        const Tri& t = tris[i];
        half_edges[{t.a, t.b}] = {i, t.c};
        half_edges[{t.b, t.c}] = {i, t.a};
        half_edges[{t.c, t.a}] = {i, t.b};
    }

    auto canonical_pair = [](int u, int v) -> std::pair<int, int> {
        return u < v ? std::make_pair(u, v) : std::make_pair(v, u);
    };

    std::vector<std::pair<int, int>> worklist;
    worklist.reserve(half_edges.size() / 2);
    for (const auto& entry : half_edges) {
        const int b = entry.first.first;
        const int d = entry.first.second;
        if (b < d && half_edges.find({d, b}) != half_edges.end()) {
            worklist.emplace_back(b, d);
        }
    }

    const std::size_t max_flips = tris.size() * tris.size() + 16;
    std::size_t flips = 0;
    while (!worklist.empty() && flips < max_flips) {
        const auto edge = worklist.back();
        worklist.pop_back();
        const int b = edge.first;
        const int d = edge.second;

        auto it1 = half_edges.find({b, d});
        auto it2 = half_edges.find({d, b});
        if (it1 == half_edges.end() || it2 == half_edges.end()) {
            continue;
        }
        const std::size_t t1 = it1->second.first;
        const int a = it1->second.second;
        const std::size_t t2 = it2->second.first;
        const int c = it2->second.second;
        if (t1 == t2) {
            continue;
        }
        if (geo::orient2d(sites[a], sites[b], sites[c]) != geo::Sign::Positive ||
            geo::orient2d(sites[a], sites[c], sites[d]) != geo::Sign::Positive) {
            continue;  // Non-convex quad; cannot flip.
        }
        if (geo::incircle(sites[a], sites[b], sites[c], sites[d]) != geo::Sign::Zero ||
            !geo::degeneracy::cocircular_diagonal_uses_ac(a, b, c, d, sites)) {
            continue;
        }

        // Remove old diagonal and flip t1 = (a, b, c), t2 = (a, c, d).
        half_edges.erase({b, d});
        half_edges.erase({d, b});
        tris[t1] = Tri{a, b, c};
        tris[t2] = Tri{a, c, d};
        half_edges[{a, b}] = {t1, c};
        half_edges[{b, c}] = {t1, a};
        half_edges[{c, a}] = {t1, b};
        half_edges[{a, c}] = {t2, d};
        half_edges[{c, d}] = {t2, a};
        half_edges[{d, a}] = {t2, c};
        ++flips;

        // Re-check the 4 surrounding quad boundary edges that could now form cocircular quads.
        worklist.push_back(canonical_pair(a, b));
        worklist.push_back(canonical_pair(b, c));
        worklist.push_back(canonical_pair(c, d));
        worklist.push_back(canonical_pair(d, a));
    }
}

}  // namespace

BuildResult triangulate(std::vector<geo::Point2> sites) {
    BuildResult res;

    // 1. Validate finite coordinate domain (|x|, |y| <= 1e75).
    for (const geo::Point2& p : sites) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || std::fabs(p.x) > kMaxSupportedCoord ||
            std::fabs(p.y) > kMaxSupportedCoord) {
            res.status = BuildResult::Status::UnsupportedOverflow;
            return res;
        }
    }

    // 2. Deduplicate using shared Spec 01 helper.
    res.tri.sites = geo::degeneracy::dedup(std::move(sites), res.duplicates_removed);
    const int n = static_cast<int>(res.tri.sites.size());
    if (n < 3) {
        res.status = BuildResult::Status::TooFewPoints;
        return res;
    }

    // 3. Build canonical insertion order via shared SoS total order.
    std::vector<int> order(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        order[static_cast<std::size_t>(i)] = i;
    }
    std::sort(order.begin(), order.end(),
              [&](int i, int j) { return geo::degeneracy::sos_compare(i, j, res.tri.sites) < 0; });

    // 4. Find first non-collinear triple to seed the mesh.
    const int i0 = order[0];
    const int i1 = order[1];
    int seed_pos = -1;
    for (int k = 2; k < n; ++k) {
        if (geo::orient2d(res.tri.sites[i0], res.tri.sites[i1], res.tri.sites[order[k]]) !=
            geo::Sign::Zero) {
            seed_pos = k;
            break;
        }
    }
    if (seed_pos < 0) {
        res.status = BuildResult::Status::AllCollinear;
        return res;
    }

    int a = i0;
    int b = i1;
    int c = order[seed_pos];
    if (geo::orient2d(res.tri.sites[a], res.tri.sites[b], res.tri.sites[c]) ==
        geo::Sign::Negative) {
        std::swap(b, c);
    }

    // Seed with finite CCW triangle (a, b, c) and 3 ghost triangles at infinity.
    std::vector<Tri> mesh;
    mesh.reserve(static_cast<std::size_t>(2 * n + 8));
    mesh.push_back(Tri{a, b, c});
    mesh.push_back(make_tri(b, a, kInf));
    mesh.push_back(make_tri(c, b, kInf));
    mesh.push_back(make_tri(a, c, kInf));

    // 5. Incremental Bowyer-Watson insertion with cavity boundary extraction.
    for (int k = 2; k < n; ++k) {
        if (k == seed_pos) {
            continue;
        }
        const int p = order[k];

        std::vector<Tri> kept;
        kept.reserve(mesh.size());
        std::map<std::pair<int, int>, int> edge_counts;
        auto add_edge = [&](int u, int v) {
            auto opp = edge_counts.find({v, u});
            if (opp != edge_counts.end()) {
                edge_counts.erase(opp);
            } else {
                edge_counts[{u, v}] = 1;
            }
        };

        for (const Tri& t : mesh) {
            if (in_cavity(t, p, res.tri.sites)) {
                add_edge(t.a, t.b);
                add_edge(t.b, t.c);
                add_edge(t.c, t.a);
            } else {
                kept.push_back(t);
            }
        }

        // Re-triangulate the star-shaped cavity hole to p.
        for (const auto& entry : edge_counts) {
            const int u = entry.first.first;
            const int v = entry.first.second;
            Tri nt = make_tri(u, v, p);
            if (nt.c != kInf) {
                const geo::Sign o =
                    geo::orient2d(res.tri.sites[nt.a], res.tri.sites[nt.b], res.tri.sites[nt.c]);
                if (o != geo::Sign::Positive) {
                    continue;
                }
            }
            kept.push_back(nt);
        }
        mesh.swap(kept);
    }

    // 6. Discard ghost triangles touching symbolic vertex at infinity.
    for (const Tri& t : mesh) {
        if (t.c != kInf) {
            res.tri.tris.push_back(t);
        }
    }

    // 7. Enforce canonical diagonal selection on all cocircular quads (Spec 01 R13).
    canonicalize_cocircular_diagonals(res.tri.tris, res.tri.sites);
    return res;
}

}  // namespace oracle
