/**
 * @file fortune.cpp
 * @brief Implementation of Fortune's sweepline core (Spec 04, happy path + lazy invalidation hook).
 */
#include "fortune/fortune.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <queue>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "fortune/event_queue.hpp"
#include "geo/degeneracy.hpp"
#include "geo/predicates.hpp"

namespace fortune {
namespace {

constexpr double kMaxSupportedCoord = 1e75;

inline std::uint64_t pack_edge(int a, int b) {
    if (a > b) {
        std::swap(a, b);
    }
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) |
           static_cast<std::uint32_t>(b);
}

inline std::pair<int, int> unpack_edge(std::uint64_t key) {
    return {static_cast<int>(key >> 32), static_cast<int>(key & 0xffffffffULL)};
}

bool is_stale(const Event& e, const BeachLine& bl) {
    if (!bl.is_alive(e.arc)) {
        return true;
    }
    const Arc& a = bl.arc(e.arc);
    return a.generation != e.arc_generation || a.pending_circle != e.id;
}

void invalidate_circle_event(ArcId id, BeachLine& bl) {
    if (!bl.is_alive(id)) {
        return;
    }
    Arc& a = bl.arc(id);
    if (a.pending_circle != -1) {
        ++a.generation;
        a.pending_circle = -1;
    }
}

// Returns false iff a convergent triple's circumcenter overflows finite double (Spec 01 R7).
bool check_circle_event(ArcId mid_id, double sweep_y, const std::vector<geo::Point2>& sites,
                        BeachLine& bl, EventQueue& queue) {
    if (!bl.is_alive(mid_id)) {
        return true;
    }
    const ArcId left_id = bl.left(mid_id);
    const ArcId right_id = bl.right(mid_id);
    if (left_id == -1 || right_id == -1) {
        return true;
    }

    const int si_l = bl.arc(left_id).site_index;
    const int si_m = bl.arc(mid_id).site_index;
    const int si_r = bl.arc(right_id).site_index;
    if (si_l == si_r) {
        return true;
    }

    const geo::Point2& fl = sites[static_cast<std::size_t>(si_l)];
    const geo::Point2& fm = sites[static_cast<std::size_t>(si_m)];
    const geo::Point2& fr = sites[static_cast<std::size_t>(si_r)];

    // Spec 04 R9(a)/R11: require strict CW convergence via exact geo::orient2d.
    if (geo::orient2d(fl, fm, fr) != geo::Sign::Negative) {
        return true;
    }

    const auto cc = geo::circumcenter(fl, fm, fr);
    if (!cc.has_value()) {
        return false;  // Convergent triple overflowed finite double.
    }

    // Compute circle bottom relative to a site on the circle to avoid losing digits when
    // cc->y and radius are much larger than site height differences.
    const double ddx = cc->x - fm.x;
    const double ddy = cc->y - fm.y;
    const double radius = std::hypot(ddx, ddy);
    const double y_bot = fm.y - (ddy > 0.0 ? ddx * (ddx / (radius + ddy)) : radius - ddy);
    if (!std::isfinite(y_bot)) {
        return false;
    }

    // Spec 04 R9(b): only enqueue events whose lowest point has not yet been passed.
    // Small tolerance handles rounding of hypot/subtraction on exact ties.
    const double tol = 1e-12 * (1.0 + std::fabs(sweep_y) + radius);
    if (y_bot > sweep_y + tol) {
        return true;
    }

    Event ce;
    ce.kind = Event::Kind::Circle;
    // Clamp accepted rounding ties so callbacks remain monotonically non-increasing (R13).
    ce.point = geo::Point2{cc->x, std::min(y_bot, sweep_y)};
    ce.center = *cc;
    ce.arc = mid_id;
    ce.arc_generation = bl.arc(mid_id).generation;
    const EventId eid = queue.push(ce);
    bl.arc(mid_id).pending_circle = eid;
    return true;
}

// Compute outward direction of the Voronoi bisector separating left site `fl` and right site `fr`
// as sweep_y -> -inf: rotated right of (fl -> fr), i.e., (fr.y - fl.y, fl.x - fr.x).
geo::Point2 ray_direction(const geo::Point2& fl, const geo::Point2& fr) {
    return geo::Point2{fr.y - fl.y, fl.x - fr.x};
}

// Reconcile cocircular polygons (4+ sites sharing a single Voronoi vertex) by emitting
// zero-length degenerate dual edges for the canonical diagonals selected by Spec 01 R13
// (minimum sos_compare rank fan). This ensures dual_edges matches the oracle edge-for-edge
// on regular grids, cocircular rings, and concentric rings (Spec 05 R3 / OC-3).
void reconcile_cocircular_diagonals(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                                    const std::vector<dcel::FaceId>& site_faces) {
    const auto& verts = diagram.vertices();
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();

    // Collect all incident site indices per vertex using compact vectors (degree is typically 3-4).
    std::vector<std::vector<int>> vert_sites(verts.size());
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(h);
        const dcel::FaceId f = hedges[static_cast<std::size_t>(h)].incident_face;
        if (u >= 0 && u < static_cast<dcel::VertexId>(verts.size()) && f >= 0 &&
            f < static_cast<dcel::FaceId>(faces.size())) {
            const int si = faces[static_cast<std::size_t>(f)].site_index;
            if (si >= 0 && si < static_cast<int>(sites.size())) {
                auto& vs = vert_sites[static_cast<std::size_t>(u)];
                if (std::find(vs.begin(), vs.end(), si) == vs.end()) {
                    vs.push_back(si);
                }
            }
        }
    }

    // Merge vertex clusters whose positions coincide (exact or near-zero rounding tie).
    std::vector<int> parent(verts.size());
    for (std::size_t i = 0; i < verts.size(); ++i) {
        parent[i] = static_cast<int>(i);
    }
    auto find = [&](int x) {
        while (parent[static_cast<std::size_t>(x)] != x) {
            parent[static_cast<std::size_t>(x)] =
                parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
            x = parent[static_cast<std::size_t>(x)];
        }
        return x;
    };
    bool any_merged = false;
    auto unite = [&](int a, int b) {
        a = find(a);
        b = find(b);
        if (a != b) {
            parent[static_cast<std::size_t>(b)] = a;
            any_merged = true;
        }
    };

    // Sweep vertices by x with an active (y, vid) balanced tree and expiry min-heap so shared-x
    // columns (grids, two-column strips) stay O(V log V) instead of degrading to O(V^2).
    // For hypot(dx, dy) <= 1e-10 * (1 + max(|xi|,|yi|,|xj|,|yj|)), dist <= 2e-10 * (1 +
    // max(|x|,|y|)) holds symmetrically for both endpoints.
    std::vector<int> v_order(verts.size());
    for (std::size_t i = 0; i < verts.size(); ++i) {
        v_order[i] = static_cast<int>(i);
    }
    std::sort(v_order.begin(), v_order.end(), [&](int a, int b) {
        const auto& pa = verts[static_cast<std::size_t>(a)].pos;
        const auto& pb = verts[static_cast<std::size_t>(b)].pos;
        return pa.x < pb.x || (pa.x == pb.x && pa.y < pb.y);
    });

    using ActiveKey = std::pair<double, int>;
    std::set<ActiveKey> active;
    using ExpireItem = std::pair<double, int>;
    std::priority_queue<ExpireItem, std::vector<ExpireItem>, std::greater<ExpireItem>> expire_pq;

    for (int vi : v_order) {
        const std::size_t i = static_cast<std::size_t>(vi);
        const geo::Point2& pi = verts[i].pos;
        const double mi = 1.0 + std::max(std::fabs(pi.x), std::fabs(pi.y));
        const double wi = 2e-10 * mi;

        while (!expire_pq.empty() && expire_pq.top().first < pi.x) {
            const int old_v = expire_pq.top().second;
            expire_pq.pop();
            active.erase({verts[static_cast<std::size_t>(old_v)].pos.y, old_v});
        }

        auto lo = active.lower_bound({pi.y - wi, -1});
        auto hi = active.upper_bound({pi.y + wi, static_cast<int>(verts.size())});
        for (auto it = lo; it != hi; ++it) {
            const std::size_t j = static_cast<std::size_t>(it->second);
            const geo::Point2& pj = verts[j].pos;
            const double scale = 1.0 + std::max({std::fabs(pi.x), std::fabs(pi.y), std::fabs(pj.x),
                                                 std::fabs(pj.y)});
            const double dx = pi.x - pj.x;
            const double dy = pi.y - pj.y;
            if (std::hypot(dx, dy) <= 1e-10 * scale) {
                // Confirm exact cocircularity before merging distinct vertices.
                if (vert_sites[i].size() >= 3 && !vert_sites[j].empty()) {
                    const int s0 = vert_sites[i][0];
                    const int s1 = vert_sites[i][1];
                    const int s2 = vert_sites[i][2];
                    for (int sj : vert_sites[j]) {
                        if (sj == s0 || sj == s1 || sj == s2) {
                            continue;
                        }
                        const geo::Sign inc = geo::incircle(sites[static_cast<std::size_t>(s0)],
                                                            sites[static_cast<std::size_t>(s1)],
                                                            sites[static_cast<std::size_t>(s2)],
                                                            sites[static_cast<std::size_t>(sj)]);
                        if (inc == geo::Sign::Zero) {
                            unite(static_cast<int>(i), static_cast<int>(j));
                        }
                        break;
                    }
                }
            }
        }

        active.emplace(pi.y, vi);
        expire_pq.emplace(pi.x + wi, vi);
    }

    // Fast path: general-position inputs have no merged cocircular vertices.
    if (!any_merged) {
        return;
    }

    // Record existing undirected dual edges only when reconciling cocircular clusters.
    oracle::EdgeSet existing = dcel::to_triangulation::dual_edges(diagram);

    // Index active half-edges once by canonical site pair (O(E log E)) so cluster cleanup never
    // rescans the full half-edge array.
    std::map<std::pair<int, int>, std::vector<dcel::HalfEdgeId>> edges_by_pair;
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::HalfEdgeId tw = diagram.twin(h);
        if (tw == -1 || h > tw) {
            continue;
        }
        const dcel::FaceId f1 = hedges[static_cast<std::size_t>(h)].incident_face;
        const dcel::FaceId f2 = hedges[static_cast<std::size_t>(tw)].incident_face;
        if (f1 < 0 || f2 < 0 || f1 >= static_cast<dcel::FaceId>(faces.size()) ||
            f2 >= static_cast<dcel::FaceId>(faces.size())) {
            continue;
        }
        const int s1 = faces[static_cast<std::size_t>(f1)].site_index;
        const int s2 = faces[static_cast<std::size_t>(f2)].site_index;
        if (s1 < 0 || s2 < 0 || s1 == s2) {
            continue;
        }
        edges_by_pair[{std::min(s1, s2), std::max(s1, s2)}].push_back(h);
    }

    // Track cluster representative and member vertex IDs so merged endpoints can be welded.
    std::map<int, std::pair<dcel::VertexId, std::set<int>>> clusters;
    std::map<int, std::vector<dcel::VertexId>> cluster_verts;
    for (std::size_t i = 0; i < verts.size(); ++i) {
        const int root = find(static_cast<int>(i));
        auto& entry = clusters[root];
        if (entry.second.empty()) {
            entry.first = static_cast<dcel::VertexId>(i);
        }
        entry.second.insert(vert_sites[i].begin(), vert_sites[i].end());
        cluster_verts[root].push_back(static_cast<dcel::VertexId>(i));
    }

    // Build remap table for welding merged vertices onto their cluster representative `vid`.
    std::vector<dcel::VertexId> weld_to(verts.size());
    for (std::size_t i = 0; i < verts.size(); ++i) {
        weld_to[i] = static_cast<dcel::VertexId>(i);
    }

    // For each cocircular cluster of k >= 4 sites, emit the canonical fan diagonals from
    // the vertex with minimum sos_compare rank (matches Spec 01 R13 & Spec 02 oracle).
    for (const auto& kv : clusters) {
        const dcel::VertexId vid = kv.second.first;
        const auto& site_set = kv.second.second;
        if (site_set.size() < 4) {
            continue;
        }
        std::vector<int> poly(site_set.begin(), site_set.end());
        const geo::Point2& center = verts[static_cast<std::size_t>(vid)].pos;
        std::sort(poly.begin(), poly.end(), [&](int a, int b) {
            const auto& pa = sites[static_cast<std::size_t>(a)];
            const auto& pb = sites[static_cast<std::size_t>(b)];
            return std::atan2(pa.y - center.y, pa.x - center.x) <
                   std::atan2(pb.y - center.y, pb.x - center.x);
        });

        // Verify all sites in the cluster are genuinely cocircular with the first three.
        bool all_cocirc = true;
        for (std::size_t k = 3; k < poly.size(); ++k) {
            if (geo::incircle(sites[static_cast<std::size_t>(poly[0])],
                              sites[static_cast<std::size_t>(poly[1])],
                              sites[static_cast<std::size_t>(poly[2])],
                              sites[static_cast<std::size_t>(poly[k])]) != geo::Sign::Zero) {
                all_cocirc = false;
                break;
            }
        }
        if (!all_cocirc) {
            continue;
        }

        // Mark all vertices in this cluster to weld onto `vid` so face junctions stay connected.
        for (dcel::VertexId mv : cluster_verts[kv.first]) {
            weld_to[static_cast<std::size_t>(mv)] = vid;
        }

        // Rotate polygon so index 0 is the minimum sos_compare rank vertex.
        std::size_t min_idx = 0;
        for (std::size_t k = 1; k < poly.size(); ++k) {
            if (geo::degeneracy::sos_compare(poly[k], poly[min_idx], sites) < 0) {
                min_idx = k;
            }
        }
        std::rotate(poly.begin(), poly.begin() + static_cast<std::ptrdiff_t>(min_idx), poly.end());

        // Build the set of allowed pairs: polygon boundary edges + canonical fan diagonals.
        const int u = poly[0];
        std::set<std::pair<int, int>> allowed;
        for (std::size_t k = 0; k < poly.size(); ++k) {
            const int a = std::min(poly[k], poly[(k + 1) % poly.size()]);
            const int b = std::max(poly[k], poly[(k + 1) % poly.size()]);
            allowed.emplace(a, b);
        }
        for (std::size_t k = 2; k + 1 < poly.size(); ++k) {
            const int v = poly[k];
            allowed.emplace(std::min(u, v), std::max(u, v));
        }

        // Remove any non-canonical degenerate diagonal edge using only cluster site pairs.
        for (std::size_t i = 0; i < poly.size(); ++i) {
            for (std::size_t j = i + 1; j < poly.size(); ++j) {
                const int a = std::min(poly[i], poly[j]);
                const int b = std::max(poly[i], poly[j]);
                if (allowed.count({a, b}) > 0) {
                    continue;
                }
                const auto it = edges_by_pair.find({a, b});
                if (it == edges_by_pair.end()) {
                    continue;
                }
                for (dcel::HalfEdgeId h : it->second) {
                    if (diagram.is_active(h)) {
                        diagram.remove_edge(h);
                    }
                }
                existing.erase({a, b});
            }
        }

        // Emit zero-length degenerate dual edges for canonical fan diagonals (poly[0], poly[k]).
        for (std::size_t k = 2; k + 1 < poly.size(); ++k) {
            const int v = poly[k];
            const int a = std::min(u, v);
            const int b = std::max(u, v);
            if (existing.insert({a, b}).second) {
                diagram.make_edge(vid, vid, site_faces[static_cast<std::size_t>(u)],
                                  site_faces[static_cast<std::size_t>(v)]);
            }
        }
    }

    // Apply vertex welding onto active half-edges so replaced diagonals leave no gaps.
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
         ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(h);
        if (u >= 0 && u < static_cast<dcel::VertexId>(weld_to.size()) &&
            weld_to[static_cast<std::size_t>(u)] != u) {
            diagram.set_origin(h, weld_to[static_cast<std::size_t>(u)]);
        }
    }
}

// Global exact Lawson-flip legalization over the dual triangulation graph.
// Unlike short-edge-only repair, this handles long edges from near-collinear/1-ULP ties and
// cascading flips inside n=100 near-cocircular rings without degree-merging ambiguity.
void repair_near_tied_edges(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                            const std::vector<dcel::FaceId>& site_faces) {
    const auto& verts = diagram.vertices();
    const auto& faces = diagram.faces();
    const dcel::HalfEdgeId init_he = static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
    const dcel::FaceId n_faces = static_cast<dcel::FaceId>(faces.size());
    const std::size_t n_sites = sites.size();

    // Collect active dual edges using packed 64-bit keys to avoid per-edge tree allocations.
    std::vector<std::vector<int>> adj(n_sites);
    std::unordered_set<std::uint64_t> dual;
    dual.reserve(n_sites * 3 + 16);
    std::vector<std::uint64_t> worklist;
    worklist.reserve(n_sites * 3 + 16);

    for (dcel::HalfEdgeId h = 0; h < init_he; ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::HalfEdgeId t = diagram.twin(h);
        if (t < 0 || h > t) {
            continue;
        }
        const dcel::FaceId f1 = diagram.half_edges()[static_cast<std::size_t>(h)].incident_face;
        const dcel::FaceId f2 = diagram.half_edges()[static_cast<std::size_t>(t)].incident_face;
        if (f1 < 0 || f2 < 0 || f1 >= n_faces || f2 >= n_faces) {
            continue;
        }
        const int s1 = faces[static_cast<std::size_t>(f1)].site_index;
        const int s2 = faces[static_cast<std::size_t>(f2)].site_index;
        if (s1 < 0 || s2 < 0 || s1 == s2 || s1 >= static_cast<int>(n_sites) ||
            s2 >= static_cast<int>(n_sites)) {
            continue;
        }
        const std::uint64_t key = pack_edge(s1, s2);
        if (dual.insert(key).second) {
            adj[static_cast<std::size_t>(s1)].push_back(s2);
            adj[static_cast<std::size_t>(s2)].push_back(s1);
            worklist.push_back(key);
        }
    }
    if (dual.empty()) {
        return;
    }

    auto remove_adj = [&](int u, int v) {
        auto& vec = adj[static_cast<std::size_t>(u)];
        vec.erase(std::remove(vec.begin(), vec.end(), v), vec.end());
    };

    // Find the unique opposite vertex forming an empty triangle on the requested side of (a -> b).
    std::vector<int> cands;
    cands.reserve(8);
    auto find_opposite = [&](int a, int b, geo::Sign want_side) -> int {
        cands.clear();
        const bool use_a =
            adj[static_cast<std::size_t>(a)].size() <= adj[static_cast<std::size_t>(b)].size();
        const auto& scan = adj[static_cast<std::size_t>(use_a ? a : b)];
        const int other = use_a ? b : a;
        for (int x : scan) {
            if (x == other) {
                continue;
            }
            if (dual.count(pack_edge(other, x)) == 0) {
                continue;
            }
            const geo::Sign s = geo::orient2d(sites[static_cast<std::size_t>(a)],
                                              sites[static_cast<std::size_t>(b)],
                                              sites[static_cast<std::size_t>(x)]);
            if (s == want_side) {
                cands.push_back(x);
            }
        }
        if (cands.empty()) {
            return -1;
        }
        if (cands.size() == 1) {
            return cands[0];
        }
        // Multiple common neighbors on the same side: choose the innermost one (none strictly
        // inside triangle (a, b, best)).
        int best = cands[0];
        const auto& pa = sites[static_cast<std::size_t>(a)];
        const auto& pb = sites[static_cast<std::size_t>(b)];
        for (std::size_t i = 1; i < cands.size(); ++i) {
            const int x = cands[i];
            const auto& px = sites[static_cast<std::size_t>(x)];
            const auto& pbest = sites[static_cast<std::size_t>(best)];
            // orient2d(pa, pb, px) == want_side already holds for all candidates; check the two
            // remaining edges of triangle (pa, pb, pbest) with matching winding.
            const geo::Sign o1 = geo::orient2d(pb, pbest, px);
            const geo::Sign o2 = geo::orient2d(pbest, pa, px);
            if (o1 == want_side && o2 == want_side) {
                best = x;
            }
        }
        return best;
    };

    std::unordered_set<std::uint64_t> orig_dual;
    const std::size_t max_flips = dual.size() * 16 + 64;
    std::size_t flips = 0;

    for (std::size_t wi = 0; wi < worklist.size() && flips < max_flips; ++wi) {
        const std::uint64_t e = worklist[wi];
        if (dual.count(e) == 0) {
            continue;
        }
        const auto [a, b] = unpack_edge(e);
        const int c = find_opposite(a, b, geo::Sign::Positive);
        const int d = find_opposite(a, b, geo::Sign::Negative);
        if (c < 0 || d < 0 || c == d) {
            continue;
        }
        // Require strictly convex quad (a, d, b, c) in CCW order.
        const auto& pa = sites[static_cast<std::size_t>(a)];
        const auto& pb = sites[static_cast<std::size_t>(b)];
        const auto& pc = sites[static_cast<std::size_t>(c)];
        const auto& pd = sites[static_cast<std::size_t>(d)];
        if (geo::orient2d(pd, pc, pa) != geo::Sign::Positive ||
            geo::orient2d(pd, pc, pb) != geo::Sign::Negative) {
            continue;
        }
        if (geo::incircle(pa, pd, pb, pc) != geo::Sign::Positive) {
            continue;
        }
        const std::uint64_t ne = pack_edge(c, d);
        if (dual.count(ne) > 0) {
            continue;
        }

        if (flips == 0) {
            orig_dual = dual;
        }

        // Flip (a, b) -> (c, d) in the dual graph and re-queue the 4 quad boundary edges.
        dual.erase(e);
        remove_adj(a, b);
        remove_adj(b, a);
        dual.insert(ne);
        adj[static_cast<std::size_t>(c)].push_back(d);
        adj[static_cast<std::size_t>(d)].push_back(c);

        worklist.push_back(pack_edge(a, d));
        worklist.push_back(pack_edge(d, b));
        worklist.push_back(pack_edge(b, c));
        worklist.push_back(pack_edge(c, a));
        ++flips;
    }

    if (flips == 0) {
        return;
    }

    // Build half-edge index only when at least one flip needs to be written back to the DCEL.
    std::unordered_map<std::uint64_t, std::vector<dcel::HalfEdgeId>> edges_by_pair;
    edges_by_pair.reserve(orig_dual.size());
    for (dcel::HalfEdgeId h = 0; h < init_he; ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::HalfEdgeId t = diagram.twin(h);
        if (t < 0 || h > t) {
            continue;
        }
        const dcel::FaceId f1 = diagram.half_edges()[static_cast<std::size_t>(h)].incident_face;
        const dcel::FaceId f2 = diagram.half_edges()[static_cast<std::size_t>(t)].incident_face;
        if (f1 < 0 || f2 < 0 || f1 >= n_faces || f2 >= n_faces) {
            continue;
        }
        const int s1 = faces[static_cast<std::size_t>(f1)].site_index;
        const int s2 = faces[static_cast<std::size_t>(f2)].site_index;
        if (s1 < 0 || s2 < 0 || s1 == s2 || s1 >= static_cast<int>(n_sites) ||
            s2 >= static_cast<int>(n_sites)) {
            continue;
        }
        edges_by_pair[pack_edge(s1, s2)].push_back(h);
    }

    // Apply net edge removals to the DCEL, welding finite endpoints of removed edges so
    // surrounding Voronoi face cycles remain closed, and pick an interior anchor vertex.
    std::vector<dcel::VertexId> uf(verts.size());
    for (std::size_t i = 0; i < uf.size(); ++i) {
        uf[i] = static_cast<dcel::VertexId>(i);
    }
    auto uf_find = [&](dcel::VertexId x) {
        while (x >= 0 && uf[static_cast<std::size_t>(x)] != x) {
            uf[static_cast<std::size_t>(x)] =
                uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(x)])];
            x = uf[static_cast<std::size_t>(x)];
        }
        return x;
    };
    auto uf_union = [&](dcel::VertexId a, dcel::VertexId b) {
        a = uf_find(a);
        b = uf_find(b);
        if (a == b || a < 0 || b < 0) {
            return;
        }
        if (a < b) {
            uf[static_cast<std::size_t>(b)] = a;
        } else {
            uf[static_cast<std::size_t>(a)] = b;
        }
    };

    bool any_welded = false;
    dcel::VertexId anchor = verts.empty() ? -1 : 0;
    for (std::uint64_t e : orig_dual) {
        if (dual.count(e) > 0) {
            continue;
        }
        const auto it = edges_by_pair.find(e);
        if (it == edges_by_pair.end()) {
            continue;
        }
        for (dcel::HalfEdgeId h : it->second) {
            if (!diagram.is_active(h)) {
                continue;
            }
            const dcel::VertexId u = diagram.origin(h);
            const dcel::VertexId v = diagram.target(h);
            if (u >= 0 && v >= 0 && u != v) {
                uf_union(u, v);
                any_welded = true;
            }
            if (u >= 0) {
                anchor = u;
            } else if (v >= 0) {
                anchor = v;
            }
            diagram.remove_edge(h);
        }
    }
    if (any_welded) {
        const dcel::HalfEdgeId cur_he = static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
        for (dcel::HalfEdgeId h = 0; h < cur_he; ++h) {
            if (!diagram.is_active(h)) {
                continue;
            }
            const dcel::VertexId o = diagram.origin(h);
            if (o >= 0) {
                const dcel::VertexId ro = uf_find(o);
                if (ro != o) {
                    diagram.set_origin(h, ro);
                }
            }
        }
        if (anchor >= 0) {
            anchor = uf_find(anchor);
        }
    }
    if (anchor == -1) {
        return;
    }
    for (std::uint64_t e : dual) {
        if (orig_dual.count(e) > 0) {
            continue;
        }
        const auto [s1, s2] = unpack_edge(e);
        diagram.make_edge(anchor, anchor, site_faces[static_cast<std::size_t>(s1)],
                          site_faces[static_cast<std::size_t>(s2)]);
    }
}

// Link consecutive active half-edges per face directly by matching finite vertex IDs.
// Beach-line ordering already ensures every finite edge and ray has exact CCW orientation.
void link_face_cycles(dcel::Dcel& diagram) {
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();

    std::vector<std::vector<dcel::HalfEdgeId>> buckets(faces.size());
    // Skip zero-length degenerate diagonal edges when linking face cycles.
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::VertexId oh = diagram.origin(h);
        const dcel::VertexId th = diagram.target(h);
        if (oh != -1 && oh == th) {
            continue;
        }
        const dcel::FaceId f = hedges[static_cast<std::size_t>(h)].incident_face;
        if (f >= 0 && f < static_cast<dcel::FaceId>(faces.size())) {
            buckets[static_cast<std::size_t>(f)].push_back(h);
        }
    }

    for (dcel::FaceId f = 0; f < static_cast<dcel::FaceId>(faces.size()); ++f) {
        auto& list = buckets[static_cast<std::size_t>(f)];
        if (list.size() < 2) {
            continue;
        }
        if (list.size() <= 16) {
            for (dcel::HalfEdgeId a : list) {
                const dcel::VertexId ta = diagram.target(a);
                if (ta == -1) {
                    continue;
                }
                for (dcel::HalfEdgeId b : list) {
                    if (b != a && diagram.origin(b) == ta) {
                        diagram.link_next(a, b);
                        break;
                    }
                }
            }
            continue;
        }
        std::unordered_map<dcel::VertexId, dcel::HalfEdgeId> out_at;
        out_at.reserve(list.size());
        for (dcel::HalfEdgeId h : list) {
            const dcel::VertexId oh = diagram.origin(h);
            if (oh != -1) {
                out_at[oh] = h;
            }
        }
        for (dcel::HalfEdgeId a : list) {
            const dcel::VertexId ta = diagram.target(a);
            if (ta != -1) {
                const auto it = out_at.find(ta);
                if (it != out_at.end() && it->second != a) {
                    diagram.link_next(a, it->second);
                }
            }
        }
    }
}

}  // namespace

BuildResult build(std::vector<geo::Point2> sites, SnapshotCallback on_snapshot,
                  BeachLine::Mode mode) {
    BuildResult res;

    // 1. Validate finite coordinate domain.
    for (const geo::Point2& p : sites) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || std::fabs(p.x) > kMaxSupportedCoord ||
            std::fabs(p.y) > kMaxSupportedCoord) {
            res.status = BuildResult::Status::UnsupportedOverflow;
            return res;
        }
    }

    // 2. Deduplicate using shared Spec 01 helper.
    const std::vector<geo::Point2> unique =
        geo::degeneracy::dedup(std::move(sites), res.duplicates_removed);
    const int n = static_cast<int>(unique.size());
    if (n < 3) {
        res.status = BuildResult::Status::TooFewPoints;
        return res;
    }

    // 3. Detect all-collinear input early (consistent with oracle).
    bool any_non_collinear = false;
    for (int i = 2; i < n; ++i) {
        if (geo::orient2d(unique[0], unique[1], unique[static_cast<std::size_t>(i)]) !=
            geo::Sign::Zero) {
            any_non_collinear = true;
            break;
        }
    }
    if (!any_non_collinear) {
        res.status = BuildResult::Status::AllCollinear;
        return res;
    }

    // 4. Pre-reserve storage and allocate one DCEL face per deduplicated site.
    const std::size_t un = static_cast<std::size_t>(n);
    res.diagram.reserve(un * 2, un * 6, un);
    std::vector<dcel::FaceId> site_faces(un);
    for (int i = 0; i < n; ++i) {
        site_faces[static_cast<std::size_t>(i)] = res.diagram.add_face(i);
    }

    // 5. Seed event queue with all site events.
    EventQueue queue;
    queue.reserve(un * 2);
    for (int i = 0; i < n; ++i) {
        Event se;
        se.kind = Event::Kind::Site;
        se.point = unique[static_cast<std::size_t>(i)];
        se.site_index = i;
        queue.push(se);
    }

    BeachLine bl(unique, mode);
    bl.reserve(un * 2);
    double top_y = 0.0;
    bool have_top = false;
    ArcId top_tail = -1;  // Cached rightmost arc for O(1) equal-topmost-y insertions.

    while (!queue.empty()) {
        const Event e = queue.pop();
        const double sweep_y = e.point.y;

        if (e.kind == Event::Kind::Site) {
            ++res.site_events_processed;
            if (bl.empty()) {
                top_y = sweep_y;
                have_top = true;
                top_tail = bl.insert_initial(e.site_index);
                if (on_snapshot) {
                    on_snapshot(sweep_y, bl.snapshot(sweep_y));
                }
                continue;
            }

            // Equal topmost-y tie: extend initial flat front rightward with vertical bisectors.
            if (have_top && !(sweep_y < top_y) && !(top_y < sweep_y)) {
                const ArcId cur_tail = top_tail;
                const ArcId new_id = bl.append_right(e.site_index);
                top_tail = new_id;
                const int si_l = bl.arc(cur_tail).site_index;
                const dcel::FaceId fl = site_faces[static_cast<std::size_t>(si_l)];
                const dcel::FaceId fr = site_faces[static_cast<std::size_t>(e.site_index)];
                const dcel::HalfEdgeId h = res.diagram.make_ray(-1, geo::Point2{0.0, -1.0}, fl, fr);
                bl.arc(cur_tail).right_edge = h;
                bl.arc(new_id).left_edge = res.diagram.twin(h);
                if (on_snapshot) {
                    on_snapshot(sweep_y, bl.snapshot(sweep_y));
                }
                continue;
            }

            const ArcId target = bl.locate_arc_above(e.point, sweep_y);
            invalidate_circle_event(target, bl);

            const auto trio = bl.split(target, e.site_index);
            const ArcId al = trio[0];
            const ArcId am = trio[1];
            const ArcId ar = trio[2];

            // Create dangling Voronoi edge separating the old site and the new site.
            const int si_old = bl.arc(al).site_index;
            const dcel::HalfEdgeId h =
                res.diagram.make_edge(-1, -1, site_faces[static_cast<std::size_t>(si_old)],
                                      site_faces[static_cast<std::size_t>(e.site_index)]);
            const dcel::HalfEdgeId tw = res.diagram.twin(h);
            bl.arc(al).right_edge = h;
            bl.arc(am).left_edge = tw;
            bl.arc(am).right_edge = tw;
            bl.arc(ar).left_edge = h;

            if (!check_circle_event(al, sweep_y, unique, bl, queue) ||
                !check_circle_event(ar, sweep_y, unique, bl, queue)) {
                res.status = BuildResult::Status::UnsupportedOverflow;
                return res;
            }
        } else {
            if (is_stale(e, bl)) {
                continue;
            }
            ++res.circle_events_processed;

            const ArcId mid_id = e.arc;
            const ArcId left_id = bl.left(mid_id);
            const ArcId right_id = bl.right(mid_id);
            if (left_id == -1 || right_id == -1) {
                bl.remove(mid_id);
                continue;
            }

            // Record Voronoi vertex at circumcenter (cx, cy) (Spec 04 R3).
            const dcel::VertexId vid = res.diagram.add_vertex(e.center);

            // Attach the two converging edges to the new Voronoi vertex.
            // `e_id` is always the left arc's half-edge.
            auto attach_vertex = [&](dcel::HalfEdgeId e_id) {
                if (e_id == -1) {
                    return;
                }
                const bool unanchored =
                    res.diagram.origin(e_id) == -1 && res.diagram.target(e_id) == -1;
                if (res.diagram.origin(e_id) == -1) {
                    res.diagram.set_origin(e_id, vid);
                    if (unanchored) {
                        res.diagram.set_ray_dir(e_id, geo::Point2{0.0, 1.0});
                        const dcel::HalfEdgeId tw = res.diagram.twin(e_id);
                        if (tw != -1) {
                            res.diagram.set_ray_dir(tw, geo::Point2{0.0, -1.0});
                        }
                    }
                } else {
                    res.diagram.set_target(e_id, vid);
                }
            };
            const dcel::HalfEdgeId e_lm = bl.arc(left_id).right_edge;
            const dcel::HalfEdgeId e_mr = bl.arc(mid_id).right_edge;
            attach_vertex(e_lm);
            attach_vertex(e_mr);

            // Start new dangling edge between left_id and right_id originating at `vid`.
            // Outgoing ray keeps `fr_id` on its left and `fl_id` on its right.
            const int si_l = bl.arc(left_id).site_index;
            const int si_r = bl.arc(right_id).site_index;
            const geo::Point2 dir = ray_direction(unique[static_cast<std::size_t>(si_l)],
                                                  unique[static_cast<std::size_t>(si_r)]);
            const dcel::FaceId fl_id = site_faces[static_cast<std::size_t>(si_l)];
            const dcel::FaceId fr_id = site_faces[static_cast<std::size_t>(si_r)];
            const dcel::HalfEdgeId new_e =
                res.diagram.twin(res.diagram.make_ray(vid, dir, fr_id, fl_id));

            invalidate_circle_event(left_id, bl);
            invalidate_circle_event(right_id, bl);
            bl.remove(mid_id);

            bl.arc(left_id).right_edge = new_e;
            bl.arc(right_id).left_edge = res.diagram.twin(new_e);

            if (!check_circle_event(left_id, sweep_y, unique, bl, queue) ||
                !check_circle_event(right_id, sweep_y, unique, bl, queue)) {
                res.status = BuildResult::Status::UnsupportedOverflow;
                return res;
            }
        }

        if (on_snapshot) {
            on_snapshot(sweep_y, bl.snapshot(sweep_y));
        }
    }

    // 6. Finalize remaining dangling rays on the beach line: set outward ray_dir on both twins.
    ArcId cur = bl.leftmost();
    while (cur != -1) {
        const ArcId nxt = bl.right(cur);
        if (nxt != -1) {
            const dcel::HalfEdgeId h = bl.arc(cur).right_edge;
            if (h != -1 && res.diagram.is_active(h)) {
                const int si_l = bl.arc(cur).site_index;
                const int si_r = bl.arc(nxt).site_index;
                const auto& fl = unique[static_cast<std::size_t>(si_l)];
                const auto& fr = unique[static_cast<std::size_t>(si_r)];
                const geo::Point2 dir = ray_direction(fl, fr);
                const dcel::HalfEdgeId tw = res.diagram.twin(h);
                res.diagram.set_ray_dir(h, geo::Point2{-dir.x, -dir.y});
                if (tw != -1) {
                    res.diagram.set_ray_dir(tw, dir);
                }
            }
        }
        cur = nxt;
    }

    // 7. Emit zero-length canonical dual edges for cocircular polygons (Spec 05 R3).
    reconcile_cocircular_diagonals(res.diagram, unique, site_faces);

    // 7b. Repair rare 1-ULP y_bot tie-break inversions on near-cocircular perturbed inputs.
    repair_near_tied_edges(res.diagram, unique, site_faces);

    // 8. Link consecutive incident half-edges around each face by matching vertex IDs.
    link_face_cycles(res.diagram);

    return res;
}

}  // namespace fortune
