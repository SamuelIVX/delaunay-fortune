/**
 * @file clip.cpp
 * @brief Implementation of unbounded Voronoi cell clipping to an axis-aligned box (Spec 06).
 */
#include "fortune/clip.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

#include "geo/degeneracy.hpp"

namespace fortune::clip {
namespace {

bool is_zero(double x) {
    return std::fabs(x) <= 0.0;
}

bool same_point(const geo::Point2& a, const geo::Point2& b, double tol) {
    return std::fabs(a.x - b.x) <= tol && std::fabs(a.y - b.y) <= tol;
}

// Per-axis relative equality for canonicalizing boundary intersections without collapsing
// distinct vertices on high-aspect-ratio boxes (e.g., {0.45, 5e12} vs {1.55, 5e12}).
bool same_boundary_point(const geo::Point2& a, const geo::Point2& b) {
    const double tx = 1e-12 * std::max(std::fabs(a.x), std::fabs(b.x));
    const double ty = 1e-12 * std::max(std::fabs(a.y), std::fabs(b.y));
    return std::fabs(a.x - b.x) <= tx && std::fabs(a.y - b.y) <= ty;
}

bool inside_or_on(const geo::Point2& p, const Box& box, double tol = 0.0) {
    return p.x >= box.xmin - tol && p.x <= box.xmax + tol && p.y >= box.ymin - tol &&
           p.y <= box.ymax + tol;
}

geo::Point2 clamp_to_box(const geo::Point2& p, const Box& box) {
    return geo::Point2{std::max(box.xmin, std::min(box.xmax, p.x)),
                       std::max(box.ymin, std::min(box.ymax, p.y))};
}

bool is_on_boundary(const geo::Point2& p, const Box& box, double tol) {
    if (!inside_or_on(p, box, tol)) {
        return false;
    }
    return std::fabs(p.x - box.xmin) <= tol || std::fabs(p.x - box.xmax) <= tol ||
           std::fabs(p.y - box.ymin) <= tol || std::fabs(p.y - box.ymax) <= tol;
}

bool on_same_boundary_side(const geo::Point2& a, const geo::Point2& b, const Box& box, double tol) {
    return (std::fabs(a.x - box.xmin) <= tol && std::fabs(b.x - box.xmin) <= tol) ||
           (std::fabs(a.x - box.xmax) <= tol && std::fabs(b.x - box.xmax) <= tol) ||
           (std::fabs(a.y - box.ymin) <= tol && std::fabs(b.y - box.ymin) <= tol) ||
           (std::fabs(a.y - box.ymax) <= tol && std::fabs(b.y - box.ymax) <= tol);
}

// Rescale a nonzero direction vector by its max-norm component to avoid slab overflow on
// subnormal or huge directions.
bool normalize_dir(const geo::Point2& dir, geo::Point2& out) {
    if (!std::isfinite(dir.x) || !std::isfinite(dir.y)) {
        return false;
    }
    const double s = std::max(std::fabs(dir.x), std::fabs(dir.y));
    if (is_zero(s)) {
        return false;
    }
    out = geo::Point2{dir.x / s, dir.y / s};
    return std::isfinite(out.x) && std::isfinite(out.y);
}

// Parameterize the CCW perimeter of box onto [0, 4).
double boundary_param(const geo::Point2& p, const Box& box) {
    const double w = box.xmax - box.xmin;
    const double h = box.ymax - box.ymin;
    const double d_bot = std::fabs(p.y - box.ymin);
    const double d_right = std::fabs(p.x - box.xmax);
    const double d_top = std::fabs(p.y - box.ymax);
    const double d_left = std::fabs(p.x - box.xmin);
    const double d_min = std::min({d_bot, d_right, d_top, d_left});

    if (d_bot <= d_min) {
        return (w > 0.0) ? (p.x - box.xmin) / w : 0.0;
    }
    if (d_right <= d_min) {
        return 1.0 + ((h > 0.0) ? (p.y - box.ymin) / h : 0.0);
    }
    if (d_top <= d_min) {
        return 2.0 + ((w > 0.0) ? (box.xmax - p.x) / w : 0.0);
    }
    return 3.0 + ((h > 0.0) ? (box.ymax - p.y) / h : 0.0);
}

// Compute Liang-Barsky slab interval [tmin, tmax] for line origin + t * dir against box.
bool line_box_slab(const geo::Point2& origin, const geo::Point2& dir, const Box& box, double& tmin,
                   double& tmax) {
    if (is_zero(dir.x) && is_zero(dir.y)) {
        return false;
    }
    if (!std::isfinite(origin.x) || !std::isfinite(origin.y) || !std::isfinite(dir.x) ||
        !std::isfinite(dir.y)) {
        return false;
    }

    auto clip_axis = [&](double o, double d, double lo, double hi) {
        if (is_zero(d)) {
            return o >= lo && o <= hi;
        }
        double t1 = (lo - o) / d;
        double t2 = (hi - o) / d;
        if (std::isnan(t1) || std::isnan(t2)) {
            return false;
        }
        if (t1 > t2) {
            std::swap(t1, t2);
        }
        tmin = std::max(tmin, t1);
        tmax = std::min(tmax, t2);
        return tmin <= tmax;
    };

    if (!clip_axis(origin.x, dir.x, box.xmin, box.xmax)) {
        return false;
    }
    if (!clip_axis(origin.y, dir.y, box.ymin, box.ymax)) {
        return false;
    }
    return !std::isnan(tmin) && !std::isnan(tmax) && tmin <= tmax;
}

bool clip_test(double p, double q, double& t0, double& t1) {
    if (is_zero(p)) {
        return q >= 0.0;
    }
    const double r = q / p;
    if (std::isnan(r)) {
        return false;
    }
    if (p < 0.0) {
        if (r > t1) {
            return false;
        }
        if (r > t0) {
            t0 = r;
        }
    } else {
        if (r < t0) {
            return false;
        }
        if (r < t1) {
            t1 = r;
        }
    }
    return true;
}

// Signed scaled dot product (q - mid) . (candidate - current). Positive iff candidate is closer
// to q than current.
double signed_closer_dot(const geo::Point2& q, const geo::Point2& candidate,
                         const geo::Point2& current) {
    const double dcx = candidate.x - current.x;
    const double dcy = candidate.y - current.y;
    const double mqx = 0.5 * (q.x - candidate.x) + 0.5 * (q.x - current.x);
    const double mqy = 0.5 * (q.y - candidate.y) + 0.5 * (q.y - current.y);
    const double sd = std::max(std::fabs(dcx), std::fabs(dcy));
    const double sq = std::max(std::fabs(mqx), std::fabs(mqy));
    if (is_zero(sd) || is_zero(sq)) {
        return 0.0;
    }
    return (mqx / sq) * (dcx / sd) + (mqy / sq) * (dcy / sd);
}

// Compare distance(p, candidate) vs distance(p, current) via the algebraic dot product
// (p - mid) . (candidate - current) > 0, avoiding cancellation in independent hypot() calls
// and overflow at extreme coordinate scales.
bool is_strictly_closer(const geo::Point2& p, const geo::Point2& candidate,
                        const geo::Point2& current, const Box& box) {
    const double dot = signed_closer_dot(p, candidate, current);
    if (dot > 0.0) {
        return true;
    }
    if (dot < 0.0) {
        return false;
    }
    // Boundary tie (including sp == 0): choose the site closer to the box interior,
    // independent of site order or whether either site lies inside the box.
    const geo::Point2 center{0.5 * (box.xmin + box.xmax), 0.5 * (box.ymin + box.ymax)};
    return signed_closer_dot(center, candidate, current) > 0.0;
}

dcel::FaceId nearest_site_face(const geo::Point2& p, const std::vector<geo::Point2>& sites,
                               const std::vector<dcel::FaceId>& site_to_face, const Box& box) {
    std::size_t best_idx = sites.size();
    dcel::FaceId best_face = -1;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        if (site_to_face[i] == -1) {
            continue;
        }
        if (best_idx == sites.size() || is_strictly_closer(p, sites[i], sites[best_idx], box)) {
            best_idx = i;
            best_face = site_to_face[i];
        }
    }
    return best_face;
}

// Rebuild next/prev links for every face from active half-edges using vertex pairing.
void relink_face_cycles(dcel::Dcel& diagram) {
    const auto& verts = diagram.vertices();
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();
    const dcel::FaceId n_faces = static_cast<dcel::FaceId>(faces.size());

    // Bucket active half-edges per face into incoming, outgoing, and zero-length self-loops.
    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> incoming(
        static_cast<std::size_t>(n_faces));
    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> outgoing(
        static_cast<std::size_t>(n_faces));
    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> self_loops(
        static_cast<std::size_t>(n_faces));

    for (dcel::HalfEdgeId he_id = 0; he_id < static_cast<dcel::HalfEdgeId>(hedges.size());
         ++he_id) {
        if (!hedges[he_id].active) {
            continue;
        }
        const dcel::FaceId f = hedges[he_id].incident_face;
        if (f < 0 || f >= n_faces) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(he_id);
        const dcel::VertexId v = diagram.target(he_id);
        if (u == -1 || v == -1) {
            continue;
        }
        if (u == v) {
            self_loops[static_cast<std::size_t>(f)][u].push_back(he_id);
        } else {
            outgoing[static_cast<std::size_t>(f)][u].push_back(he_id);
            incoming[static_cast<std::size_t>(f)][v].push_back(he_id);
        }
    }

    // Signed CCW turn angle from incoming edge to outgoing edge at their shared vertex.
    auto turn_score = [&](dcel::HalfEdgeId h_in, dcel::HalfEdgeId h_out) {
        const auto& pu = verts[static_cast<std::size_t>(diagram.origin(h_in))].pos;
        const auto& pv = verts[static_cast<std::size_t>(diagram.target(h_in))].pos;
        const auto& pw = verts[static_cast<std::size_t>(diagram.target(h_out))].pos;
        const double in_ang = std::atan2(pv.y - pu.y, pv.x - pu.x);
        const double out_ang = std::atan2(pw.y - pv.y, pw.x - pv.x);
        double turn = out_ang - in_ang;
        constexpr double kPi = 3.14159265358979323846;
        while (turn <= -kPi) {
            turn += 2.0 * kPi;
        }
        while (turn > kPi) {
            turn -= 2.0 * kPi;
        }
        return turn;
    };

    // Pair incoming and outgoing edges at each vertex of each face, splicing zero-length
    // cocircular dual markers between them.
    for (dcel::FaceId f = 0; f < n_faces; ++f) {
        const auto fi = static_cast<std::size_t>(f);
        for (const auto& [v, ins] : incoming[fi]) {
            auto out_it = outgoing[fi].find(v);
            if (out_it == outgoing[fi].end() || out_it->second.empty()) {
                continue;
            }
            const auto& outs = out_it->second;
            std::vector<dcel::HalfEdgeId> loops;
            if (auto lit = self_loops[fi].find(v); lit != self_loops[fi].end()) {
                loops = lit->second;
            }

            if (ins.size() == 1 && outs.size() == 1) {
                dcel::HalfEdgeId prev = ins[0];
                for (dcel::HalfEdgeId z : loops) {
                    diagram.link_next(prev, z);
                    prev = z;
                }
                diagram.link_next(prev, outs[0]);
            } else {
                // Multi-branch boundary/pinch vertex: match each incoming to sharpest CCW turn.
                std::vector<bool> used(outs.size(), false);
                bool loops_spliced = false;
                for (dcel::HalfEdgeId h_in : ins) {
                    std::size_t best_j = outs.size();
                    double best_turn = -std::numeric_limits<double>::infinity();
                    for (std::size_t j = 0; j < outs.size(); ++j) {
                        if (used[j]) {
                            continue;
                        }
                        const double t = turn_score(h_in, outs[j]);
                        if (t > best_turn) {
                            best_turn = t;
                            best_j = j;
                        }
                    }
                    if (best_j < outs.size()) {
                        used[best_j] = true;
                        dcel::HalfEdgeId prev = h_in;
                        if (!loops_spliced) {
                            for (dcel::HalfEdgeId z : loops) {
                                diagram.link_next(prev, z);
                                prev = z;
                            }
                            loops_spliced = true;
                        }
                        diagram.link_next(prev, outs[best_j]);
                    }
                }
            }
        }
    }
}

}  // namespace

std::optional<Box> bounding_box(const std::vector<geo::Point2>& sites, const dcel::Dcel& diagram,
                                double frac, double min_abs) {
    bool any = false;
    double xmin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    double ymin = std::numeric_limits<double>::infinity();
    double ymax = -std::numeric_limits<double>::infinity();

    auto include = [&](const geo::Point2& p) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y)) {
            return;
        }
        any = true;
        xmin = std::min(xmin, p.x);
        xmax = std::max(xmax, p.x);
        ymin = std::min(ymin, p.y);
        ymax = std::max(ymax, p.y);
    };

    for (const auto& s : sites) {
        include(s);
    }
    for (const auto& v : diagram.vertices()) {
        include(v.pos);
    }

    if (!any) {
        return std::nullopt;
    }

    const double dx = xmax - xmin;
    const double dy = ymax - ymin;
    if (!std::isfinite(dx) || !std::isfinite(dy)) {
        return std::nullopt;
    }

    const double span = std::max(dx, dy);
    const double margin = std::max(span * frac, min_abs);
    if (!std::isfinite(margin)) {
        return std::nullopt;
    }

    double bxmin = xmin - margin;
    double bxmax = xmax + margin;
    double bymin = ymin - margin;
    double bymax = ymax + margin;
    if (!(bxmin < bxmax)) {
        bxmin = std::nextafter(bxmin, -std::numeric_limits<double>::infinity());
        bxmax = std::nextafter(bxmax, std::numeric_limits<double>::infinity());
    }
    if (!(bymin < bymax)) {
        bymin = std::nextafter(bymin, -std::numeric_limits<double>::infinity());
        bymax = std::nextafter(bymax, std::numeric_limits<double>::infinity());
    }
    if (!std::isfinite(bxmin) || !std::isfinite(bxmax) || !std::isfinite(bymin) ||
        !std::isfinite(bymax) || !(bxmin < bxmax) || !(bymin < bymax)) {
        return std::nullopt;
    }

    return Box{bxmin, bymin, bxmax, bymax};
}

std::optional<geo::Point2> ray_box_intersection(const geo::Point2& origin, const geo::Point2& dir,
                                                const Box& box) {
    geo::Point2 ndir{0.0, 0.0};
    if (!normalize_dir(dir, ndir)) {
        return std::nullopt;
    }
    double tmin = 0.0;
    double tmax = std::numeric_limits<double>::infinity();
    if (!line_box_slab(origin, ndir, box, tmin, tmax)) {
        return std::nullopt;
    }
    const double t = inside_or_on(origin, box) ? tmax : tmin;
    if (!std::isfinite(t)) {
        return std::nullopt;
    }
    const geo::Point2 hit{origin.x + t * ndir.x, origin.y + t * ndir.y};
    if (!std::isfinite(hit.x) || !std::isfinite(hit.y)) {
        return std::nullopt;
    }
    return clamp_to_box(hit, box);
}

std::optional<std::pair<geo::Point2, geo::Point2>> clip_segment(geo::Point2 a, geo::Point2 b,
                                                                const Box& box) {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    double t0 = 0.0;
    double t1 = 1.0;

    if (!clip_test(-dx, a.x - box.xmin, t0, t1) || !clip_test(dx, box.xmax - a.x, t0, t1) ||
        !clip_test(-dy, a.y - box.ymin, t0, t1) || !clip_test(dy, box.ymax - a.y, t0, t1)) {
        return std::nullopt;
    }
    if (t0 >= t1) {
        return std::nullopt;
    }

    const geo::Point2 ca = clamp_to_box({a.x + t0 * dx, a.y + t0 * dy}, box);
    const geo::Point2 cb = clamp_to_box({a.x + t1 * dx, a.y + t1 * dy}, box);
    if (is_zero(ca.x - cb.x) && is_zero(ca.y - cb.y)) {
        return std::nullopt;
    }
    return std::make_pair(ca, cb);
}

void clip_to_box(const std::vector<geo::Point2>& sites, dcel::Dcel& diagram, const Box& box) {
    const auto& faces = diagram.faces();
    if (sites.empty() || faces.empty()) {
        return;
    }

    const double box_w = box.xmax - box.xmin;
    const double box_h = box.ymax - box.ymin;
    const double min_dim = std::min(std::fabs(box_w), std::fabs(box_h));
    const double tol = 1e-12 * min_dim;

    // Normalize with the same first-occurrence deduplication used by fortune::build().
    int dup_removed = 0;
    const std::vector<geo::Point2> unique_sites = geo::degeneracy::dedup(sites, dup_removed);
    (void)dup_removed;

    // Single-site whole-box cell (Spec 06 R9).
    if (faces.size() == 1) {
        const dcel::FaceId f0 = 0;
        const dcel::VertexId c0 = diagram.add_vertex({box.xmin, box.ymin});
        const dcel::VertexId c1 = diagram.add_vertex({box.xmax, box.ymin});
        const dcel::VertexId c2 = diagram.add_vertex({box.xmax, box.ymax});
        const dcel::VertexId c3 = diagram.add_vertex({box.xmin, box.ymax});
        const dcel::HalfEdgeId e0 = diagram.make_edge(c0, c1, f0, -1);
        const dcel::HalfEdgeId e1 = diagram.make_edge(c1, c2, f0, -1);
        const dcel::HalfEdgeId e2 = diagram.make_edge(c2, c3, f0, -1);
        const dcel::HalfEdgeId e3 = diagram.make_edge(c3, c0, f0, -1);
        diagram.link_next(e0, e1);
        diagram.link_next(e1, e2);
        diagram.link_next(e2, e3);
        diagram.link_next(e3, e0);
        return;
    }

    std::vector<dcel::FaceId> site_to_face(unique_sites.size(), -1);
    for (dcel::FaceId f = 0; f < static_cast<dcel::FaceId>(faces.size()); ++f) {
        const int si = faces[static_cast<std::size_t>(f)].site_index;
        if (si >= 0 && static_cast<std::size_t>(si) < unique_sites.size()) {
            site_to_face[static_cast<std::size_t>(si)] = f;
        }
    }

    // Track canonical boundary vertices on box perimeter (only active-incident vertices).
    std::vector<dcel::VertexId> boundary_verts;
    auto find_or_add_boundary_vertex = [&](const geo::Point2& raw_p) -> dcel::VertexId {
        const geo::Point2 p = clamp_to_box(raw_p, box);
        for (dcel::VertexId vid : boundary_verts) {
            if (same_boundary_point(diagram.vertices()[static_cast<std::size_t>(vid)].pos, p)) {
                return vid;
            }
        }
        const dcel::VertexId vid = diagram.add_vertex(p);
        boundary_verts.push_back(vid);
        return vid;
    };

    const dcel::HalfEdgeId orig_he_count =
        static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
    for (dcel::HalfEdgeId he_id = 0; he_id < orig_he_count; ++he_id) {
        if (!diagram.is_active(he_id)) {
            continue;
        }
        const dcel::HalfEdgeId t = diagram.twin(he_id);
        if (t < 0 || he_id > t) {
            continue;
        }

        const dcel::VertexId u = diagram.origin(he_id);
        const dcel::VertexId v = diagram.target(he_id);

        if (u != -1 && v != -1) {
            // Finite edge: keep zero-length cocircular diagonals inside the box (OC-3).
            const geo::Point2 pu = diagram.vertices()[static_cast<std::size_t>(u)].pos;
            const geo::Point2 pv = diagram.vertices()[static_cast<std::size_t>(v)].pos;
            if (u == v || (is_zero(pu.x - pv.x) && is_zero(pu.y - pv.y))) {
                if (!inside_or_on(pu, box, tol)) {
                    diagram.remove_edge(he_id);
                }
                continue;
            }

            // When at least one endpoint lies far outside the box (e.g., near-collinear /
            // 1-ULP horizontal strips with Voronoi vertices at ±1e15), interpolating between
            // pu and pv loses precision. Intersect the exact site-pair bisector line directly.
            const double box_span = std::max(box.xmax - box.xmin, box.ymax - box.ymin);
            const double max_end =
                std::max({std::fabs(pu.x), std::fabs(pu.y), std::fabs(pv.x), std::fabs(pv.y)});
            const double box_mag =
                std::max({1.0, box_span, std::fabs(box.xmin), std::fabs(box.xmax),
                          std::fabs(box.ymin), std::fabs(box.ymax)});
            std::optional<std::pair<geo::Point2, geo::Point2>> clipped;
            if (max_end > 1e4 * box_mag &&
                (!inside_or_on(pu, box, tol) || !inside_or_on(pv, box, tol))) {
                const dcel::FaceId fl_id =
                    diagram.half_edges()[static_cast<std::size_t>(he_id)].incident_face;
                const dcel::FaceId fr_id =
                    diagram.half_edges()[static_cast<std::size_t>(t)].incident_face;
                if (fl_id >= 0 && fr_id >= 0) {
                    const int si_l = faces[static_cast<std::size_t>(fl_id)].site_index;
                    const int si_r = faces[static_cast<std::size_t>(fr_id)].site_index;
                    const geo::Point2& fl = unique_sites[static_cast<std::size_t>(si_l)];
                    const geo::Point2& fr = unique_sites[static_cast<std::size_t>(si_r)];
                    const geo::Point2 mid{0.5 * (fl.x + fr.x), 0.5 * (fl.y + fr.y)};
                    geo::Point2 dir{0.0, 0.0};
                    if (normalize_dir({fl.y - fr.y, fr.x - fl.x}, dir)) {
                        double tmin = -std::numeric_limits<double>::infinity();
                        double tmax = std::numeric_limits<double>::infinity();
                        if (line_box_slab(mid, dir, box, tmin, tmax) && tmin < tmax) {
                            const geo::Point2 p0 =
                                clamp_to_box({mid.x + tmin * dir.x, mid.y + tmin * dir.y}, box);
                            const geo::Point2 p1 =
                                clamp_to_box({mid.x + tmax * dir.x, mid.y + tmax * dir.y}, box);
                            // Keep only if the finite segment [pu, pv] spans the bisector box hit.
                            const double dx = pv.x - pu.x;
                            const double dy = pv.y - pu.y;
                            const double t_u = (pu.x - mid.x) * dir.x + (pu.y - mid.y) * dir.y;
                            const double t_v = (pv.x - mid.x) * dir.x + (pv.y - mid.y) * dir.y;
                            const double seg_lo = std::min(t_u, t_v);
                            const double seg_hi = std::max(t_u, t_v);
                            if (std::isfinite(dx) && std::isfinite(dy) &&
                                std::max(seg_lo, tmin) < std::min(seg_hi, tmax)) {
                                const double c0 = std::max(seg_lo, tmin);
                                const double c1 = std::min(seg_hi, tmax);
                                const geo::Point2 q0 =
                                    clamp_to_box({mid.x + c0 * dir.x, mid.y + c0 * dir.y}, box);
                                const geo::Point2 q1 =
                                    clamp_to_box({mid.x + c1 * dir.x, mid.y + c1 * dir.y}, box);
                                if (t_u <= t_v) {
                                    clipped = std::make_pair(q0, q1);
                                } else {
                                    clipped = std::make_pair(q1, q0);
                                }
                                (void)p0;
                                (void)p1;
                            }
                        }
                    }
                }
            }
            if (!clipped.has_value()) {
                clipped = clip_segment(pu, pv, box);
            }
            if (!clipped.has_value() ||
                on_same_boundary_side(clipped->first, clipped->second, box, tol)) {
                diagram.remove_edge(he_id);
                continue;
            }
            if (!inside_or_on(pu, box, tol)) {
                const dcel::VertexId nu = find_or_add_boundary_vertex(clipped->first);
                diagram.set_origin(he_id, nu);
            }
            if (!inside_or_on(pv, box, tol)) {
                const dcel::VertexId nv = find_or_add_boundary_vertex(clipped->second);
                diagram.set_target(he_id, nv);
            }
        } else if (u != -1 || v != -1) {
            // One-sided ray: orient so ray_he starts at the finite origin and points outward.
            const dcel::HalfEdgeId ray_he = (u != -1) ? he_id : t;
            const dcel::VertexId orig = diagram.origin(ray_he);
            const geo::Point2 po = diagram.vertices()[static_cast<std::size_t>(orig)].pos;
            const geo::Point2 raw_dir =
                diagram.half_edges()[static_cast<std::size_t>(ray_he)].ray_dir;
            geo::Point2 dir{0.0, 0.0};
            if (!normalize_dir(raw_dir, dir)) {
                diagram.remove_edge(ray_he);
                continue;
            }

            if (inside_or_on(po, box, tol)) {
                const auto hit = ray_box_intersection(po, dir, box);
                if (!hit.has_value() || same_point(*hit, po, tol) ||
                    on_same_boundary_side(po, *hit, box, tol)) {
                    diagram.remove_edge(ray_he);
                    continue;
                }
                const dcel::VertexId nv = find_or_add_boundary_vertex(*hit);
                diagram.set_target(ray_he, nv);
            } else {
                const double box_span = std::max(box.xmax - box.xmin, box.ymax - box.ymin);
                const double box_mag =
                    std::max({1.0, box_span, std::fabs(box.xmin), std::fabs(box.xmax),
                              std::fabs(box.ymin), std::fabs(box.ymax)});
                const double po_mag = std::max(std::fabs(po.x), std::fabs(po.y));
                geo::Point2 line_o = po;
                geo::Point2 line_d = dir;
                if (po_mag > 1e4 * box_mag) {
                    const dcel::FaceId fl_id =
                        diagram.half_edges()[static_cast<std::size_t>(ray_he)].incident_face;
                    const dcel::FaceId fr_id =
                        diagram.half_edges()[static_cast<std::size_t>(diagram.twin(ray_he))]
                            .incident_face;
                    if (fl_id >= 0 && fr_id >= 0) {
                        const int si_l = faces[static_cast<std::size_t>(fl_id)].site_index;
                        const int si_r = faces[static_cast<std::size_t>(fr_id)].site_index;
                        const geo::Point2& fl = unique_sites[static_cast<std::size_t>(si_l)];
                        const geo::Point2& fr = unique_sites[static_cast<std::size_t>(si_r)];
                        geo::Point2 bdir{0.0, 0.0};
                        if (normalize_dir({fl.y - fr.y, fr.x - fl.x}, bdir)) {
                            line_o = geo::Point2{0.5 * (fl.x + fr.x), 0.5 * (fl.y + fr.y)};
                            line_d = bdir;
                        }
                    }
                }
                double tmin = -std::numeric_limits<double>::infinity();
                double tmax = std::numeric_limits<double>::infinity();
                if (po_mag > 1e4 * box_mag) {
                    const double t_po = (po.x - line_o.x) * line_d.x + (po.y - line_o.y) * line_d.y;
                    const double same_dir = dir.x * line_d.x + dir.y * line_d.y;
                    if (same_dir >= 0.0) {
                        tmin = t_po;
                    } else {
                        tmax = t_po;
                    }
                } else {
                    tmin = 0.0;
                }
                if (!line_box_slab(line_o, line_d, box, tmin, tmax) || tmin >= tmax) {
                    diagram.remove_edge(ray_he);
                    continue;
                }
                const geo::Point2 p0 =
                    clamp_to_box({line_o.x + tmin * line_d.x, line_o.y + tmin * line_d.y}, box);
                const geo::Point2 p1 =
                    clamp_to_box({line_o.x + tmax * line_d.x, line_o.y + tmax * line_d.y}, box);
                if (same_point(p0, p1, tol) || on_same_boundary_side(p0, p1, box, tol)) {
                    diagram.remove_edge(ray_he);
                    continue;
                }
                const dcel::VertexId nu = find_or_add_boundary_vertex(p0);
                const dcel::VertexId nv = find_or_add_boundary_vertex(p1);
                diagram.set_origin(ray_he, nu);
                diagram.set_target(ray_he, nv);
            }
        } else {
            // Doubly-infinite bisector line (e.g., n == 2 or all_collinear).
            const dcel::FaceId fl_id =
                diagram.half_edges()[static_cast<std::size_t>(he_id)].incident_face;
            const dcel::FaceId fr_id =
                diagram.half_edges()[static_cast<std::size_t>(t)].incident_face;
            if (fl_id < 0 || fr_id < 0) {
                diagram.remove_edge(he_id);
                continue;
            }
            const int si_l = faces[static_cast<std::size_t>(fl_id)].site_index;
            const int si_r = faces[static_cast<std::size_t>(fr_id)].site_index;
            const geo::Point2& fl = unique_sites[static_cast<std::size_t>(si_l)];
            const geo::Point2& fr = unique_sites[static_cast<std::size_t>(si_r)];
            const geo::Point2 mid{0.5 * (fl.x + fr.x), 0.5 * (fl.y + fr.y)};
            // Keep left face (fl) to the left of dir.
            geo::Point2 dir{0.0, 0.0};
            if (!normalize_dir({fl.y - fr.y, fr.x - fl.x}, dir)) {
                diagram.remove_edge(he_id);
                continue;
            }
            double tmin = -std::numeric_limits<double>::infinity();
            double tmax = std::numeric_limits<double>::infinity();
            if (!line_box_slab(mid, dir, box, tmin, tmax) || tmin >= tmax) {
                diagram.remove_edge(he_id);
                continue;
            }
            const geo::Point2 p0 = clamp_to_box({mid.x + tmin * dir.x, mid.y + tmin * dir.y}, box);
            const geo::Point2 p1 = clamp_to_box({mid.x + tmax * dir.x, mid.y + tmax * dir.y}, box);
            if (same_point(p0, p1, tol) || on_same_boundary_side(p0, p1, box, tol)) {
                diagram.remove_edge(he_id);
                continue;
            }
            const dcel::VertexId nu = find_or_add_boundary_vertex(p0);
            const dcel::VertexId nv = find_or_add_boundary_vertex(p1);
            diagram.set_origin(he_id, nu);
            diagram.set_target(he_id, nv);
        }
    }

    // Collect and canonicalize any pre-existing active endpoints lying on the box perimeter.
    for (dcel::HalfEdgeId he_id = 0; he_id < orig_he_count; ++he_id) {
        if (!diagram.is_active(he_id)) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(he_id);
        if (u == -1) {
            continue;
        }
        const geo::Point2 pos = diagram.vertices()[static_cast<std::size_t>(u)].pos;
        if (is_on_boundary(pos, box, tol)) {
            const dcel::VertexId canon = find_or_add_boundary_vertex(pos);
            if (canon != u) {
                diagram.set_origin(he_id, canon);
            }
        }
    }

    // Ensure all 4 box corners are present in boundary_verts (R5, R7).
    find_or_add_boundary_vertex({box.xmin, box.ymin});
    find_or_add_boundary_vertex({box.xmax, box.ymin});
    find_or_add_boundary_vertex({box.xmax, box.ymax});
    find_or_add_boundary_vertex({box.xmin, box.ymax});

    // Sort boundary vertices CCW around box perimeter and emit edges owned by nearest site.
    std::sort(boundary_verts.begin(), boundary_verts.end(),
              [&](dcel::VertexId a, dcel::VertexId b) {
                  const double pa =
                      boundary_param(diagram.vertices()[static_cast<std::size_t>(a)].pos, box);
                  const double pb =
                      boundary_param(diagram.vertices()[static_cast<std::size_t>(b)].pos, box);
                  if (pa < pb) {
                      return true;
                  }
                  if (pb < pa) {
                      return false;
                  }
                  return a < b;
              });

    const std::size_t m = boundary_verts.size();
    for (std::size_t i = 0; i < m; ++i) {
        const dcel::VertexId a = boundary_verts[i];
        const dcel::VertexId b = boundary_verts[(i + 1) % m];
        if (a == b) {
            continue;
        }
        const geo::Point2& pa = diagram.vertices()[static_cast<std::size_t>(a)].pos;
        const geo::Point2& pb = diagram.vertices()[static_cast<std::size_t>(b)].pos;
        if (same_boundary_point(pa, pb)) {
            continue;
        }
        const geo::Point2 mid{0.5 * (pa.x + pb.x), 0.5 * (pa.y + pb.y)};
        const dcel::FaceId owner = nearest_site_face(mid, unique_sites, site_to_face, box);
        diagram.make_edge(a, b, owner, -1);
    }

    relink_face_cycles(diagram);
}

}  // namespace fortune::clip
