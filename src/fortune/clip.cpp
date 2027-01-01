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

namespace fortune::clip {
namespace {

bool is_zero(double x) {
    return std::fabs(x) <= 0.0;
}

bool same_point(const geo::Point2& a, const geo::Point2& b, double tol) {
    return std::fabs(a.x - b.x) <= tol && std::fabs(a.y - b.y) <= tol;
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

dcel::FaceId nearest_site_face(const geo::Point2& p, const std::vector<geo::Point2>& sites,
                               const std::vector<dcel::FaceId>& site_to_face) {
    double best_d = std::numeric_limits<double>::infinity();
    dcel::FaceId best_face = -1;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        if (site_to_face[i] == -1) {
            continue;
        }
        const double d = std::hypot(p.x - sites[i].x, p.y - sites[i].y);
        if (d < best_d) {
            best_d = d;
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

    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> incoming(
        static_cast<std::size_t>(n_faces));
    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> outgoing(
        static_cast<std::size_t>(n_faces));
    std::vector<std::map<dcel::VertexId, std::vector<dcel::HalfEdgeId>>> self_loops(
        static_cast<std::size_t>(n_faces));

    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!hedges[h].active) {
            continue;
        }
        const dcel::FaceId f = hedges[h].incident_face;
        if (f < 0 || f >= n_faces) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(h);
        const dcel::VertexId v = diagram.target(h);
        if (u == -1 || v == -1) {
            continue;
        }
        if (u == v) {
            self_loops[static_cast<std::size_t>(f)][u].push_back(h);
        } else {
            outgoing[static_cast<std::size_t>(f)][u].push_back(h);
            incoming[static_cast<std::size_t>(f)][v].push_back(h);
        }
    }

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
    double tmin = 0.0;
    double tmax = std::numeric_limits<double>::infinity();
    if (!line_box_slab(origin, dir, box, tmin, tmax)) {
        return std::nullopt;
    }
    const double t = inside_or_on(origin, box) ? tmax : tmin;
    if (!std::isfinite(t)) {
        return std::nullopt;
    }
    const geo::Point2 hit{origin.x + t * dir.x, origin.y + t * dir.y};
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

    const double w = box.xmax - box.xmin;
    const double h = box.ymax - box.ymin;
    const double min_dim = std::min(std::fabs(w), std::fabs(h));
    const double tol = 1e-12 * min_dim;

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

    std::vector<dcel::FaceId> site_to_face(sites.size(), -1);
    for (dcel::FaceId f = 0; f < static_cast<dcel::FaceId>(faces.size()); ++f) {
        const int si = faces[static_cast<std::size_t>(f)].site_index;
        if (si >= 0 && static_cast<std::size_t>(si) < sites.size()) {
            site_to_face[static_cast<std::size_t>(si)] = f;
        }
    }

    // Track boundary vertices on box perimeter, pre-populated with the 4 corners.
    std::vector<dcel::VertexId> boundary_verts;
    auto find_or_add_boundary_vertex = [&](const geo::Point2& raw_p) -> dcel::VertexId {
        const geo::Point2 p = clamp_to_box(raw_p, box);
        for (dcel::VertexId vid : boundary_verts) {
            if (same_point(diagram.vertices()[static_cast<std::size_t>(vid)].pos, p, tol)) {
                return vid;
            }
        }
        const dcel::VertexId vid = diagram.add_vertex(p);
        boundary_verts.push_back(vid);
        return vid;
    };

    // Include any pre-existing vertices sitting on the box perimeter before adding corners.
    for (dcel::VertexId v = 0; v < static_cast<dcel::VertexId>(diagram.vertices().size()); ++v) {
        if (is_on_boundary(diagram.vertices()[static_cast<std::size_t>(v)].pos, box, tol)) {
            boundary_verts.push_back(v);
        }
    }

    const dcel::HalfEdgeId orig_he_count =
        static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
    for (dcel::HalfEdgeId h = 0; h < orig_he_count; ++h) {
        if (!diagram.is_active(h)) {
            continue;
        }
        const dcel::HalfEdgeId t = diagram.twin(h);
        if (t < 0 || h > t) {
            continue;
        }

        const dcel::VertexId u = diagram.origin(h);
        const dcel::VertexId v = diagram.target(h);

        if (u != -1 && v != -1) {
            // Finite edge: keep zero-length cocircular diagonals inside the box (OC-3).
            const geo::Point2 pu = diagram.vertices()[static_cast<std::size_t>(u)].pos;
            const geo::Point2 pv = diagram.vertices()[static_cast<std::size_t>(v)].pos;
            if (u == v || (is_zero(pu.x - pv.x) && is_zero(pu.y - pv.y))) {
                if (!inside_or_on(pu, box, tol)) {
                    diagram.remove_edge(h);
                }
                continue;
            }
            const auto clipped = clip_segment(pu, pv, box);
            if (!clipped.has_value()) {
                diagram.remove_edge(h);
                continue;
            }
            if (!inside_or_on(pu, box, tol)) {
                const dcel::VertexId nu = find_or_add_boundary_vertex(clipped->first);
                diagram.set_origin(h, nu);
            }
            if (!inside_or_on(pv, box, tol)) {
                const dcel::VertexId nv = find_or_add_boundary_vertex(clipped->second);
                diagram.set_target(h, nv);
            }
        } else if (u != -1 || v != -1) {
            // One-sided ray: orient so ray_he starts at the finite origin and points outward.
            const dcel::HalfEdgeId ray_he = (u != -1) ? h : t;
            const dcel::VertexId orig = diagram.origin(ray_he);
            const geo::Point2 po = diagram.vertices()[static_cast<std::size_t>(orig)].pos;
            const geo::Point2 dir = diagram.half_edges()[static_cast<std::size_t>(ray_he)].ray_dir;

            if (inside_or_on(po, box, tol)) {
                const auto hit = ray_box_intersection(po, dir, box);
                if (!hit.has_value()) {
                    diagram.remove_edge(ray_he);
                    continue;
                }
                const dcel::VertexId nv = find_or_add_boundary_vertex(*hit);
                diagram.set_target(ray_he, nv);
            } else {
                double tmin = 0.0;
                double tmax = std::numeric_limits<double>::infinity();
                if (!line_box_slab(po, dir, box, tmin, tmax) || tmin >= tmax) {
                    diagram.remove_edge(ray_he);
                    continue;
                }
                const geo::Point2 p0 =
                    clamp_to_box({po.x + tmin * dir.x, po.y + tmin * dir.y}, box);
                const geo::Point2 p1 =
                    clamp_to_box({po.x + tmax * dir.x, po.y + tmax * dir.y}, box);
                if (same_point(p0, p1, tol)) {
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
                diagram.half_edges()[static_cast<std::size_t>(h)].incident_face;
            const dcel::FaceId fr_id =
                diagram.half_edges()[static_cast<std::size_t>(t)].incident_face;
            if (fl_id < 0 || fr_id < 0) {
                diagram.remove_edge(h);
                continue;
            }
            const int si_l = faces[static_cast<std::size_t>(fl_id)].site_index;
            const int si_r = faces[static_cast<std::size_t>(fr_id)].site_index;
            const geo::Point2& fl = sites[static_cast<std::size_t>(si_l)];
            const geo::Point2& fr = sites[static_cast<std::size_t>(si_r)];
            const geo::Point2 mid{0.5 * (fl.x + fr.x), 0.5 * (fl.y + fr.y)};
            // Keep left face (fl) to the left of dir.
            const geo::Point2 dir{fl.y - fr.y, fr.x - fl.x};
            double tmin = -std::numeric_limits<double>::infinity();
            double tmax = std::numeric_limits<double>::infinity();
            if (!line_box_slab(mid, dir, box, tmin, tmax) || tmin >= tmax) {
                diagram.remove_edge(h);
                continue;
            }
            const geo::Point2 p0 = clamp_to_box({mid.x + tmin * dir.x, mid.y + tmin * dir.y}, box);
            const geo::Point2 p1 = clamp_to_box({mid.x + tmax * dir.x, mid.y + tmax * dir.y}, box);
            if (same_point(p0, p1, tol)) {
                diagram.remove_edge(h);
                continue;
            }
            const dcel::VertexId nu = find_or_add_boundary_vertex(p0);
            const dcel::VertexId nv = find_or_add_boundary_vertex(p1);
            diagram.set_origin(h, nu);
            diagram.set_target(h, nv);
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
        if (same_point(pa, pb, tol)) {
            continue;
        }
        const geo::Point2 mid{0.5 * (pa.x + pb.x), 0.5 * (pa.y + pb.y)};
        const dcel::FaceId owner = nearest_site_face(mid, sites, site_to_face);
        diagram.make_edge(a, b, owner, -1);
    }

    relink_face_cycles(diagram);
}

}  // namespace fortune::clip
