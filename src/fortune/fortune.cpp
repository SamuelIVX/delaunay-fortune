/**
 * @file fortune.cpp
 * @brief Implementation of Fortune's sweepline core (Spec 04, happy path + lazy invalidation hook).
 */
#include "fortune/fortune.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "fortune/event_queue.hpp"
#include "fortune/legalize.hpp"
#include "geo/degeneracy.hpp"
#include "geo/predicates.hpp"

namespace fortune {
namespace {

constexpr double kMaxSupportedCoord = 1e75;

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

// Compute a per-axis shift offset when sites occupy a small box far from the origin
// (e.g., 1e15 + [0, 1]). Under Sterbenz's lemma, subtracting an anchor within the same
// octave is bit-exact in IEEE-754 double and prevents sweep-coordinate cancellation.
double compute_axis_shift(double lo, double hi) {
    const double span = hi - lo;
    const double mag = std::max(std::fabs(lo), std::fabs(hi));
    if (span <= 0.0 || mag <= 8.0 * span || !std::isfinite(lo) || !std::isfinite(hi)) {
        return 0.0;
    }
    const double mid = lo + 0.5 * span;
    if (mid > 0.0 && lo >= 0.5 * mid && hi <= 2.0 * mid) {
        return mid;
    }
    if (mid < 0.0 && lo >= 2.0 * mid && hi <= 0.5 * mid) {
        return mid;
    }
    return 0.0;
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

    // 3b. Apply an exact Sterbenz coordinate shift when points lie far from (0, 0).
    // Disable shifting if a snapshot callback expects world-space sweep_y / arc coordinates.
    double ox = 0.0;
    double oy = 0.0;
    const std::vector<geo::Point2>* work_sites = &unique;
    std::vector<geo::Point2> shifted;
    if (!on_snapshot) {
        double xmin = unique[0].x;
        double xmax = unique[0].x;
        double ymin = unique[0].y;
        double ymax = unique[0].y;
        for (const auto& p : unique) {
            xmin = std::min(xmin, p.x);
            xmax = std::max(xmax, p.x);
            ymin = std::min(ymin, p.y);
            ymax = std::max(ymax, p.y);
        }
        ox = compute_axis_shift(xmin, xmax);
        oy = compute_axis_shift(ymin, ymax);
        if (ox != 0.0 || oy != 0.0) {
            shifted.reserve(static_cast<std::size_t>(n));
            for (const auto& p : unique) {
                shifted.push_back(geo::Point2{p.x - ox, p.y - oy});
            }
            work_sites = &shifted;
        }
    }
    const std::vector<geo::Point2>& pts = *work_sites;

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
        se.point = pts[static_cast<std::size_t>(i)];
        se.site_index = i;
        queue.push(se);
    }

    BeachLine bl(pts, mode);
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

            if (!check_circle_event(al, sweep_y, pts, bl, queue) ||
                !check_circle_event(ar, sweep_y, pts, bl, queue)) {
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
            const int si_l = bl.arc(left_id).site_index;
            const int si_r = bl.arc(right_id).site_index;
            const geo::Point2 dir = ray_direction(pts[static_cast<std::size_t>(si_l)],
                                                  pts[static_cast<std::size_t>(si_r)]);
            const dcel::FaceId fl_id = site_faces[static_cast<std::size_t>(si_l)];
            const dcel::FaceId fr_id = site_faces[static_cast<std::size_t>(si_r)];
            const dcel::HalfEdgeId new_e =
                res.diagram.twin(res.diagram.make_ray(vid, dir, fr_id, fl_id));

            invalidate_circle_event(left_id, bl);
            invalidate_circle_event(right_id, bl);
            bl.remove(mid_id);

            bl.arc(left_id).right_edge = new_e;
            bl.arc(right_id).left_edge = res.diagram.twin(new_e);

            if (!check_circle_event(left_id, sweep_y, pts, bl, queue) ||
                !check_circle_event(right_id, sweep_y, pts, bl, queue)) {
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
                const auto& fl = pts[static_cast<std::size_t>(si_l)];
                const auto& fr = pts[static_cast<std::size_t>(si_r)];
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

    // 7. Reconcile cocircular polygons and repair rare 1-ULP tie-break inversions.
    legalize::reconcile_cocircular_diagonals(res.diagram, pts, site_faces);
    legalize::repair_near_tied_edges(res.diagram, pts, site_faces);

    // 8. Link consecutive incident half-edges around each face by matching vertex IDs.
    legalize::link_face_cycles(res.diagram);

    // 9. Restore world-space vertex positions if a Sterbenz shift was applied.
    if (ox != 0.0 || oy != 0.0) {
        const auto& verts = res.diagram.vertices();
        for (dcel::VertexId v = 0; v < static_cast<dcel::VertexId>(verts.size()); ++v) {
            const auto& p = verts[static_cast<std::size_t>(v)].pos;
            res.diagram.set_vertex_pos(v, geo::Point2{p.x + ox, p.y + oy});
        }
    }

    return res;
}

}  // namespace fortune
