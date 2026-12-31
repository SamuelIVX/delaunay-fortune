/**
 * @file fortune.cpp
 * @brief Implementation of Fortune's sweepline core (Spec 04, happy path + lazy invalidation hook).
 */
#include "fortune/fortune.hpp"

#include <cmath>
#include <unordered_map>
#include <vector>

#include "fortune/event_queue.hpp"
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

// Orient every finite Voronoi segment CCW around its left site (which simultaneously orients
// its twin CCW around the right site), then link consecutive incident half-edges per face.
void link_face_cycles(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites) {
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();
    const auto& verts = diagram.vertices();

    // 1. Canonical CCW orientation for every active finite edge AND ray pair.
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        const dcel::HalfEdgeId tw = diagram.twin(h);
        if (tw == -1 || h > tw || !diagram.is_active(h)) {
            continue;
        }
        const dcel::VertexId u = diagram.origin(h);
        const dcel::VertexId v = diagram.target(h);
        const dcel::FaceId fl = hedges[static_cast<std::size_t>(h)].incident_face;
        const dcel::FaceId fr = hedges[static_cast<std::size_t>(tw)].incident_face;
        if (fl < 0 || fl >= static_cast<dcel::FaceId>(faces.size()) || fr < 0 ||
            fr >= static_cast<dcel::FaceId>(faces.size())) {
            continue;
        }
        const int sil = faces[static_cast<std::size_t>(fl)].site_index;
        const int sir = faces[static_cast<std::size_t>(fr)].site_index;
        if (sil < 0 || sil >= static_cast<int>(sites.size()) || sir < 0 ||
            sir >= static_cast<int>(sites.size())) {
            continue;
        }
        const geo::Point2& sl = sites[static_cast<std::size_t>(sil)];
        const geo::Point2& sr = sites[static_cast<std::size_t>(sir)];

        if (u != -1 && v != -1) {
            const geo::Point2& pu = verts[static_cast<std::size_t>(u)].pos;
            const geo::Point2& pv = verts[static_cast<std::size_t>(v)].pos;
            if (geo::orient2d(sl, pu, pv) == geo::Sign::Negative) {
                diagram.set_origin(h, v);
                diagram.set_target(h, u);
            }
        } else if (u != -1 || v != -1) {
            // Exactly one finite endpoint (ray): find outward unit-ish direction perpendicular to
            // (sl -> sr). If outgoing half-edge has site `s_left` on its RIGHT, swap endpoints.
            const dcel::HalfEdgeId out_he = (u != -1) ? h : tw;
            const dcel::HalfEdgeId in_he = (u != -1) ? tw : h;
            const geo::Point2& s_left = (u != -1) ? sl : sr;
            const geo::Point2& dir = hedges[static_cast<std::size_t>(out_he)].ray_dir;
            const geo::Point2& pv = verts[static_cast<std::size_t>(diagram.origin(out_he))].pos;
            const geo::Point2 ahead{pv.x + dir.x, pv.y + dir.y};
            if (geo::orient2d(s_left, pv, ahead) == geo::Sign::Negative) {
                const dcel::VertexId vid = diagram.origin(out_he);
                diagram.set_origin(out_he, -1);
                diagram.set_origin(in_he, vid);
                diagram.set_ray_dir(in_he, dir);
                diagram.set_ray_dir(out_he, geo::Point2{-dir.x, -dir.y});
            }
        }
    }

    // 2. Bucket active half-edges by incident face and link matching endpoints in CCW order.
    std::vector<std::vector<dcel::HalfEdgeId>> buckets(faces.size());
    for (dcel::HalfEdgeId h = 0; h < static_cast<dcel::HalfEdgeId>(hedges.size()); ++h) {
        if (!diagram.is_active(h)) {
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
        // Ensure every ray incident to a finite segment matches its endpoint polarity
        // (incoming finite segment -> outgoing ray; outgoing finite segment -> incoming ray).
        for (dcel::HalfEdgeId h : list) {
            if (!diagram.half_edges()[static_cast<std::size_t>(h)].is_ray) {
                continue;
            }
            const dcel::HalfEdgeId tw = diagram.twin(h);
            const dcel::VertexId u = diagram.origin(h);
            const dcel::VertexId v = diagram.target(h);
            if (u == -1 && v != -1) {
                // Incoming ray into `v`: if a finite edge on this face also ends at `v`, swap.
                bool finite_ends_at_v = false;
                for (dcel::HalfEdgeId other : list) {
                    if (other != h &&
                        !diagram.half_edges()[static_cast<std::size_t>(other)].is_ray &&
                        diagram.target(other) == v) {
                        finite_ends_at_v = true;
                        break;
                    }
                }
                if (finite_ends_at_v && tw != -1) {
                    const geo::Point2 d_h =
                        diagram.half_edges()[static_cast<std::size_t>(h)].ray_dir;
                    diagram.set_origin(tw, -1);
                    diagram.set_origin(h, v);
                    diagram.set_ray_dir(h, geo::Point2{-d_h.x, -d_h.y});
                    diagram.set_ray_dir(tw, d_h);
                }
            }
        }

        // Link edges directly by matching finite vertex IDs (exact for any cell aspect ratio).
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

    // 4. Allocate one DCEL face per deduplicated site.
    std::vector<dcel::FaceId> site_faces(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        site_faces[static_cast<std::size_t>(i)] = res.diagram.add_face(i);
    }

    // 5. Seed event queue with all site events.
    EventQueue queue;
    for (int i = 0; i < n; ++i) {
        Event se;
        se.kind = Event::Kind::Site;
        se.point = unique[static_cast<std::size_t>(i)];
        se.site_index = i;
        queue.push(se);
    }

    BeachLine bl(unique, mode);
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
            // If an initial top-site ray (origin == -1, target == -1) gets its origin here,
            // its remaining open end extends upward (flip provisional (0,-1) ray_dir).
            auto attach_vertex = [&](dcel::HalfEdgeId e_id) {
                if (e_id == -1) {
                    return;
                }
                if (res.diagram.origin(e_id) == -1) {
                    const bool was_unanchored_ray =
                        res.diagram.half_edges()[static_cast<std::size_t>(e_id)].is_ray &&
                        res.diagram.target(e_id) == -1;
                    res.diagram.set_origin(e_id, vid);
                    if (was_unanchored_ray) {
                        const geo::Point2 cur_dir =
                            res.diagram.half_edges()[static_cast<std::size_t>(e_id)].ray_dir;
                        res.diagram.set_ray_dir(e_id, geo::Point2{-cur_dir.x, -cur_dir.y});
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
            const geo::Point2 dir = ray_direction(unique[static_cast<std::size_t>(si_l)],
                                                  unique[static_cast<std::size_t>(si_r)]);
            const dcel::FaceId fl_id = site_faces[static_cast<std::size_t>(si_l)];
            const dcel::FaceId fr_id = site_faces[static_cast<std::size_t>(si_r)];
            const dcel::HalfEdgeId new_e = res.diagram.make_ray(vid, dir, fl_id, fr_id);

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
                const dcel::FaceId h_face =
                    res.diagram.half_edges()[static_cast<std::size_t>(h)].incident_face;
                const bool h_is_left = (h_face == site_faces[static_cast<std::size_t>(si_l)]);
                const geo::Point2 h_dir = h_is_left ? dir : geo::Point2{-dir.x, -dir.y};
                res.diagram.set_ray_dir(h, h_dir);
                if (tw != -1) {
                    res.diagram.set_ray_dir(tw, geo::Point2{-h_dir.x, -h_dir.y});
                }
            }
        }
        cur = nxt;
    }

    // 7. Orient finite edges CCW around incident faces and link boundary cycles.
    link_face_cycles(res.diagram, unique);

    return res;
}

}  // namespace fortune
