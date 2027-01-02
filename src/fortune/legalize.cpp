/**
 * @file legalize.cpp
 * @brief Implementation of post-sweep reconciliation, flat-storage Lawson legalization, and
 * linking.
 */
#include "fortune/legalize.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

#include "dcel/to_triangulation.hpp"
#include "geo/degeneracy.hpp"
#include "geo/predicates.hpp"

namespace fortune::legalize {
namespace {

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

// Flat open-addressed hash set of packed 64-bit canonical edge keys (linear probing + tombstones).
// Stores the exact same integer edge pairs as std::unordered_set with contiguous memory locality.
class FlatEdgeSet {
  public:
    static constexpr std::uint64_t kEmpty = ~std::uint64_t{0};
    static constexpr std::uint64_t kTomb = ~std::uint64_t{1};

    void reserve(std::size_t expected) {
        std::size_t cap = 16;
        while (cap < expected * 2) {
            cap <<= 1;
        }
        if (cap > slots_.size()) {
            rehash(cap);
        }
    }

    bool empty() const { return size_ == 0; }
    std::size_t size() const { return size_; }

    bool contains(std::uint64_t key) const {
        if (slots_.empty()) {
            return false;
        }
        const std::size_t mask = slots_.size() - 1;
        std::size_t i = hash(key) & mask;
        while (true) {
            const std::uint64_t s = slots_[i];
            if (s == key) {
                return true;
            }
            if (s == kEmpty) {
                return false;
            }
            i = (i + 1) & mask;
        }
    }

    bool insert(std::uint64_t key) {
        if (slots_.empty() || (size_ + tombs_ + 1) * 10 >= slots_.size() * 7) {
            rehash(slots_.empty()
                       ? 16
                       : (size_ * 2 >= slots_.size() ? slots_.size() * 2 : slots_.size()));
        }
        const std::size_t mask = slots_.size() - 1;
        std::size_t i = hash(key) & mask;
        std::size_t first_tomb = slots_.size();
        while (true) {
            const std::uint64_t s = slots_[i];
            if (s == key) {
                return false;
            }
            if (s == kTomb && first_tomb == slots_.size()) {
                first_tomb = i;
            } else if (s == kEmpty) {
                const std::size_t dst = (first_tomb < slots_.size()) ? first_tomb : i;
                if (slots_[dst] == kTomb) {
                    --tombs_;
                }
                slots_[dst] = key;
                ++size_;
                return true;
            }
            i = (i + 1) & mask;
        }
    }

    bool erase(std::uint64_t key) {
        if (slots_.empty()) {
            return false;
        }
        const std::size_t mask = slots_.size() - 1;
        std::size_t i = hash(key) & mask;
        while (true) {
            const std::uint64_t s = slots_[i];
            if (s == key) {
                slots_[i] = kTomb;
                --size_;
                ++tombs_;
                return true;
            }
            if (s == kEmpty) {
                return false;
            }
            i = (i + 1) & mask;
        }
    }

    template <typename Fn> void for_each(Fn&& fn) const {
        for (std::uint64_t s : slots_) {
            if (s != kEmpty && s != kTomb) {
                fn(s);
            }
        }
    }

  private:
    static std::size_t hash(std::uint64_t x) {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        x ^= x >> 33;
        return static_cast<std::size_t>(x);
    }

    void rehash(std::size_t new_cap) {
        std::vector<std::uint64_t> next(new_cap, kEmpty);
        const std::size_t mask = new_cap - 1;
        for (std::uint64_t s : slots_) {
            if (s != kEmpty && s != kTomb) {
                std::size_t i = hash(s) & mask;
                while (next[i] != kEmpty) {
                    i = (i + 1) & mask;
                }
                next[i] = s;
            }
        }
        slots_.swap(next);
        tombs_ = 0;
    }

    std::vector<std::uint64_t> slots_;
    std::size_t size_ = 0;
    std::size_t tombs_ = 0;
};

// Fixed-buffer inline adjacency list (avoids per-vertex heap allocation for typical degree <= 8).
struct SmallAdj {
    static constexpr int kInline = 8;
    int buf[kInline];
    int len = 0;
    std::vector<int> spill;

    std::size_t size() const { return static_cast<std::size_t>(len) + spill.size(); }

    void push_back(int v) {
        if (len < kInline) {
            buf[len++] = v;
        } else {
            spill.push_back(v);
        }
    }

    void erase_value(int v) {
        for (int i = 0; i < len; ++i) {
            if (buf[i] == v) {
                buf[i] = buf[--len];
                return;
            }
        }
        auto it = std::find(spill.begin(), spill.end(), v);
        if (it != spill.end()) {
            *it = spill.back();
            spill.pop_back();
        }
    }

    template <typename Fn> void for_each(Fn&& fn) const {
        for (int i = 0; i < len; ++i) {
            fn(buf[i]);
        }
        for (int v : spill) {
            fn(v);
        }
    }
};

}  // namespace

void reconcile_cocircular_diagonals(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                                    const std::vector<dcel::FaceId>& site_faces) {
    const auto& verts = diagram.vertices();
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();

    // 1. Collect unique incident site indices for every Voronoi vertex.
    std::vector<SmallAdj> vert_sites(verts.size());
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
                bool found = false;
                vs.for_each([&](int s) {
                    if (s == si) {
                        found = true;
                    }
                });
                if (!found) {
                    vs.push_back(si);
                }
            }
        }
    }

    // 2. Initialize union-find structure to cluster coinciding Voronoi vertices.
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

    // O(V log V) sliding (x, y) sweep with expiry min-heap.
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
            if (std::hypot(pi.x - pj.x, pi.y - pj.y) <= 1e-10 * scale) {
                if (vert_sites[i].size() >= 3 && vert_sites[j].size() > 0) {
                    int s_first[3] = {-1, -1, -1};
                    int cnt = 0;
                    vert_sites[i].for_each([&](int s) {
                        if (cnt < 3) {
                            s_first[cnt++] = s;
                        }
                    });
                    const int s0 = s_first[0];
                    const int s1 = s_first[1];
                    const int s2 = s_first[2];
                    bool checked = false;
                    vert_sites[j].for_each([&](int sj) {
                        if (checked || sj == s0 || sj == s1 || sj == s2) {
                            return;
                        }
                        const geo::Sign inc = geo::incircle(sites[static_cast<std::size_t>(s0)],
                                                            sites[static_cast<std::size_t>(s1)],
                                                            sites[static_cast<std::size_t>(s2)],
                                                            sites[static_cast<std::size_t>(sj)]);
                        if (inc == geo::Sign::Zero) {
                            unite(static_cast<int>(i), static_cast<int>(j));
                        }
                        checked = true;
                    });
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

    // 3. Index existing dual edges and active half-edges by canonical site pair.
    oracle::EdgeSet existing = dcel::to_triangulation::dual_edges(diagram);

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

    // 4. Gather per-cluster site sets and member vertex IDs for welding.
    std::map<int, std::pair<dcel::VertexId, std::set<int>>> clusters;
    std::map<int, std::vector<dcel::VertexId>> cluster_verts;
    for (std::size_t i = 0; i < verts.size(); ++i) {
        const int root = find(static_cast<int>(i));
        auto& entry = clusters[root];
        if (entry.second.empty()) {
            entry.first = static_cast<dcel::VertexId>(i);
        }
        vert_sites[i].for_each([&](int s) { entry.second.insert(s); });
        cluster_verts[root].push_back(static_cast<dcel::VertexId>(i));
    }

    std::vector<dcel::VertexId> weld_to(verts.size());
    for (std::size_t i = 0; i < verts.size(); ++i) {
        weld_to[i] = static_cast<dcel::VertexId>(i);
    }

    // 5. Canonicalize each verified cocircular cluster (k >= 4) to the minimum SoS rank fan.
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

        // Verify every site in the cluster is genuinely cocircular with the first three.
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

        // Allow only polygon boundary edges plus canonical fan diagonals from poly[0].
        const int u = poly[0];
        std::set<std::pair<int, int>> allowed;
        for (std::size_t k = 0; k < poly.size(); ++k) {
            const int a = std::min(poly[k], poly[(k + 1) % poly.size()]);
            const int b = std::max(poly[k], poly[(k + 1) % poly.size()]);
            allowed.emplace(a, b);
        }
        // Emit zero-length degenerate dual edges for the canonical fan diagonals.
        for (std::size_t k = 2; k + 1 < poly.size(); ++k) {
            const int v = poly[k];
            allowed.emplace(std::min(u, v), std::max(u, v));
        }

        // Remove any non-canonical diagonal half-edges within the cluster.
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

        // Emit zero-length degenerate dual edges for the canonical fan diagonals.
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

    // 6. Apply vertex welding onto active half-edges so replaced diagonals leave no gaps.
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

void repair_near_tied_edges(dcel::Dcel& diagram, const std::vector<geo::Point2>& sites,
                            const std::vector<dcel::FaceId>& site_faces) {
    const auto& verts = diagram.vertices();
    const auto& faces = diagram.faces();
    const dcel::HalfEdgeId init_he = static_cast<dcel::HalfEdgeId>(diagram.half_edges().size());
    const dcel::FaceId n_faces = static_cast<dcel::FaceId>(faces.size());
    const std::size_t n_sites = sites.size();

    std::vector<SmallAdj> adj(n_sites);
    FlatEdgeSet dual;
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
        if (dual.insert(key)) {
            adj[static_cast<std::size_t>(s1)].push_back(s2);
            adj[static_cast<std::size_t>(s2)].push_back(s1);
            worklist.push_back(key);
        }
    }
    if (dual.empty()) {
        return;
    }

    std::vector<int> cands;
    cands.reserve(8);
    auto find_opposite = [&](int a, int b, geo::Sign want_side) -> int {
        cands.clear();
        const bool use_a =
            adj[static_cast<std::size_t>(a)].size() <= adj[static_cast<std::size_t>(b)].size();
        const auto& scan = adj[static_cast<std::size_t>(use_a ? a : b)];
        const int other = use_a ? b : a;
        scan.for_each([&](int x) {
            if (x == other) {
                return;
            }
            if (!dual.contains(pack_edge(other, x))) {
                return;
            }
            const geo::Sign s = geo::orient2d(sites[static_cast<std::size_t>(a)],
                                              sites[static_cast<std::size_t>(b)],
                                              sites[static_cast<std::size_t>(x)]);
            if (s == want_side) {
                cands.push_back(x);
            }
        });
        if (cands.empty()) {
            return -1;
        }
        if (cands.size() == 1) {
            return cands[0];
        }
        int best = cands[0];
        const auto& pa = sites[static_cast<std::size_t>(a)];
        const auto& pb = sites[static_cast<std::size_t>(b)];
        for (std::size_t i = 1; i < cands.size(); ++i) {
            const int x = cands[i];
            const auto& px = sites[static_cast<std::size_t>(x)];
            const auto& pbest = sites[static_cast<std::size_t>(best)];
            const geo::Sign o1 = geo::orient2d(pb, pbest, px);
            const geo::Sign o2 = geo::orient2d(pbest, pa, px);
            if (o1 == want_side && o2 == want_side) {
                best = x;
            }
        }
        return best;
    };

    struct FlipRecord {
        int a;
        int b;
        int c;
        int d;
    };
    FlatEdgeSet orig_dual;
    std::vector<FlipRecord> flip_records;
    const std::size_t max_flips = dual.size() * 16 + 64;
    std::size_t flips = 0;

    for (std::size_t wi = 0; wi < worklist.size() && flips < max_flips; ++wi) {
        const std::uint64_t e = worklist[wi];
        if (!dual.contains(e)) {
            continue;
        }
        const auto [a, b] = unpack_edge(e);
        const int c = find_opposite(a, b, geo::Sign::Positive);
        const int d = find_opposite(a, b, geo::Sign::Negative);
        if (c < 0 || d < 0 || c == d) {
            continue;
        }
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
        if (dual.contains(ne)) {
            continue;
        }

        if (flips == 0) {
            orig_dual = dual;
        }
        flip_records.push_back({a, b, c, d});

        dual.erase(e);
        adj[static_cast<std::size_t>(a)].erase_value(b);
        adj[static_cast<std::size_t>(b)].erase_value(a);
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

    // Fast geometric reconstruction for a single isolated non-cocircular long-edge flip:
    // Old endpoints: vc touches {a, b, c}, vd touches {a, b, d}.
    // New endpoints: va = cc(a, d, c) touches {a, c, d}, vb = cc(b, c, d) touches {b, c, d}.
    // Rewire the two swapped quad boundary edges ((c, b) from vc->vb, (a, d) from vd->va)
    // so every surviving edge remains on its exact site-pair bisector and face cycles stay closed.
    if (flip_records.size() == 1) {
        const auto& fr = flip_records[0];
        const auto it = edges_by_pair.find(pack_edge(fr.a, fr.b));
        const auto it_cb = edges_by_pair.find(pack_edge(fr.c, fr.b));
        const auto it_ad = edges_by_pair.find(pack_edge(fr.a, fr.d));
        if (it != edges_by_pair.end() && it->second.size() == 1 && it_cb != edges_by_pair.end() &&
            it_cb->second.size() == 1 && it_ad != edges_by_pair.end() &&
            it_ad->second.size() == 1) {
            const dcel::HalfEdgeId h = it->second[0];
            const dcel::HalfEdgeId h_cb = it_cb->second[0];
            const dcel::HalfEdgeId h_ad = it_ad->second[0];
            const dcel::VertexId u = diagram.origin(h);
            const dcel::VertexId v = diagram.target(h);
            if (u >= 0 && v >= 0 && u != v) {
                const auto& pa = sites[static_cast<std::size_t>(fr.a)];
                const auto& pb = sites[static_cast<std::size_t>(fr.b)];
                const auto& pc = sites[static_cast<std::size_t>(fr.c)];
                const auto& pd = sites[static_cast<std::size_t>(fr.d)];
                const auto cc_a = geo::circumcenter(pa, pd, pc);
                const auto cc_b = geo::circumcenter(pb, pc, pd);
                if (cc_a.has_value() && cc_b.has_value()) {
                    const bool cb_has_u = (diagram.origin(h_cb) == u || diagram.target(h_cb) == u);
                    const bool cb_has_v = (diagram.origin(h_cb) == v || diagram.target(h_cb) == v);
                    const bool ad_has_u = (diagram.origin(h_ad) == u || diagram.target(h_ad) == u);
                    const bool ad_has_v = (diagram.origin(h_ad) == v || diagram.target(h_ad) == v);
                    if ((cb_has_u && ad_has_v && !cb_has_v && !ad_has_u) ||
                        (cb_has_v && ad_has_u && !cb_has_u && !ad_has_v)) {
                        const dcel::VertexId vc = cb_has_u ? u : v;
                        const dcel::VertexId vd = cb_has_u ? v : u;
                        // Rewire (c, b): vc -> vd (new vb), and (a, d): vd -> vc (new va).
                        if (diagram.origin(h_cb) == vc) {
                            diagram.set_origin(h_cb, vd);
                        } else {
                            diagram.set_target(h_cb, vd);
                        }
                        if (diagram.origin(h_ad) == vd) {
                            diagram.set_origin(h_ad, vc);
                        } else {
                            diagram.set_target(h_ad, vc);
                        }
                        diagram.set_vertex_pos(vc, *cc_a);
                        diagram.set_vertex_pos(vd, *cc_b);
                        diagram.remove_edge(h);
                        diagram.make_edge(vc, vd, site_faces[static_cast<std::size_t>(fr.c)],
                                          site_faces[static_cast<std::size_t>(fr.d)]);
                        return;
                    }
                }
            }
        }
    }

    // Fallback for coincident/cocircular flips and cascading multi-flip chains:
    // weld finite endpoints of removed edges so surrounding Voronoi face cycles stay closed.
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
    orig_dual.for_each([&](std::uint64_t e) {
        if (dual.contains(e)) {
            return;
        }
        const auto it = edges_by_pair.find(e);
        if (it == edges_by_pair.end()) {
            return;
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
    });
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
    dual.for_each([&](std::uint64_t e) {
        if (orig_dual.contains(e)) {
            return;
        }
        const auto [s1, s2] = unpack_edge(e);
        diagram.make_edge(anchor, anchor, site_faces[static_cast<std::size_t>(s1)],
                          site_faces[static_cast<std::size_t>(s2)]);
    });
}

void link_face_cycles(dcel::Dcel& diagram) {
    const auto& hedges = diagram.half_edges();
    const auto& faces = diagram.faces();

    std::vector<std::vector<dcel::HalfEdgeId>> buckets(faces.size());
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

}  // namespace fortune::legalize
