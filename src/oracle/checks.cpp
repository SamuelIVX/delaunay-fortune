/**
 * @file checks.cpp
 * @brief Implementation of Delaunay, Euler, and edge-set validators (Spec 02).
 */
#include "oracle/checks.hpp"

#include "geo/predicates.hpp"

namespace oracle::checks {

bool delaunay_empty_circumcircles(const Triangulation& tri) {
    const int n = static_cast<int>(tri.sites.size());
    for (const Tri& t : tri.tris) {
        if (t.a < 0 || t.b < 0 || t.c < 0 || t.a >= n || t.b >= n || t.c >= n) {
            return false;
        }
        if (geo::orient2d(tri.sites[t.a], tri.sites[t.b], tri.sites[t.c]) != geo::Sign::Positive) {
            return false;
        }
        for (int i = 0; i < n; ++i) {
            if (i == t.a || i == t.b || i == t.c) {
                continue;
            }
            if (geo::incircle(tri.sites[t.a], tri.sites[t.b], tri.sites[t.c], tri.sites[i]) ==
                geo::Sign::Positive) {
                return false;
            }
        }
    }
    return true;
}

bool euler_holds(const Triangulation& tri) {
    if (tri.sites.size() < 3 || tri.tris.empty()) {
        return false;
    }
    const long long v = static_cast<long long>(tri.sites.size());
    const long long e = static_cast<long long>(tri.edge_set().size());
    const long long f = static_cast<long long>(tri.tris.size()) + 1;  // +1 for outer face
    return (v - e + f) == 2;
}

bool same_edge_set(const EdgeSet& a, const EdgeSet& b) {
    return a == b;
}

bool same_triangulation(const Triangulation& a, const Triangulation& b) {
    return same_edge_set(a.edge_set(), b.edge_set());
}

}  // namespace oracle::checks
