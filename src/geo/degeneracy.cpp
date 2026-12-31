/**
 * @file degeneracy.cpp
 * @brief Implementation of shared dedup, SoS total order, and cocircular tie-breaking.
 */
#include "geo/degeneracy.hpp"

#include <cstdint>
#include <cstring>
#include <functional>
#include <unordered_set>

namespace geo::degeneracy {
namespace {

std::uint64_t double_bits_normalized(double v) {
    v = normalize_zero(v);
    std::uint64_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    return bits;
}

struct Point2Hash {
    std::size_t operator()(const Point2& p) const {
        std::uint64_t hx = double_bits_normalized(p.x);
        std::uint64_t hy = double_bits_normalized(p.y);
        // SplitMix64-style mixing so symmetric coordinates do not collide trivially.
        hx ^= hy + 0x9e3779b97f4a7c15ULL + (hx << 6) + (hx >> 2);
        return static_cast<std::size_t>(hx);
    }
};

}  // namespace

std::vector<Point2> dedup(std::vector<Point2> sites, int& removed_out) {
    removed_out = 0;
    if (sites.empty()) {
        return sites;
    }

    std::vector<Point2> out;
    out.reserve(sites.size());
    std::unordered_set<Point2, Point2Hash> seen;
    seen.reserve(sites.size());

    for (Point2 p : sites) {
        p.x = normalize_zero(p.x);
        p.y = normalize_zero(p.y);
        if (seen.insert(p).second) {
            out.push_back(p);
        } else {
            ++removed_out;
        }
    }
    return out;
}

int sos_compare(int site_i, int site_j, const std::vector<Point2>& sites) {
    if (site_i == site_j) {
        return 0;
    }
    const double xi = normalize_zero(sites[site_i].x);
    const double xj = normalize_zero(sites[site_j].x);
    if (xi < xj) {
        return -1;
    }
    if (xj < xi) {
        return 1;
    }
    const double yi = normalize_zero(sites[site_i].y);
    const double yj = normalize_zero(sites[site_j].y);
    if (yi < yj) {
        return -1;
    }
    if (yj < yi) {
        return 1;
    }
    return site_i < site_j ? -1 : 1;
}

bool cocircular_diagonal_uses_ac(int a, int b, int c, int d, const std::vector<Point2>& sites) {
    const int min_ac = sos_compare(a, c, sites) < 0 ? a : c;
    const int min_bd = sos_compare(b, d, sites) < 0 ? b : d;
    return sos_compare(min_ac, min_bd, sites) < 0;
}

}  // namespace geo::degeneracy
