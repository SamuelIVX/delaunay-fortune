# Spec: Bowyer–Watson Incremental Delaunay Oracle

## Objective
Build a straightforward `O(n²)`-worst-case incremental Delaunay triangulator (Bowyer–Watson) whose
sole purpose is to be the **correctness oracle** for Fortune's sweepline. It must be simple enough
to be obviously correct and robust enough to survive degenerate input, because every later spec
diff-tests Fortune's output against this.

## Scope
- Package / Module: `delaunay-fortune` / `src/oracle/`
- Modifies:
  - `src/oracle/triangulation.hpp` (shared comparison format used by both algorithms)
  - `src/oracle/bowyer_watson.hpp`
  - `src/oracle/bowyer_watson.cpp`
  - `src/oracle/checks.hpp` (Delaunay/Euler validators reused by later specs)
  - `src/oracle/checks.cpp`
  - `test/bowyer_watson_test.cpp`
- Off-limits: `src/geo/**` (owned by `docs/specs/active/01-geometric-predicates.md`);
  `src/dcel/**` (owned by `docs/specs/active/03-dcel-half-edge.md`); `src/fortune/**` (owned by
  `docs/specs/active/04-fortune-sweepline-core.md`).

## Non-Goals
- Not `O(n log n)`, not fast, not sweepline. Performance is irrelevant except finishing on spec 08's
  baseline sizes.
- No Voronoi output and no DCEL — the oracle emits triangles only.
- No randomized insertion order or point-location acceleration; a plain super-triangle + linear
  cavity search is intentional for simplicity.

## Invariants
1. All combinatorial decisions route through `geo::orient2d` and `geo::incircle` (never raw
   floating-point determinants or epsilon tolerances).
2. Deduplication and cocircular tie-breaking import `geo::degeneracy::dedup` and
   `geo::degeneracy::sos_compare` directly — never redefined locally.
3. Every returned triangle `Tri{a, b, c}` is oriented counter-clockwise
   (`geo::orient2d(sites[a], sites[b], sites[c]) == Sign::Positive`).
4. No returned triangle references a super-triangle vertex.

## Requirements
1. WHEN `triangulate(sites)` is called with `n ≥ 3` non-all-collinear sites, THE SYSTEM SHALL return
   a triangulation whose triangles exactly cover the convex hull of the sites with no overlaps and
   no gaps.
2. WHEN a site is inserted, THE SYSTEM SHALL delete exactly the triangles whose circumcircle contains
   that site (the "cavity"), determined by `geo::incircle`, and SHALL re-triangulate the resulting
   star-shaped hole to the new site.
3. WHEN triangulation completes, THE SYSTEM SHALL remove all triangles incident to the three
   super-triangle vertices before returning.
4. WHEN the global Delaunay check runs on the output, THE SYSTEM SHALL confirm that no site lies
   strictly inside any triangle's circumcircle (`incircle <= 0` for every `(triangle, site)` pair).
5. WHEN a connected triangulation (`Status::Ok`) is checked against Euler's formula for a planar
   triangulation, THE SYSTEM SHALL satisfy `V − E + F = 2` (counting the outer face), verified by
   `checks::euler_holds`. Empty results (`TooFewPoints`, `AllCollinear`) are verified by status
   rather than the connected-mesh formula.
6. WHEN the input contains a regular grid, points on a common circle, collinear runs, or duplicate
   sites, THE SYSTEM SHALL produce a valid triangulation (or, for all-collinear input, report
   `Status::AllCollinear`) without crashing, looping, or emitting a non-planar mesh.
7. WHEN duplicate input sites are present, THE SYSTEM SHALL deduplicate them via
   `geo::degeneracy::dedup` before triangulating and report `duplicates_removed`.
8. WHEN cocircular sites make the triangulation non-unique, THE SYSTEM SHALL apply the shared
   `geo::degeneracy::cocircular_diagonal_uses_ac` (built on `sos_compare`, spec 01) so that the
   same input always yields the exact same diagonal as Fortune's (spec 05).
9. WHEN two `Triangulation` values are compared with `checks::same_triangulation(a, b)`, THE SYSTEM
   SHALL return `true` iff they contain the identical unordered set of undirected edges.
10. WHEN `n < 3` or all sites are collinear, THE SYSTEM SHALL return an empty triangulation and
    `Status::TooFewPoints` or `Status::AllCollinear` rather than throwing.

## Failure Modes & Edge Cases
1. WHEN `sites` has `0`, `1`, or `2` deduplicated points (including e.g. 5 copies of the same point),
   THE SYSTEM SHALL return `Status::TooFewPoints` with empty `tris` and accurate `duplicates_removed`.
2. WHEN all deduplicated sites are collinear (`orient2d == 0` for all triples), THE SYSTEM SHALL
   return `Status::AllCollinear` with empty `tris`.
3. WHEN a site lies exactly on a triangle's circumcircle (`incircle == 0`), THE SYSTEM SHALL resolve
   cavity membership deterministically via `geo::degeneracy::sos_compare` rather than skipping or
   randomly flipping edges.
4. WHEN a site lies exactly on a boundary edge of a cavity triangle, THE SYSTEM SHALL produce no
   zero-area (degenerate collinear) triangles in the final output.
5. WHEN sites lie outside the supported finite coordinate domain (`|x|, |y| > 1e75`), THE SYSTEM
   SHALL return `Status::UnsupportedOverflow` with empty `tris` rather than constructing a
   non-enclosing or overflowing super-triangle. Within the supported domain, the super-triangle
   vertices scale strictly outside the bounding box in finite `double`.

## Acceptance Criteria
1. All unit tests in `bowyer_watson_test` pass, including empty/too-few/all-collinear/duplicate
   cases.
2. `checks::delaunay_empty_circumcircles` and `checks::euler_holds` return `true` on random inputs
   and on every degenerate category tested (regular grid, cocircular ring, collinear run, duplicates).
3. Repeated runs on identical cocircular input produce identical `edge_set()` output.
4. `checks::same_triangulation` returns `true` for reordered/rotated triangle lists with identical
   undirected edges and `false` if any single edge differs.

## Design
```cpp
namespace oracle {

// Shared comparison format. Vertices index into the deduplicated site array.
struct Tri { int a, b, c; };                    // CCW, indices into sites
struct Triangulation {
    std::vector<geo::Point2> sites;             // deduplicated
    std::vector<Tri>         tris;
    std::set<std::pair<int,int>> edge_set() const;   // normalized (min,max)
};

using EdgeSet = std::set<std::pair<int,int>>;

struct BuildResult {
    Triangulation tri;
    int duplicates_removed = 0;
    enum class Status { Ok, TooFewPoints, AllCollinear, UnsupportedOverflow } status = Status::Ok;
};

BuildResult triangulate(std::vector<geo::Point2> sites);

namespace checks {
    bool delaunay_empty_circumcircles(const Triangulation&);   // R4
    bool euler_holds(const Triangulation&);                    // R5 (Status::Ok only)
    bool same_edge_set(const EdgeSet& a, const EdgeSet& b);    // R9 (direct edge-set equality)
    bool same_triangulation(const Triangulation& a,
                            const Triangulation& b);           // R9 (delegates to same_edge_set)
}

}  // namespace oracle
```

Algorithm (classic Bowyer–Watson):
1. Deduplicate via `geo::degeneracy::dedup`; return `TooFewPoints` / `AllCollinear` if applicable.
2. Build an enclosing super-triangle whose three vertices are **symbolic vertices at infinity**
   (evaluated by exact limit orientation / incircle predicates, as in Guibas–Stolfi / CGAL) — never
   merely a large finite bounding triangle — so no finite super-triangle vertex can suppress a real
   Delaunay triangle (e.g. near-collinear `(0,0), (1,0), (2, 1/128)`).
3. For each site `p`, find all cavity triangles where `incircle` places `p` inside (ties broken
   by `geo::degeneracy::sos_compare`), remove them, and fan new CCW triangles from `p` to each
   cavity boundary edge.
4. Remove triangles incident to any super-triangle vertex.

## Current State
- Spec 01 (`geo::Point2`, predicates, `geo::degeneracy`) is specified and ready to implement.
  `[assumed]` Falsified if spec 01 is not merged first; this spec cannot start before 01.
- No triangulation code exists. `[verified]` `src/oracle/` is empty.

## Tests
- `coversConvexHull_noOverlapNoGap_onRandom (R1)`
- `cavityIsExactlyCircumcircleContainingTriangles (R2)` — kill `<` vs `<=` on `incircle` sign.
- `superTriangleRemovedFromOutput (R3)`
- `globalEmptyCircumcircleHolds_onRandom (R4)` — kill mutant that drops one triangle from check.
- `eulerFormulaHolds_onRandom (R5)` — kill off-by-one (`V - E + F == 2` vs `1`).
- `survivesRegularGrid_cocircularRing_collinearRun_duplicates (R6)`
- `deduplicatesAndReportsCount (R7)`
- `cocircularInputIsDeterministic_sameOutputAcrossRuns (R8)`
- `sameTriangulationTrueForEdgeSetEqualInputs (R9)` — kill edge-normalization `(min, max)` mutant.
- `reportsAllCollinearAndTooFewPoints (R10)`

## Constraints
- Dependencies: `docs/specs/active/01-geometric-predicates.md` must merge first.
- Backward compatibility: `oracle::Triangulation` and `oracle::checks::*` are frozen once merged.
- Oracle Contract: implements **OC-2** (`README.md`).

## Context
- A. Bowyer (1981) and D. F. Watson (1981) — incremental Bowyer–Watson algorithm.
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 9 (Delaunay Triangulations).
- Jonathan Shewchuk, "Triangle" (1996) — engineering/robustness notes.
