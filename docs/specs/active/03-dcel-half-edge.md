# Spec: DCEL / Half-Edge Output Structure

## Objective
Implement the doubly-connected edge list (half-edge) that Fortune's sweep emits into: the data
structure that stores the Voronoi diagram and lets you walk any cell boundary, hop to a neighbor via
`twin`, and enumerate faces/edges/vertices in `O(1)` per step. Include a topology validator and a
lossless conversion to the shared `oracle::Triangulation` edge set so the sweep's output can be
diffed against the oracle.

## Scope
- Package / Module: `delaunay-fortune` / `src/dcel/`
- Modifies:
  - `src/dcel/dcel.hpp`
  - `src/dcel/dcel.cpp`
  - `src/dcel/validate.hpp`
  - `src/dcel/validate.cpp`
  - `src/dcel/to_triangulation.hpp`
  - `src/dcel/to_triangulation.cpp`
  - `test/dcel_test.cpp`
- Off-limits: `src/geo/**` (owned by `docs/specs/active/01-geometric-predicates.md`);
  `src/oracle/**` (owned by `docs/specs/active/02-bowyer-watson-oracle.md`);
  `src/fortune/**` (owned by `docs/specs/active/04-fortune-sweepline-core.md`).

## Non-Goals
- No sweepline logic, no events, no beach line.
- No geometric construction of Voronoi vertices (spec 04 computes them).
- No clipping of unbounded edges (spec 06); rays are represented as `is_ray = true` with null target.

## Invariants
1. For every allocated half-edge `h`, `twin(twin(h)) == h`.
2. Handles (`HalfEdgeId`, `VertexId`, `FaceId`) are integer indices into contiguous
   `std::vector` storage with `-1` meaning "none" — never raw pointers.
3. For every half-edge `h`, `origin(twin(h)) == target(h)`.
4. `dual_edges` must treat every Voronoi edge with **both incident faces defined** as dual to a
   Delaunay edge — including unbounded rays (dual to convex-hull edges) and zero-length degenerate
   diagonal edges emitted for cocircular sites (spec 05).

## Requirements
1. WHEN an undirected edge is created via `make_edge(u, v, left, right)`, THE SYSTEM SHALL allocate
   exactly two oppositely-directed half-edges that are each other's `twin`, with `twin(twin(h)) == h`.
2. WHEN a bounded face's boundary is traversed by following `next`, THE SYSTEM SHALL return to the
   starting half-edge in finite steps, with every half-edge reporting the same `incident_face`.
3. WHEN `origin(h)` and `target(h)` are queried, THE SYSTEM SHALL satisfy `origin(twin(h)) == target(h)`.
4. WHEN `outgoing(vertex)` is iterated, THE SYSTEM SHALL enumerate every half-edge whose origin is
   that vertex exactly once, in rotational order around the vertex.
5. WHEN a half-edge represents an unbounded Voronoi edge, THE SYSTEM SHALL permit its target vertex
   to be `-1` (null), mark it `is_ray = true`, and store its non-zero outward direction vector in
   `ray_dir` so clipping (spec 06) can intersect the ray against any box without needing external
   site coordinates.
6. WHEN `validate::check(dcel)` runs, THE SYSTEM SHALL verify (a) twin-of-twin identity, (b) closed
   cycles for every bounded face, (c) `origin`/`target` consistency across twins, and (d) Euler's
   formula `V − E + F = 2` over the bounded portion, returning a `Report` naming the first violation.
7. WHEN `to_triangulation::dual_edges(voronoi_dcel)` is called, THE SYSTEM SHALL emit normalized
   `(min, max)` site-index pairs for every Voronoi edge (bounded segment OR unbounded ray) whose
   two incident faces are both defined (`>= 0`).
8. WHEN a small known diagram is built by hand, THE SYSTEM SHALL allow cell-walk and neighbor-hop
   iterators to enumerate all faces and edges with no duplicates and no omissions.
9. WHEN a point set is triangulated by the oracle and represented as a Voronoi DCEL, THE SYSTEM SHALL
   yield `to_triangulation::dual_edges` equal to the oracle's `edge_set()`.
10. WHEN `Dcel` is copied, THE SYSTEM SHALL preserve all topology and handles without dangling
    references.

## Failure Modes & Edge Cases
1. WHEN `validate::check` encounters a broken twin pointer, open face cycle, mismatched
   `incident_face`, or Euler violation, THE SYSTEM SHALL return `ok = false` with a descriptive
   `first_violation` string rather than looping infinitely (cycle walks must bound step count).
2. WHEN `Dcel` is empty (0 vertices, 0 edges, 0 faces), THE SYSTEM SHALL handle validation and
   `dual_edges` (returning an empty set) cleanly without out-of-bounds access.
3. WHEN a Voronoi edge has only one defined incident face (e.g., an outer box-boundary edge after
   spec 06 clipping), `dual_edges` SHALL skip it rather than emitting `-1`.
4. WHEN a ray edge (`target == -1`, `is_ray == true`) separates two hull sites, `dual_edges` SHALL
   still include `(min(s1, s2), max(s1, s2))`.

## Acceptance Criteria
1. All unit tests in `dcel_test` pass, including corrupted-DCEL detection and ray-edge duality.
2. Hand-built 4-point general-position Voronoi DCEL passes `validate::check` and produces all
   convex-hull edges in `dual_edges`.
3. Cross-check against spec 02 oracle produces identical `edge_set()`.
4. Copying a `Dcel` by value yields identical `validate::check` and `dual_edges` results.

## Design
```cpp
namespace dcel {

using HalfEdgeId = int;   // index; -1 == none
using VertexId   = int;   // -1 == none (ray endpoint)
using FaceId     = int;   // one face per Voronoi cell == one Delaunay site

struct Vertex   { geo::Point2 pos; HalfEdgeId an_outgoing = -1; };
struct HalfEdge {
    VertexId    origin        = -1;
    HalfEdgeId  twin          = -1;
    HalfEdgeId  next          = -1;   // CCW around incident_face
    HalfEdgeId  prev          = -1;
    FaceId      incident_face = -1;   // the Voronoi cell (site) to the left
    bool        is_ray        = false;// unbounded: target (origin of twin) is null
    bool        active        = true; // false after remove_edge() tombstone
    geo::Point2 ray_dir       = {0.0, 0.0}; // non-zero outward direction when is_ray == true
};
struct Face     { int site_index = -1; HalfEdgeId a_boundary = -1; };

class Dcel {
public:
    VertexId   add_vertex(const geo::Point2& p);
    HalfEdgeId make_edge(VertexId u, VertexId v, FaceId left, FaceId right);
    HalfEdgeId make_ray(VertexId u, const geo::Point2& dir, FaceId left, FaceId right);
    void       set_origin(HalfEdgeId h, VertexId v);
    void       set_target(HalfEdgeId h, VertexId v);
    void       set_ray_dir(HalfEdgeId h, const geo::Point2& dir);
    void       remove_edge(HalfEdgeId h);   // tombstones h and twin(h) without invalidating IDs
    bool       is_active(HalfEdgeId h) const;
    void       link_next(HalfEdgeId a, HalfEdgeId b);
    FaceId     add_face(int site_index);

    HalfEdgeId twin(HalfEdgeId h)   const;
    VertexId   origin(HalfEdgeId h) const;
    VertexId   target(HalfEdgeId h) const;

    struct FaceWalk;
    struct VertexRing;
    FaceWalk   face_cycle(FaceId f)  const;
    VertexRing outgoing(VertexId v)  const;

    const std::vector<Vertex>&   vertices()   const;
    const std::vector<HalfEdge>& half_edges() const;
    const std::vector<Face>&     faces()      const;
};

}  // namespace dcel

namespace dcel::validate {
struct Report { bool ok; std::string first_violation; int v=0,e=0,f=0; };
Report check(const Dcel&);
}

namespace dcel::to_triangulation {
std::set<std::pair<int,int>> dual_edges(const Dcel& voronoi);
}
```

## Current State
- Specs 01 and 02 are specified. `[assumed]` Falsified if `geo::Point2` or `oracle::Triangulation`
  are missing; this spec depends on both.
- No DCEL code exists. `[verified]` `src/dcel/` is empty.

## Tests
- `twinOfTwinIsSelf_forEveryHalfEdge (R1)`
- `boundedFaceCycleClosesAndSharesIncidentFace (R2)`
- `originTargetConsistentAcrossTwins (R3)`
- `outgoingRingEnumeratesEachEdgeOnce (R4)`
- `rayHalfEdgeAllowedWithNullTarget_validatorTolerant (R5)`
- `validatorReportsFirstViolation_onCorruptedDcel (R6)` — inject twin, cycle, and Euler faults.
- `dualEdgesMatchesEdgeSetFormat (R7)` — kill mutant that skips `is_ray` edges or emits `-1`.
- `dualIncludesAllConvexHullEdges_4pointsGeneralPosition (R7)`
- `handBuiltDiagramWalksAllFacesAndEdges_noDup (R8)`
- `voronoiDualEqualsOracleTriangulation_onRandom (R9)`
- `handlesAreIndicesNotPointers_structureIsCopyable (R10)`

## Constraints
- Dependencies: `docs/specs/active/01-geometric-predicates.md`, `docs/specs/active/02-bowyer-watson-oracle.md`.
- Backward compatibility: `dcel::Dcel`, `is_ray`/null-target convention, and `dual_edges` are frozen
  once merged; spec 06 calls existing mutation methods only.
- Oracle Contract: feeds **OC-3** (`README.md`).

## Context
- Guibas & Stolfi, "Primitives for the Manipulation of General Subdivisions and the Computation of
  Voronoi Diagrams," *ACM TOG* 4(2), 1985.
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 2 & Ch. 7.
