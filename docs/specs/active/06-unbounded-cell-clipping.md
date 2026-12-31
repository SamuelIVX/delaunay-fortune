# Spec: Unbounded Voronoi Cell Clipping

## Objective
Convert the half-infinite Voronoi edges produced by hull sites into finite segments by clipping the
diagram to an axis-aligned bounding box, producing a finite, renderable, topologically valid DCEL
whose boundary cells are closed along the box.

## Scope
- Package / Module: `delaunay-fortune` / `src/fortune/`
- Modifies:
  - Creates: `src/fortune/clip.hpp`, `src/fortune/clip.cpp`, `test/clip_test.cpp`
  - Calls existing `dcel::Dcel` mutation methods only (no new declarations in `src/dcel/dcel.hpp`)
- Off-limits: `src/geo/**` (`01`), `src/oracle/**` (`02`), `src/dcel/dcel.hpp` (`03`), and sweep
  core files `fortune.cpp`, `beachline.cpp`, `event_queue.cpp`, `breakpoint.cpp` (`04`/`05`).
  Rendering is owned by `docs/specs/active/07-visualization.md`.

## Non-Goals
- No change to the Delaunay dual triangulation.
- No general polygon-clipping library; purpose-built ray/segment-vs-box clip only.
- No adaptive box-sizing heuristics beyond the margin rule (R1).

## Invariants
1. Clipping is a strict post-pass: it never modifies how the sweep runs.
2. When using the vertex-enclosing box returned by `bounding_box(sites, diagram)`, the Delaunay
   dual (`dcel::to_triangulation::dual_edges`) before and after clipping is identical to the
   oracle's `edge_set()` (OC-3). Tight caller-supplied boxes that drop exterior edges preserve only
   subset adjacency.
3. No `is_ray` half-edge remains unresolved (null target) after `clip_to_box`.

## Requirements
1. WHEN `bounding_box(sites, diagram, frac, min_abs)` is invoked, THE SYSTEM SHALL enclose all
   input sites **and** all finite Voronoi vertices / ray origins from `diagram`, expanded by at
   least 10% of the larger dimension (and `min_abs = 1.0`), so no finite Voronoi vertex or ray
   origin lies outside the box (including near-collinear cases like `(0,0),(2,0),(1,0.001)`). If
   expanding by the margin overflows finite `double` (e.g. `(0,0),(1,0),(2, 17*2^-1028)`),
   `bounding_box` SHALL return `std::nullopt` so callers report `Status::UnsupportedOverflow`
   explicitly outside OC-3's post-clip check (pre-clip dual check still applies).
2. WHEN an `is_ray` half-edge crosses the box boundary, THE SYSTEM SHALL intersect using its stored
   `HalfEdge::ray_dir` (spec 03), create a boundary vertex, and set it as the ray's target.
3. WHEN a finite Voronoi edge has an endpoint outside a caller-supplied tight box, THE SYSTEM SHALL
   clip it to the box using Liang–Barsky and replace the exterior endpoint with the intersection
   vertex.
4. WHEN a Voronoi edge lies entirely outside a caller-supplied tight box, THE SYSTEM SHALL remove it
   from the clipped geometric boundary without corrupting incident cells' remaining boundaries.
   (When using `bounding_box(sites, diagram)` from R1, every finite vertex and ray origin sits
   strictly inside the box so no dual edge is discarded and OC-3 holds post-clip as well as
   pre-clip.)
5. WHEN a cell's boundary exits one box edge and re-enters on another, THE SYSTEM SHALL insert the
   intervening box corner vertices to close the cell boundary.
6. WHEN clipping completes, THE SYSTEM SHALL pass `dcel::validate::check` including Euler's formula
   over the fully bounded diagram.
7. WHEN a box corner falls inside a single Voronoi cell, THE SYSTEM SHALL assign that corner to the
   nearest site's cell boundary.
8. WHEN clipping uses a finite vertex-enclosing box returned by `bounding_box(sites, diagram)` on a
   `Status::Ok`, non-all-collinear input with `n >= 3` deduplicated sites (the OC-3 domain), THE
   SYSTEM SHALL preserve the Delaunay dual edge-for-edge against
   `oracle::triangulate(sites).tri.edge_set()`. Degenerate `n < 3` inputs (e.g., two-site bisector
   diagrams) and tight caller-supplied boxes are validated for geometric closure only.
9. WHEN a single isolated cluster or whole-box cell is clipped, THE SYSTEM SHALL produce a valid
   closed diagram with no dangling rays and no `NaN` intersections.
10. WHEN a ray is parallel to a box edge or passes through a box corner, THE SYSTEM SHALL resolve
    the intersection deterministically with no zero-length or duplicate boundary edges.

## Failure Modes & Edge Cases
1. WHEN a ray direction vector is zero or axis-aligned (`dx == 0` or `dy == 0`), `ray_box_intersection`
   SHALL avoid division by zero and return the exact hit (or `std::nullopt` if disjoint).
2. WHEN a segment lies strictly on a box edge or touches only a corner, `clip_segment` SHALL handle
   it deterministically without emitting zero-length degenerate edges.
3. WHEN all finite Voronoi vertices lie inside the expanded box, no interior vertex SHALL be shifted
   or removed.
4. WHEN `sites` has zero span (e.g., clustered near a point), `bounding_box` SHALL still expand by
   `min_abs` (default `1.0`).

## Acceptance Criteria
1. All unit tests in `clip_test` pass, covering parallel rays, corner hits, and exterior segments.
2. `dcel::validate::check` returns `ok = true` (including Euler) on clipped random and degenerate
   diagrams.
3. `dcel::to_triangulation::dual_edges(clipped)` matches `oracle::triangulate(sites).tri.edge_set()`
   (OC-3) when clipped to `bounding_box(sites, diagram)`.

## Design
```cpp
namespace fortune::clip {

struct Box { double xmin, ymin, xmax, ymax; };

std::optional<Box> bounding_box(const std::vector<geo::Point2>& sites,
                                 const dcel::Dcel& diagram,
                                 double frac = 0.10, double min_abs = 1.0);

std::optional<geo::Point2> ray_box_intersection(const geo::Point2& origin,
                                                 const geo::Point2& dir, const Box&);

std::optional<std::pair<geo::Point2,geo::Point2>>
    clip_segment(geo::Point2 a, geo::Point2 b, const Box&);

void clip_to_box(const std::vector<geo::Point2>& sites, dcel::Dcel& diagram, const Box& box);

}  // namespace fortune::clip
```

## Current State
- Specs 04 and 05 are specified. `[assumed]` Falsified if the sweep does not mark hull edges with
  `is_ray`.
- No clipping code exists. `[verified]` `src/fortune/clip.*` is empty.

## Tests
- `boundingBoxExpandedByMargin_allVerticesInside (R1)` — kill `frac` vs `0` and `min_abs` mutants.
- `rayResolvedToBoxBoundaryVertex (R2)`
- `exteriorSegmentEndpointClippedToBox (R3)`
- `fullyExteriorEdgeRemovedCleanly (R4)`
- `boundaryCellClosedWithBoxCorners_onExitReentry (R5)`
- `validatorAndEulerPassOnFullyBoundedDiagram (R6)`
- `boxCornerAssignedToNearestSiteCell (R7)`
- `delaunayDualUnchangedAfterClipping_matchesOracle (R8)`
- `singleClusterAndWholeBoxCellStayValid (R9)`
- `rayParallelToBoxEdgeAndThroughCorner_deterministic (R10)` — kill `dx == 0` / `dy == 0` mutants.

## Constraints
- Dependencies: `04-fortune-sweepline-core.md`, `05-degeneracy-and-circle-event-invalidation.md`
  (and transitively `02`, `03`).
- Backward compatibility: strictly additive post-pass; frozen `dcel.hpp` unchanged.
- Oracle Contract: preserves **OC-3** (`README.md`).

## Context
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 7.
- Liang & Barsky, *ACM TOG* (1984).
- Jim Blinn, *Jim Blinn's Corner* (line-clipping degenerate cases).
