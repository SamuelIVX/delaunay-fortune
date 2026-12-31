# Spec: Degeneracy Handling & Circle-Event Invalidation

## Objective
Harden Fortune's sweep against the inputs that make published student implementations silently
wrong: stale ("false") circle events, cocircular quadruples, collinear runs, duplicate sites,
site-event y-ties, and the initial degenerate beach line. Acceptance is an exact differential match
against the oracle on a dedicated degeneracy matrix and a `1,000,000`-input adversarial fuzz
campaign.

## Scope
- Package / Module: `delaunay-fortune` / `src/fortune/`
- Modifies:
  - `src/fortune/fortune.cpp`
  - `src/fortune/beachline.cpp`
  - `src/fortune/event_queue.cpp`
  - `src/fortune/breakpoint.cpp`
  - Creates: `test/fortune_degeneracy_test.cpp`, `test/differential_test.cpp`,
    `test/generators/degenerate_inputs.hpp`
- Off-limits: `src/geo/**` (`01`), `src/oracle/**` (`02`), `src/dcel/**` (`03`), and the frozen
  `Arc` / `ArcId` / `EventId` layout in `src/fortune/arc.hpp` (`04`). Cell clipping is owned by
  `docs/specs/active/06-unbounded-cell-clipping.md`.

## Non-Goals
- No new algorithm — only hardening of the spec-04 sweep core.
- No bounding-box clipping (spec 06) and no rendering (spec 07).
- No epsilon tolerances for combinatorial decisions; exact signs come from spec 01 and tie-breaking
  comes from the shared `geo::degeneracy::sos_compare`.

## Invariants
1. Dedup and cocircular tie-breaking always call the shared `geo::degeneracy::dedup` and
   `geo::degeneracy::sos_compare` from spec 01 — never local copies.
2. Lazy deletion uses `Arc::generation` and `Event::arc_generation` without reshaping `arc.hpp`.
3. Recomputing neighbor circle events after an arc removal always obeys spec-04 R9 (convergence via
   `geo::orient2d` + below-sweepline check).

## Requirements
1. WHEN an arc is removed by a circle event **or** a surviving arc's adjacent `(left, middle, right)`
   triple changes (including when a site event splits an arc adjacent to a pending circle event's
   middle arc), THE SYSTEM SHALL invalidate that arc's old pending circle event via the
   arc-generation handle (or event-level invalidation) and recompute it under spec-04 R9.
2. WHEN a popped circle event's `arc_generation` does not match the arc's current generation (or
   the arc no longer exists), THE SYSTEM SHALL discard it as stale and record no Voronoi vertex.
3. WHEN four or more sites are exactly cocircular (`geo::incircle == 0`), THE SYSTEM SHALL select
   the diagonal using the shared `geo::degeneracy::cocircular_diagonal_uses_ac` rule (spec 01 R13,
   built on `sos_compare`) and emit a zero-length degenerate Voronoi dual edge separating the two
   faces across each selected diagonal, so `dcel::to_triangulation::dual_edges` produces the exact
   same edge set as the oracle (OC-3).
4. WHEN three or more sites are collinear (`geo::orient2d == 0`), THE SYSTEM SHALL handle them
   without dividing by zero, and WHEN all sites are collinear THE SYSTEM SHALL return
   `BuildResult::Status::AllCollinear` (declared in spec 04's `fortune.hpp`) consistently with the
   oracle.
5. WHEN duplicate input sites are present, THE SYSTEM SHALL deduplicate them via
   `geo::degeneracy::dedup` before the sweep and report `BuildResult::duplicates_removed` matching
   the oracle.
6. WHEN two or more sites share the maximal `y` (topmost ties), THE SYSTEM SHALL construct a flat
   initial beach line with vertical breakpoints rather than assuming a single arc above the site.
7. WHEN two events share the exact same `y` and `x` (including distinct circle events with the same
   lowest point), THE SYSTEM SHALL break the tie deterministically using a stable final key
   (`Event::Kind`: `Site` before `Circle`, then monotonic insertion sequence / `EventId`) so event
   ordering is a strict total order reproducible across runs.
8. WHEN the first site event is processed (empty beach line), THE SYSTEM SHALL create the initial
   single arc without attempting a left/right neighbor lookup.
9. WHEN the full degeneracy matrix runs (square grid, hex grid, cocircular ring, concentric rings,
   collinear runs, near/exact duplicates, two/three topmost-y ties), THE SYSTEM SHALL match the
   oracle edge-for-edge (`oracle::checks::same_triangulation == true`).
10. WHEN a fuzz campaign of `>= 1,000,000` mixed random and adversarial inputs runs through both
    Fortune's and the oracle, THE SYSTEM SHALL report zero triangulation mismatches.

## Failure Modes & Edge Cases
1. WHEN a stale circle event is popped for an already-deleted arc, THE SYSTEM SHALL skip it cleanly
   without dereferencing missing storage or emitting a phantom Voronoi vertex.
2. WHEN all deduplicated sites are collinear (`Status::AllCollinear`) or fewer than `3` remain
   after dedup (`Status::TooFewPoints`), THE SYSTEM SHALL return the matching `BuildResult::status`
   and `duplicates_removed`. Callers that still need to clip degenerate `n == 1` or `n == 2` inputs
   pass the original `sites` vector into `fortune::clip::clip_to_box(sites, diagram, box)` (spec 06)
   so whole-box and two-cell bisector diagrams remain representable.
3. WHEN `3+` sites share the exact maximal `y`, THE SYSTEM SHALL insert all topmost sites into the
   initial flat front ordered by `x` with vertical bisector breakpoints.
4. WHEN a newly adjacent triple created by deleting a middle arc is diverging (`orient2d >= 0`),
   THE SYSTEM SHALL NOT re-enqueue a false circle event.

## Acceptance Criteria
1. All unit tests in `fortune_degeneracy_test` pass.
2. Every category in the degeneracy test matrix matches the oracle edge-for-edge (OC-3).
3. `fuzzZeroMismatchVsOracle_1e6_mixedAndAdversarial` completes `>= 1,000,000` runs with `0`
   mismatches.
4. `test/differential_test.cpp` is reusable as a standalone harness for spec 08.

## Design
```cpp
namespace fortune {

// Lazy invalidation (R1/R2): compare event.arc_generation to current arc.generation.
bool is_stale(const Event& e, const BeachLine& bl);

}  // namespace fortune
```

Key mechanisms:
- **Lazy deletion:** bump `generation` (or mark event invalidated) whenever an arc is removed **or**
  its adjacent `(left, middle, right)` triple changes (including splits of a neighboring arc during
  a site event), then recompute pending circle events for affected surviving arcs. Skip stale popped
  events without heap decrease-key.
- **Shared tie-break & cocircular diagonals:** import `geo::degeneracy::{dedup, sos_compare,
  cocircular_diagonal_uses_ac}` from spec 01 so Fortune's and Bowyer–Watson select the exact same
  diagonal on every cocircular polygon by construction. For cocircular polygons sharing one Voronoi
  vertex, emit zero-length degenerate dual edges for the selected diagonals so `dual_edges` matches
  the oracle edge-for-edge (OC-3).
- **Result metadata:** populate `BuildResult::duplicates_removed` and `BuildResult::status`
  (`Ok`, `TooFewPoints`, `AllCollinear`) declared in spec 04's `src/fortune/fortune.hpp`.
- **Initial front:** handle empty beach line and multiple equal-topmost-`y` sites explicitly.

## Current State
- Spec 04 happy-path sweep and `arc.hpp` (`generation`, `pending_circle`) are specified.
  `[assumed]` Falsified if spec 04 is not merged first.
- `test/differential_test.cpp` does not exist yet. `[verified]`

## Tests
- `staleCircleEventInvalidatedOnArcRemoval (R1)` — kill mutant that skips bumping `generation`.
- `poppedStaleEventDiscarded_noPhantomVertex (R2)` — kill `!=` vs `==` in `is_stale`.
- `fortuneMatchesBowyerWatson_onCocircularGrid (R3)`
- `collinearRunHandled_allCollinearReportsNoTriangulation (R4)`
- `duplicateSitesDedupedMatchingOracleCount (R5)`
- `topmostYTiesBuildFlatInitialBeachLine (R6)`
- `equalYEventsOrderedByXDeterministically (R7)` — kill tie-break inversion mutant.
- `firstSiteEventInitializesSingleArc (R8)`
- `differentialMatrixMatchesOracle_gridsRingsCollinearDuplicatesTies (R9)`
- `fuzzZeroMismatchVsOracle_1e6_mixedAndAdversarial (R10)` — headline OC-3 certification test.

## Constraints
- Dependencies: `04-fortune-sweepline-core.md` (and transitively `01`, `02`, `03`).
- Backward compatibility: preserves frozen `arc.hpp` layout (`04`) and shared `geo::degeneracy` (`01`).
- Oracle Contract: verified against **OC-3** (`README.md`).

## Context
- Steven Fortune, *Algorithmica* 2 (1987).
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 7.
- Edelsbrunner & Mücke, "Simulation of Simplicity," *ACM TOG* 9(1), 1990.
