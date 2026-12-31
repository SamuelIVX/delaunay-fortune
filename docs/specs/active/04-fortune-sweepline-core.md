# Spec: Fortune's Sweepline — Core (Event Queue + Beach Line, Happy Path)

## Objective
Implement the heart of the project: Fortune's sweepline on non-degenerate general-position input.
A horizontal line sweeps top-to-bottom; behind it the **beach line** (lower envelope of parabolas)
is maintained in a balanced BST keyed by dynamic breakpoint `x`; an **event priority queue** drives
site events and circle events. Output is emitted incrementally into the spec-03 DCEL.

## Scope
- Package / Module: `delaunay-fortune` / `src/fortune/`
- Modifies:
  - `src/fortune/arc.hpp` (declares and freezes `Arc`, `ArcId`, `EventId`)
  - `src/fortune/event_queue.hpp`, `src/fortune/event_queue.cpp`
  - `src/fortune/beachline.hpp`, `src/fortune/beachline.cpp`
  - `src/fortune/breakpoint.hpp`, `src/fortune/breakpoint.cpp`
  - `src/fortune/fortune.hpp`, `src/fortune/fortune.cpp`
  - `test/fortune_core_test.cpp`
- Off-limits: `src/geo/**` (`01`), `src/oracle/**` (`02`), `src/dcel/**` (`03`). Lazy circle-event
  invalidation and degeneracy handling are owned by
  `docs/specs/active/05-degeneracy-and-circle-event-invalidation.md`; cell clipping is owned by
  `docs/specs/active/06-unbounded-cell-clipping.md`.

## Non-Goals
- No degeneracy handling (cocircular, collinear, duplicate sites, equal-y topmost ties) — deferred
  to spec 05.
- No stale-circle-event lazy-deletion correctness (spec 05 activates `generation`/`pending_circle`).
- No clipping of unbounded edges (spec 06).
- No empirical `O(n log n)` benchmark claim yet (spec 08 measures it).

## Invariants
1. Every triple convergence check routes through `geo::orient2d(left, middle, right) == Sign::Negative`
   (never a raw cross product).
2. A circle event fires when the sweepline reaches the circle's lowest point `(cx, cy − r)`, while
   the recorded Voronoi vertex is placed at the circumcenter `(cx, cy)`.
3. `Arc` (`site_index`, `left_edge`, `right_edge`, `generation`, `pending_circle`), `ArcId`, and
   `EventId` in `src/fortune/arc.hpp` remain frozen for specs 05 and 07.
4. `BeachLine::snapshot(sweep_y)` is `const` and mutates no sweep state.

## Requirements
1. WHEN `build(sites)` is called on `n` random general-position sites, THE SYSTEM SHALL process
   exactly `n` site events and at most `max(0, 2n − 5)` circle events (`0` for `n <= 2`, at most
   `2n − 5` for `n >= 3`), producing a Voronoi DCEL.
2. WHEN a site event fires, THE SYSTEM SHALL locate the arc vertically above the site in `O(log n)`,
   split it into three `(old, new, old)`, and create a dangling Voronoi edge between the split arcs.
3. WHEN a circle event fires, THE SYSTEM SHALL remove the middle arc, record a Voronoi vertex at the
   circumcenter `(cx, cy)` (via `geo::circumcenter`), and splice the two meeting Voronoi edges.
4. WHEN a breakpoint `x` is requested for `sweep_y`, THE SYSTEM SHALL select the root consistent with
   left/right arc order and handle equal-focus-`y` vertical rays.
5. WHEN `EventQueue::pop()` is called, THE SYSTEM SHALL return the event with greatest `y` (ties
   broken by `x`) in `O(log n)`.
6. WHEN the beach line is searched, inserted into, or deleted from, THE SYSTEM SHALL run in
   `O(log n)` using a balanced BST keyed by dynamic breakpoint position.
7. WHEN `build` completes on random input, THE SYSTEM SHALL emit a DCEL passing
   `dcel::validate::check` for its bounded portion.
8. WHEN Fortune's DCEL is converted via `dcel::to_triangulation::dual_edges` and compared to the
   oracle on `10,000` random general-position inputs (`n = 4..2,000`), THE SYSTEM SHALL match
   edge-for-edge (`oracle::checks::same_edge_set(dual_edges(res.diagram), oracle_res.tri.edge_set()) == true`).
9. WHEN a new triple `(left, middle, right)` becomes adjacent, THE SYSTEM SHALL enqueue a circle
   event ONLY IF (a) `geo::orient2d(left, middle, right) == Sign::Negative` (converging breakpoints)
   AND (b) the circumcircle's lowest point lies below the current sweepline.
10. WHEN the beach-line implementation is swapped between balanced BST and ordered doubly-linked-list
    fallback, THE SYSTEM SHALL produce identical output.
11. WHEN the convergence test of R9(a) is evaluated, THE SYSTEM SHALL use `geo::orient2d`, not a
    raw floating-point cross product.
12. WHEN `arc.hpp` compiles, THE SYSTEM SHALL expose `Arc` (with `generation`, `pending_circle`),
    `ArcId`, and `EventId` as frozen API.
13. WHEN `BeachLine::snapshot(sweep_y)` is called, THE SYSTEM SHALL return each live arc's focus and
    `[x_left, x_right]` breakpoint interval at `sweep_y` without mutating sweep state. WHEN a
    non-null `on_snapshot` callback is passed to `build(sites, on_snapshot)`, THE SYSTEM SHALL
    invoke `on_snapshot(sweep_y, beachline.snapshot(sweep_y))` after processing each event (site or
    circle) in monotonically non-increasing `sweep_y` order.

## Failure Modes & Edge Cases
1. WHEN a diverging triple (`orient2d >= 0`) has its circumcircle bottom below the sweepline, THE
   SYSTEM SHALL NOT enqueue a circle event (prevents deleting a still-live arc).
2. WHEN two adjacent foci have identical `y`, `breakpoint::x_of` SHALL return the exact midpoint
   `(fl.x + fr.x) / 2` (or `±inf` sentinel when degenerate relative to `sweep_y`) without dividing by
   zero.
3. WHEN `EventQueue::pop()` is called on an empty queue, THE SYSTEM SHALL fail clearly (assert or
   precondition check) rather than reading out of bounds.
4. WHEN `circumcenter` returns `std::nullopt` for a collinear triple (`orient2d == 0`), THE SYSTEM
   SHALL NOT enqueue a circle event. WHEN `circumcenter` returns `std::nullopt` because a
   convergent triple's circumcenter overflows finite `double` (spec 01 R7), `build()` SHALL abort
   safely and return `BuildResult::Status::UnsupportedOverflow` rather than silently omitting the
   Voronoi vertex and corrupting the dual.

## Acceptance Criteria
1. All unit tests in `fortune_core_test` pass for both BST and linked-list beach lines.
2. `fortuneMatchesOracle_10kRandomGeneralPosition` passes with `0` mismatches (OC-3).
3. `dcel::validate::check` passes on random general-position output.
4. `BeachLine::snapshot` returns ordered, non-overlapping breakpoint intervals matching live arcs.

## Design
```cpp
namespace fortune {

using ArcId   = std::int64_t;
using EventId = std::int64_t;

struct Arc {
    int              site_index;
    dcel::HalfEdgeId left_edge      = -1;
    dcel::HalfEdgeId right_edge     = -1;
    std::uint64_t    generation     = 0;
    EventId          pending_circle = -1;
};

struct Event {
    enum class Kind { Site, Circle } kind;
    geo::Point2   point;            // Site: site; Circle: lowest point (cx, cy - r)
    ArcId         arc = -1;
    geo::Point2   center;           // Voronoi vertex (cx, cy)
    std::uint64_t arc_generation = 0;
};

class EventQueue {
public:
    void push(Event);
    bool empty() const;
    Event pop();
    size_t size() const;
};

namespace breakpoint {
    double x_of(const geo::Point2& fl, const geo::Point2& fr, double sweep_y);
}

struct ArcSnapshot { geo::Point2 focus; double x_left, x_right; };

class BeachLine {
public:
    ArcId locate_arc_above(const geo::Point2& site, double sweep_y) const;
    std::array<ArcId,3> split(ArcId arc, const geo::Point2& site);
    void remove(ArcId arc);
    ArcId left(ArcId) const;
    ArcId right(ArcId) const;
    std::vector<ArcSnapshot> snapshot(double sweep_y) const;
};

using SnapshotCallback = std::function<void(double sweep_y, const std::vector<ArcSnapshot>&)>;

struct BuildResult {
    dcel::Dcel diagram;
    int duplicates_removed = 0;
    enum class Status { Ok, TooFewPoints, AllCollinear, UnsupportedOverflow } status = Status::Ok;
};
BuildResult build(std::vector<geo::Point2> sites, SnapshotCallback on_snapshot = nullptr);

}  // namespace fortune
```

## Current State
- Specs 01–03 are specified. `[assumed]` Falsified if predicates, oracle, or DCEL are missing.
- No sweepline code exists. `[verified]` `src/fortune/` is empty.

## Tests
- `processesNSiteEvents_andBoundedCircleEvents (R1)` — assert `circle_events <= 2n - 5`.
- `siteEventSplitsArcAbove_inLogTime (R2)`
- `circleEventRecordsCircumcenterVoronoiVertex (R3)` — verify vertex is `(cx, cy)`, not `(cx, cy - r)`.
- `breakpointSelectsCorrectRoot_andHandlesEqualFocusY (R4)` — kill wrong-quadratic-root mutant.
- `eventQueuePopsGreatestYThenX (R5)` — kill min-vs-max heap comparator mutant.
- `beachLineOpsAreLogarithmic (R6)`
- `dcelValidatesOnRandomInput (R7)`
- `fortuneMatchesOracle_10kRandomGeneralPosition (R8)` — headline OC-3 test.
- `circleEventEnqueuedOnlyIfConvergentAndBelowSweepline (R9)` — kill `orient2d == Negative` sign mutant.
- `divergingTripleBelowSweeplineDoesNotEnqueue (R9)`
- `linkedListAndBstBeachLineProduceIdenticalOutput (R10)`
- `convergenceTestRoutesThroughOrient2d_notRawCrossProduct (R11)`
- `arcStructAndEventIdDeclaredAndFrozen (R12)`
- `beachLineSnapshotIsReadOnlyAndReturnsArcIntervals (R13)` — also verifies `on_snapshot` is
  invoked after each event with non-increasing `sweep_y`.

## Constraints
- Dependencies: `01-geometric-predicates.md`, `02-bowyer-watson-oracle.md`, `03-dcel-half-edge.md`.
- Backward compatibility: `Arc`, `ArcId`, `EventId`, `Event::arc_generation`, and
  `BeachLine::snapshot` are frozen for specs 05 and 07.
- Oracle Contract: verified against **OC-3** (`README.md`).

## Context
- Steven Fortune, "A Sweepline Algorithm for Voronoi Diagrams," *Algorithmica* 2 (1987), pp. 153–174.
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 7.
- Franz Aurenhammer, *ACM Computing Surveys* 23(3), 1991.
