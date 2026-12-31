---
project: delaunay-fortune
category: A
language: C++17
specs: 8
estimate: ~6 wk
status: active (greenfield)
role: wildcard
risk: medium — Bowyer–Watson oracle before Fortune's (non-negotiable)
---

# delaunay-fortune

Compute Delaunay triangulations and their dual Voronoi diagrams from a set of 2D point sites,
using **Fortune's sweepline algorithm** (`O(n log n)`). Fortune's is deliberately *not* the
easiest correct route to a triangulation — Bowyer–Watson is far simpler and randomized-incremental
is what production libraries ship. It is chosen here because it is the hardest and most beautiful
of the `O(n log n)` methods: a parabolic beach line, a two-event dance (site events + circle
events), and unforgiving degeneracy handling. The whole difficulty lives in floating-point
robustness and degenerate input; the deliverable is a *certified-robust* implementation whose
output is differentially proven identical to an independent oracle on adversarial inputs.

Language: **C++17** throughout (best predicate-robustness story, and the language of the reference
literature — de Berg, Fortune, Shewchuk). No third-party geometry libraries; a small exact/adaptive
predicate layer is written from scratch.

## Non-negotiable build order: the oracle comes before Fortune's

The single most important structural decision: a simple `O(n²)` **Bowyer–Watson** triangulator is
built and hardened *first* (spec 02), and Fortune's output is **differentially tested against it**
for the entire life of the project. Fortune's is never trusted on its own — every random and
adversarial input is run through both and the triangulations must match exactly. If you only wanted
a Delaunay triangulation you would stop after spec 02; specs 04–06 exist because the sweepline is
the point.

## Specs (dependency order)

| #  | Spec | One-line summary |
|----|------|------------------|
| 01 | `docs/specs/active/01-geometric-predicates.md` | Adaptive-precision `orient2d` / `incircle` (Shewchuk), circumcenter, shared `geo::degeneracy` (`dedup`, `sos_compare`), and `fast_only` mode toggle for spec 08. |
| 02 | `docs/specs/active/02-bowyer-watson-oracle.md` | The `O(n²)` incremental Delaunay triangulator that serves as the correctness oracle for all later specs. |
| 03 | `docs/specs/active/03-dcel-half-edge.md` | The doubly-connected edge list (half-edge) output structure for the Voronoi diagram and its Delaunay dual. |
| 04 | `docs/specs/active/04-fortune-sweepline-core.md` | Fortune's happy path: event priority queue + beach-line search tree, site & circle events, emit into the DCEL. Random (non-degenerate) input only. |
| 05 | `docs/specs/active/05-degeneracy-and-circle-event-invalidation.md` | False (stale) circle-event invalidation, cocircular/collinear/duplicate sites, site-event y-ties, the initial degenerate beach line. Differential harness against the oracle. |
| 06 | `docs/specs/active/06-unbounded-cell-clipping.md` | Clip half-infinite Voronoi edges of hull sites to a bounding box, producing a finite, valid, renderable DCEL. |
| 07 | `docs/specs/active/07-visualization.md` | Render the Voronoi diagram + Delaunay dual to SVG/PNG; overlay debug fields for inspection. |
| 08 | `docs/specs/active/08-evidence-artifact.md` | The deliverable: degeneracy test matrix, fuzzing campaign report, `--robust`/`--fast` failure demo, and an `n`-vs-wall-clock curve proving the `O(n log n)` slope against the oracle's `O(n²)`. |

## Dependency graph

```text
                        01 geometric-predicates
                        (orient2d, incircle, circumcenter,
                         geo::degeneracy, fast_only toggle)
                          |                         |
                          v                         v
             02 bowyer-watson-oracle ---dep--> 03 dcel-half-edge
             (O(n^2) Delaunay; ORACLE)         (Voronoi/Delaunay output structure)
                          |    \                    |
                          |     \                   |
                          |      \                  v
                          |       \        04 fortune-sweepline-core
                          |        \       (event queue + beach line; happy path)
                          |         \               |
      differential test   |          \              v
      (Fortune == oracle) |           +--> 05 degeneracy-and-circle-event-invalidation
                          +-----------------------  |
                                                    v
                                          06 unbounded-cell-clipping
                                                    |
                                                    v
                                          07 visualization
                                                    |
                                                    v
                                          08 evidence-artifact
```

Read top-to-bottom. The `02 ORACLE` node feeds a *differential test* edge into 03, 04, 05, 06, and 08 —
that back-edge is the correctness spine of the whole project. Spec 04 needs both the DCEL (03) to
write into and the predicates (01) to branch on; the oracle (02) it is validated against was built
first on purpose.

## Cross-Spec Seam Registry

Every shared type, function, or contract owned by one spec and consumed by others is listed here.
Consumers must import the frozen seam and never fork or redefine it.

| Seam | Owner | Consumers | Contract |
|---|---|---|---|
| `geo::Point2`, `geo::Sign` | `01-geometric-predicates.md` | `02`–`08` | POD `Point2{x, y}` with explicit C++17 `operator==` (signed zeros normalized: `-0.0 == +0.0`); `Sign` in `{-1, 0, +1}`. Callers branch on sign only. |
| `geo::orient2d`, `geo::incircle`, `geo::circumcenter` | `01-geometric-predicates.md` | `02`, `04`, `05`, `06`, `08` | Adaptive 3-stage precision (fast `double` → expansions → exact); `circumcenter` returns `std::nullopt` on collinear input **or** non-finite `double` overflow. |
| `geo::set_fast_only(bool)`, `geo::fast_only()` | `01-geometric-predicates.md` | `08` | Thread-local predicate-mode toggle (default `false`). When `true`, returns Stage A plain-`double` estimate directly so spec 08 R6 can demonstrate robust-vs-fast divergence without forking predicate code. |
| `geo::degeneracy::dedup`, `geo::degeneracy::sos_compare` | `01-geometric-predicates.md` | `02`, `05` | Single source of truth for duplicate removal (signed zeros normalized, first-occurrence order) and deterministic Simulation-of-Simplicity tie-breaking. |
| `oracle::Triangulation`, `oracle::checks::*` | `02-bowyer-watson-oracle.md` | `03`, `04`, `05`, `06`, `07`, `08` | Canonical comparison format (`edge_set()` of normalized `(min, max)` undirected index pairs) and validators (`delaunay_empty_circumcircles`, `euler_holds`, `same_triangulation`). |
| `dcel::Dcel`, `is_ray` / `ray_dir` convention, `dcel::validate::check` | `03-dcel-half-edge.md` | `04`, `05`, `06`, `07`, `08` | Index-based handles (`-1` == none). Unbounded rays use `target == -1`, `is_ray == true`, and outward `ray_dir`. Frozen API — spec 06 calls existing mutation methods only. |
| `dcel::to_triangulation::dual_edges` | `03-dcel-half-edge.md` | `04`, `05`, `06`, `08` | Dualizes every Voronoi edge with **both** incident faces defined (bounded segments, unbounded rays, and zero-length degenerate diagonal edges) into `oracle::Triangulation::edge_set()` format. |
| `fortune::Arc`, `ArcId`, `EventId`, `Event::arc_generation`, `fortune::BuildResult` | `04-fortune-sweepline-core.md` | `05` | Declared and frozen in `src/fortune/arc.hpp` and `src/fortune/fortune.hpp`. `BuildResult` includes `diagram`, `duplicates_removed`, and `status` (`Ok`, `TooFewPoints`, `AllCollinear`). |
| `fortune::BeachLine::snapshot(double sweep_y)` | `04-fortune-sweepline-core.md` | `07` | Const, non-mutating view of live arcs and their `[x_left, x_right]` intervals at `sweep_y`, passed into `viz::RenderOpts::beachline`. |
| `test/differential_test.cpp` | `05-degeneracy-and-circle-event-invalidation.md` | `08` | Reusable Fortune-vs-oracle differential harness driven at scale by spec 08's fuzz campaign. |
| `fortune::clip::Box`, `fortune::clip::bounding_box`, `fortune::clip::clip_to_box` | `06-unbounded-cell-clipping.md` | `07`, `08` | Strict post-pass bounding-box clip enclosing sites **and** finite Voronoi vertices/ray origins; consumes `HalfEdge::ray_dir`. |

## Set-Level Oracle Contracts

1. **OC-1 — Exact Predicate Oracle (Spec 01):** `geo::orient2d` and `geo::incircle` must match the sign of the independent test-only `BigRational` reference (`test/exact/exact_reference.hpp`) on 100% of inputs across 1,000,000 mixed uniform and near-degenerate tests (zero mismatches). The exact reference is never linked into the shipping library.
2. **OC-2 — Bowyer–Watson Delaunay Oracle (Spec 02):** `oracle::triangulate` must satisfy global empty circumcircles (`incircle <= 0` for every `(triangle, site)` pair) and Euler's formula `V − E + F = 2` on random and degenerate inputs, using `geo::degeneracy::{dedup, sos_compare}`.
3. **OC-3 — Differential Equivalence Oracle (Specs 03–06, 08):** For any non-all-collinear input with `n >= 3` deduplicated sites, `dcel::to_triangulation::dual_edges(fortune_dcel)` (pre-clip, and post-clip on a vertex-enclosing box that retains all finite Voronoi vertices and ray origins) must satisfy `oracle::checks::same_triangulation` against `oracle::triangulate(sites)` — identical unordered undirected edge set. On cocircular sites, both algorithms apply the shared `geo::degeneracy::sos_compare` rule and Fortune's emits a zero-length degenerate dual edge for the selected diagonal so `dual_edges` matches the oracle exactly.

## Total time estimate

~6 focused part-time weeks, matching the shortlist. Rough per-spec split:
`01` 3–5 days · `02` 4–6 days · `03` 2–3 days · `04` 7–10 days (the core, most time here) ·
`05` 5–8 days (where correctness is won) · `06` 2–4 days · `07` 2–3 days · `08` 4–6 days.

## Honest difficulty warning

High. This is the hardest item on the shortlist and has real descope risk. The trap is that a naive
`double`-precision implementation **passes every random-input test and is silently wrong on
degenerate input** — regular grids, cocircular points, collinear runs, duplicate sites. A single
sign flip in `incircle` near a degeneracy does not produce a slightly-off vertex; it makes the
sweep take a topologically impossible branch and crash, loop, or emit a non-planar mess. Two things
are therefore non-negotiable and appear from spec 01 onward: (1) adaptive-precision predicates, not
epsilon fudging, for every combinatorial decision, and (2) a differential test against the oracle
on structured (not just random) input. If time runs short, descope the extra Voronoi rendering
polish and the higher-dimensional stretch — never descope the robust predicates or the differential
oracle.

## Definition of done

The project is done when **all** of the following hold:

1. `orient2d` and `incircle` agree in sign with an exact-arithmetic reference on 10⁶ random and
   near-degenerate inputs (spec 01, OC-1).
2. The Bowyer–Watson oracle passes a global empty-circumcircle check and Euler's formula
   `V − E + F = 2` on random and degenerate inputs (spec 02, OC-2).
3. Fortune's output, converted to a triangulation, is **edge-for-edge identical** to the oracle on
   every input in the degeneracy test matrix — regular grids, cocircular quadruples/rings, collinear
   runs, duplicate sites, and two-topmost-site y-ties (specs 04–05, OC-3).
4. Unbounded cells are clipped to a bounding box and the resulting DCEL passes the topology
   validator (twin-of-twin identity, closed face cycles, Euler) and preserves OC-3 (spec 06).
5. The evidence artifact exists with concrete numbers: a passing fuzz-campaign report (millions of
   inputs, zero mismatches vs the oracle), a table of degenerate categories survived, and an
   `n`-vs-time curve demonstrating Fortune's `O(n log n)` slope against the oracle's `O(n²)` on
   clustered input, with a `--robust` vs `--fast` flag that exhibits inputs where naive `double`
   predicates fail and the adaptive ones do not (spec 08).
