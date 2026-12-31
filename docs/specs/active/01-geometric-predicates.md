# Spec: Adaptive-Precision Geometric Predicates

## Objective
Implement the two sign predicates every downstream stage branches on — `orient2d` (left-turn /
signed-area test) and `incircle` (empty-circumcircle test, the lifted-paraboloid determinant) —
plus a circumcenter routine, the shared `geo::degeneracy` module (`dedup`, `sos_compare`), and a
thread-local `fast_only` mode toggle for spec 08's robust-vs-fast demonstration. Predicates use
adaptive-precision (Shewchuk-style) arithmetic that is exact in its *sign* while paying
full-precision cost only on near-degenerate inputs.

## Scope
- Package / Module: `delaunay-fortune` / `src/geo/`
- Modifies:
  - `src/geo/point.hpp`
  - `src/geo/predicates.hpp`
  - `src/geo/predicates.cpp`
  - `src/geo/degeneracy.hpp`
  - `src/geo/degeneracy.cpp`
  - `test/predicates_test.cpp`
  - `test/degeneracy_test.cpp`
  - `test/fuzz/predicate_fuzz.cpp`
  - `test/exact/exact_reference.hpp` (test-only `BigRational`/`__int128` oracle; never linked into the shipping library)
  - `CMakeLists.txt`
  - `.clang-format`
- Off-limits: `src/oracle/**` (owned by `docs/specs/active/02-bowyer-watson-oracle.md`);
  `src/dcel/**` (owned by `docs/specs/active/03-dcel-half-edge.md`); `src/fortune/**` (owned by
  `docs/specs/active/04-fortune-sweepline-core.md`).

## Non-Goals
- No triangulation, no DCEL, no sweepline. This spec produces sign functions, a point type, shared
  tie-breaking utilities, and a predicate-mode toggle only.
- No arbitrary-dimension predicates; strictly 2D sites (`orient2d`) plus the 2D-in-circle test.
- No approximate/epsilon comparisons for combinatorial decisions — epsilon fudging is explicitly
  banned (it breaks transitivity of the sign relation).
- No performance tuning beyond the adaptive fast-path/slow-path split (SIMD, caching deferred).

## Invariants
1. When `fast_only()` is `false` (the default), `orient2d` and `incircle` must always return the
   exact mathematical sign (`-1`, `0`, `+1`) of the rational determinant, independent of input scale
   or floating-point cancellation.
2. Callers receive only `geo::Sign` (`Negative`, `Zero`, `Positive`) — raw determinant magnitudes
   must never be exposed through the public API.
3. `geo::Point2::operator==` must use exact numeric equality with signed-zero normalization (`-0.0 == +0.0`), matching `geo::degeneracy::dedup` (never epsilon equality).
4. `geo::degeneracy::sos_compare` must define a strict weak / total deterministic order on site
   indices for any fixed input vector.
5. Compilation must disable fused multiply-add contraction (`-ffp-contract=off`) so Shewchuk's
   error-bound constants remain mathematically valid.
6. `test/exact/exact_reference.hpp` must never be linked into the shipping `delaunay_fortune` library
   target.

## Requirements
1. WHEN `orient2d(a, b, c)` is called (with `fast_only() == false`), THE SYSTEM SHALL return `+1`
   if `c` is left of the directed line `a→b`, `-1` if right, and `0` iff `a`, `b`, `c` are
   exactly collinear, matching the sign of the exact rational determinant
   `(bx−ax)(cy−ay) − (by−ay)(cx−ax)`.
2. WHEN `incircle(a, b, c, d)` is called with `a, b, c` in counter-clockwise order (and
   `fast_only() == false`), THE SYSTEM SHALL return `+1` iff `d` lies strictly inside the
   circumcircle of `a, b, c`, `-1` iff strictly outside, and `0` iff the four points are exactly
   cocircular, matching the sign of the exact 3×3 lifted-paraboloid determinant.
3. WHEN either predicate's fast `double` estimate has magnitude greater than a statically computed
   forward-error bound, THE SYSTEM SHALL return the fast result without escalating (the common case).
4. WHEN the fast estimate is within the error bound of zero (and `fast_only() == false`), THE
   SYSTEM SHALL escalate to higher-precision expansion arithmetic and re-evaluate, and SHALL
   escalate again to exact arithmetic if still uncertain, so that the returned sign is never wrong.
5. WHEN the predicate fuzz harness runs 1,000,000 inputs drawn from a mix of uniform-random and
   near-degenerate (perturbed-collinear, perturbed-cocircular) generators, THE SYSTEM SHALL produce
   a sign identical to the exact `BigRational` reference on 100% of inputs (zero mismatches).
6. WHEN `circumcenter(a, b, c)` is called on three non-collinear sites whose exact center is
   representable as finite `double`, THE SYSTEM SHALL return the rounded center `(x, y)` such that
   each coordinate is within `1` ULP of the exact center (and for well-conditioned inputs where
   `max_coord <= 10 * radius`, the three squared distances agree within `1e-9` relative to the mean
   squared radius).
7. WHEN `circumcenter(a, b, c)` is called on collinear sites (`orient2d(a,b,c) == 0`) OR when the
   mathematically correct center exceeds finite `double` range (`!std::isfinite(cx) || !std::isfinite(cy)`),
   THE SYSTEM SHALL report failure via a `std::optional<Point2>` empty result rather than dividing
   by zero or returning `inf`/`NaN`. Callers (specs 04/05) must treat an overflow on a live triple
   by returning `BuildResult::Status::UnsupportedOverflow` rather than silently skipping the circle
   event.
8. WHEN a predicate is called with two or more coincident argument points, THE SYSTEM SHALL still
   return a well-defined sign (`orient2d` with a repeated point returns `0`) and SHALL NOT read
   uninitialized memory or produce `NaN`.
9. WHEN the fast-path/exact-path split is benchmarked on `10^6` uniform-random inputs, THE SYSTEM
   SHALL resolve at least 99% of calls on the `double` fast path, measured by an escalation counter.
10. WHEN the predicate implementation is compiled, THE SYSTEM SHALL build with `-O2 -ffp-contract=off`
    (fused multiply-add disabled) enforced in `CMakeLists.txt`.
11. WHEN `geo::degeneracy::dedup(sites, removed_out)` is called, THE SYSTEM SHALL normalize signed
    zeros (`-0.0` to `+0.0`) and return the sites with exact-duplicate points removed (matching
    `Point2::operator==`), preserving first-occurrence order, and SHALL set `removed_out` to the
    number removed.
12. WHEN `geo::degeneracy::sos_compare(i, j, sites)` is called, THE SYSTEM SHALL impose a total,
    deterministic Simulation-of-Simplicity order on site indices.
13. WHEN `geo::degeneracy::cocircular_diagonal_uses_ac(a, b, c, d, sites)` is called for four
    cocircular sites `(a, b, c, d)` in cyclic CCW order, THE SYSTEM SHALL return `true` iff the
    selected diagonal is `(a, c)` — specifically, pick the diagonal incident to the vertex with
    minimum `sos_compare` rank (`min(rank(a), rank(c)) < min(rank(b), rank(d))`). Both the oracle
    (spec 02) and Fortune's (spec 05) import this exact function so they always pick the same
    diagonal.
14. WHEN `geo::set_fast_only(true)` is active on the current thread, THE SYSTEM SHALL bypass Stages
    B and C and return the Stage A plain-`double` sign estimate directly (still incrementing the
    `fast` counter and never producing `NaN`), enabling spec 08 R6's `--robust` vs `--fast`
    demonstration without duplicating predicate code.

## Failure Modes & Edge Cases
1. WHEN `circumcenter(a, b, c)` receives collinear/coincident points (`orient2d == 0`) or near-collinear
   points whose center overflows finite `double` (e.g. `(0,0), (1,0), (2, 2^-1074)`), THE SYSTEM
   SHALL return `std::nullopt` with no division by zero, `inf`, or `NaN`.
2. WHEN `dedup` receives an empty vector, THE SYSTEM SHALL return it empty with `removed_out = 0`;
   WHEN it receives a single point, THE SYSTEM SHALL return it with `-0.0` normalized to `+0.0` and
   `removed_out = 0`.
3. WHEN `dedup` or `Point2::operator==` encounters `-0.0` vs `+0.0`, THE SYSTEM SHALL normalize
   signed zeros (`-0.0` → `+0.0`) before comparing/hashing so geometrically coincident points are
   always treated as duplicates and hash/equality never disagree.
4. WHEN `orient2d` or `incircle` receives extreme finite coordinates (e.g. `1e150`) or subnormal
   deltas, THE SYSTEM SHALL escalate safely without overflowing the Stage A error bound into `NaN`
   or silently taking the wrong sign.
5. WHEN `set_fast_only(true)` is used in a test or benchmark thread, THE SYSTEM SHALL NOT affect
   other threads and callers should restore `set_fast_only(false)` (e.g., via an RAII guard).
6. WHEN `sos_compare` is called with `i == j`, THE SYSTEM SHALL return `0`; when `i != j`, it
   SHALL return non-zero and satisfy antisymmetry (`sos_compare(i, j) == -sos_compare(j, i)`).

## Acceptance Criteria
1. All unit tests in `predicates_test` and `degeneracy_test` pass with `-O2 -ffp-contract=off`.
2. `predicate_fuzz` runs `1,000,000` mixed uniform + near-degenerate inputs with `0` mismatches
   against `test/exact/exact_reference.hpp` (OC-1).
3. On `1,000,000` uniform-random inputs, `escalation_stats().fast / total >= 0.99`.
4. `fast_only` toggle test confirms Stage B/C counters stay at `0` while `fast_only() == true` and
   that toggling back to `false` restores exact escalation behavior on a near-degenerate input.
5. `CMakeLists.txt` enforces `-ffp-contract=off` on the `geo` library target and test targets.

## Design
```cpp
namespace geo {

struct Point2 {                 // shared value type, POD, trivially copyable (C++17)
    double x = 0.0;
    double y = 0.0;
    bool operator==(const Point2& o) const {
        return x == o.x && y == o.y;   // IEEE-754: -0.0 == +0.0; matches dedup normalization
    }
    bool operator!=(const Point2& o) const { return !(*this == o); }
};

// Sign results are -1, 0, +1. Never returns the raw determinant to callers —
// callers must branch on sign only, never on magnitude.
enum class Sign : int { Negative = -1, Zero = 0, Positive = 1 };

// Left-turn / signed-area test. Positive => c is left of a->b (CCW).
Sign orient2d(const Point2& a, const Point2& b, const Point2& c);

// Empty-circumcircle test; requires a,b,c CCW. Positive => d strictly inside.
//   | ax-dx  ay-dy  (ax-dx)^2+(ay-dy)^2 |
//   | bx-dx  by-dy  (bx-dx)^2+(by-dy)^2 |  > 0  <=>  d inside circumcircle(a,b,c)
//   | cx-dx  cy-dy  (cx-dx)^2+(cy-dy)^2 |
Sign incircle(const Point2& a, const Point2& b, const Point2& c, const Point2& d);

// Circumcenter; std::nullopt iff a,b,c are collinear or the center overflows finite double range.
std::optional<Point2> circumcenter(const Point2& a, const Point2& b, const Point2& c);

// Diagnostics for requirement 9.
struct EscalationStats { std::uint64_t fast = 0, adaptive = 0, exact = 0; };
const EscalationStats& escalation_stats();   // thread-local counters
void reset_escalation_stats();

// Thread-local predicate-mode toggle (R14) consumed by spec 08 R6 (--robust vs --fast).
// Default false (full adaptive + exact escalation).
void set_fast_only(bool enabled);
bool fast_only();

}  // namespace geo

namespace geo::degeneracy {

// Remove exact-duplicate points, preserving first-occurrence order.
std::vector<Point2> dedup(std::vector<Point2> sites, int& removed_out);              // R11

// Simulation-of-Simplicity total order on site indices, used to break incircle/orient2d ties.
int sos_compare(int site_i, int site_j, const std::vector<Point2>& sites);           // R12

// Shared cocircular diagonal selector for cyclic CCW quad (a,b,c,d): returns true iff (a,c) wins.
bool cocircular_diagonal_uses_ac(int a, int b, int c, int d,
                                 const std::vector<Point2>& sites);                  // R13

}  // namespace geo::degeneracy
```

Internal structure (Shewchuk, 1997):
- **Stage A (fast):** compute the determinant in plain `double`; if `fast_only()` is `true`, return
  `sign(det)` immediately (R14). Otherwise compare `|det|` to `errbound = C * (sum of absolute
  value terms)`. If `|det| > errbound`, return `sign(det)`.
- **Stage B (adaptive):** recompute using non-overlapping floating-point **expansions** (`two_sum`,
  `two_product`, `expansion_sum`, `estimate`) to progressively tighter error bounds.
- **Stage C (exact):** only when Stage B remains within its bound of zero, fall back to an
  **in-library** exact multi-limb arithmetic evaluator (arbitrary-precision integer/expansion math,
  NOT linked to `test/exact/exact_reference.hpp`) so the shipping library remains independent of
  the test-only OC-1 `BigRational` reference.

## Current State
- Nothing exists. `[verified]` Empty repo — this is spec 01 of a greenfield project.
- Arbitrary-precision multi-limb arithmetic is required for both the in-library Stage C fallback and
  the test-only `exact_reference.hpp` **even when `__int128` is available**: coordinates inside the
  supported domain (e.g. `(0,0), (2^100,0), (0,2^100)`) produce exact determinants like `2^200` that
  overflow `__int128`. `[verified]`
- IEEE-754 `double` with round-to-nearest and FMA-contraction disabled is required for Shewchuk's
  error bounds to hold. `[verified]` Enforced by R10.

## Tests
- `orient2dSignMatchesExact_onUniformRandom (R1)` — kill sign-inversion mutants (`+1` vs `-1`).
- `orient2dReturnsZero_onExactlyCollinearTriples (R1)` — kill `<` vs `<=` boundary mutants.
- `incircleSignMatchesExact_onUniformRandom (R2)` — kill sign-inversion mutants on CCW vs CW.
- `incircleReturnsZero_onExactlyCocircularQuadruples (R2)` — kill `errbound` boundary mutants.
- `fastPathTakenWhenEstimateFarFromZero (R3)` — assert `fast` increments and `adaptive == exact == 0`.
- `escalatesToExact_onPerturbedCollinearNearZero (R4)` — kill mutant that skips Stage B/C.
- `predicateFuzzMatchesExactReference_1e6_mixedGenerators (R5)` — headline OC-1 test.
- `circumcenterEquidistantWithinTolerance (R6)`
- `circumcenterReturnsNullopt_onCollinearSites (R7)`
- `predicatesHandleCoincidentArguments_noNaN (R8)`
- `fastPathResolvesAtLeast99Percent_onUniformRandom (R9)`
- `buildFailsIfFpContractEnabled (R10)` — compile-flag guard test.
- `dedupRemovesExactDuplicatesReportsCount (R11)` — cover empty, single, all-same, order preservation.
- `sosCompareIsTotalOrderAndDeterministic (R12)` — check reflexivity (`0`), antisymmetry, transitivity.
- `fastOnlyToggleSkipsEscalation_andRestoresExact (R14)` — verify `adaptive == exact == 0` when enabled.

## Constraints
- Dependencies: none — root spec; every other spec depends on it.
- Backward compatibility: none (greenfield). Once merged, `geo::Point2`, `geo::Sign`,
  `geo::degeneracy::{dedup, sos_compare}`, and `geo::{set_fast_only, fast_only}` are frozen API.
- Oracle Contract: implements **OC-1** (`README.md`).

## Context
- Jonathan Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
  Predicates," *Discrete & Computational Geometry* 18 (1997), pp. 305–363.
- de Berg, Cheong, van Kreveld, Overmars, *Computational Geometry: Algorithms and Applications*
  (3rd ed., Springer, 2008), Ch. 7.
- Franz Aurenhammer, "Voronoi Diagrams — A Survey of a Fundamental Geometric Data Structure,"
  *ACM Computing Surveys* 23(3), 1991.
