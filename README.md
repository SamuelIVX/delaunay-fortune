# delaunay-fortune

A from-scratch **C++17** implementation of **Fortune's `O(n log n)` sweepline algorithm** for 2D Voronoi diagrams and their dual Delaunay triangulations — built with zero external geometry libraries.

**Live 3D Demo:** [samuelivx.github.io/delaunay-fortune](https://samuelivx.github.io/delaunay-fortune/) · **Evidence Report:** [reports/5m-report.md](reports/5m-report.md) (5,000,000 fuzz runs, 0 mismatches) · **Latest Release:** [v1.0.0](https://github.com/SamuelIVX/delaunay-fortune/releases/tag/v1.0.0)

---

## Results (`v1.0.0`)

| Check | Result |
|---|---|
| Differential fuzzing (5 generators, `n ∈ [5, 28]`, seed `20270808`) | **5,000,000** `Status::Ok` runs · **0** overflows · **0** mismatches |
| Degeneracy survival matrix | **10 / 10** categories pass |
| Fortune growth fit (random, `n = 1k → 10k`) | Slope **0.93–0.97** (`consistent` with `O(n log n)`) |
| Oracle growth fit (clustered, `n = 1k → 10k`) | Slope **1.90** (`consistent` with `O(n²)`) |
| Robust vs `fast_only` cancellation demo | `fast_wrong: true` · `robust_ok: true` |

---

## The Problem & Approach

Naive floating-point implementations of Fortune's algorithm usually pass random-input tests and then silently break on structured inputs: regular grids, cocircular points, collinear runs, duplicate sites, and `y`-coordinate ties. A single rounding flip in `orient2d` or `incircle` sends the sweep down a topologically impossible branch.

This repo tackles that directly with two design rules:

1. **Exact predicate signs (`src/geo/`):** `orient2d` and `incircle` escalate from fast `double` (Stage A) → Shewchuk floating-point expansions (Stage B) → arbitrary-precision base-`2^32` dyadic fallback (Stage C). A thread-local `geo::set_fast_only(bool)` toggle lets the evidence harness demonstrate where plain `double` breaks. (The sweepline driver, vertex welding, and tie repair in `src/fortune/fortune.cpp` currently still use relative tolerances of `1e-12` and `1e-10` — see **Known Limitations** below.)
2. **An independent reference oracle:** A simpler `O(n²)` Bowyer–Watson triangulator was built first (`src/oracle/`). Fortune's dual is checked edge-for-edge against the oracle on random and degenerate inputs, both before and after bounding-box clipping.

> **Why Fortune's?** It is deliberately *not* the easiest or fastest route in practice — Bowyer–Watson and randomized-incremental implementations often win on wall-clock speed and simplicity. Fortune's was chosen here for the interesting parts: the parabolic beach line, site/circle event coordination, and floating-point robustness.

---

## What's Included

| Module | Path | Role |
|---|---|---|
| **Predicates & SoS** | `src/geo/` | 3-stage `orient2d` / `incircle`, ties-to-even `circumcenter`, shared `dedup`, `sos_compare`, `cocircular_diagonal_uses_ac`, and `set_fast_only(bool)` |
| **Bowyer–Watson Oracle** | `src/oracle/` | `O(n²)` incremental Delaunay triangulator with symbolic infinity, canonical flip worklist, empty-circumcircle & Euler checks |
| **DCEL** | `src/dcel/` | Index-based half-edge structure with rays, tombstones, topology/Euler validator, and Delaunay dual extractor |
| **Sweepline Core & Clipping** | `src/fortune/` | Binary-heap event queue, AVL beach line (`SnapshotCallback`), rescaled breakpoint solver, vertex welding, cocircular dual markers, Liang–Barsky box clipper |
| **SVG Renderer** | `src/viz/` | Read-only deterministic SVG 1.1 renderer (`render_voronoi`, `render_delaunay`, `render_overlay`), beach-line parabola and event overlays |
| **CLI Tools** | `tools/` | `render_main` (sites file → SVG) and `report_gen` (fuzzing, degeneracy matrix, benchmarks, Markdown report) |
| **Evidence Harness** | `bench/`, `test/evidence/` | 5-generator differential fuzzer, 10-category degeneracy matrix, isolated-process (`fork`/`wait4`) peak RSS benchmark, `fast_only` cancellation demo |

---

## Prerequisites

- **C++17 compiler** (GCC, Clang, or Apple Clang)
- **CMake 3.16+**
- **Platforms:** Linux and macOS are verified in CI (`build-and-test`, `sanitizers`, `format`, CodeQL)

> **Floating-point note:** CMake enforces `-O2 -ffp-contract=off` globally so fused multiply-add (FMA) cannot break Shewchuk's error bounds.

---

## Quick Start

### 1. Build & run tests

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

### 2. Render a Voronoi + Delaunay SVG (or export JSON for 3D)

```bash
printf "0 0\n4 0\n2 4\n2 1\n" > sites.txt
./build/render_main sites.txt diagram.svg --overlay
./build/render_main sites.txt diagram.json --json
```

Input files take one `x y` coordinate pair per line (`#` comments and blank lines are ignored).
Open the live **[3D viewer](https://samuelivx.github.io/delaunay-fortune/)** (or [docs/viewer.html](docs/viewer.html) locally) to explore **Extruded Voronoi Prisms**, **Paraboloid Lifting**, and **3D Beach-Line Cones** — with a browser-side **Generate new** control, JSON loader, Blueprint Studio (dark) / Alabaster & Sage (light) theme toggle, and a collapsible draggable control dot.

### 3. Run the evidence report

```bash
# Quick CI-sized run
./build/report_gen --count 100000 --trials 5 --out reports/latest.md

# Full 5M-case differential fuzz campaign
./build/report_gen --count 5000000 --trials 5 --out reports/5m-report.md
```

---

## Correctness Contracts

- **OC-1 (Predicates):** `geo::orient2d` and `geo::incircle` match an independent test-only `BigRational` reference (`test/exact/exact_reference.hpp`, never linked into `geo`) on 100% of mixed uniform and near-degenerate tests.
- **OC-2 (Oracle):** `oracle::triangulate` satisfies global empty circumcircles and Euler's formula `V − E + F = 2` on `Status::Ok` inputs.
- **OC-3 (Differential Equivalence):** Target contract for supported `Status::Ok` inputs (`|x|, |y| <= 1e75`, `n >= 3` deduplicated sites): Fortune's dual matches the oracle edge-for-edge both pre-clip and post-clip on `bounding_box(sites, diagram)`. Overflows return `Status::UnsupportedOverflow` / `std::nullopt` and are counted separately. **Note:** independent ε-scale auditing identified edge cases where OC-3 currently fails (see below).

## Known Limitations (Tracked)

An independent code audit against `83ac35f` confirmed `OC-1` (exact predicates, 100K/0 mismatches) and `OC-2` (oracle validity), and surfaced four concrete gaps being addressed next:

1. **ε-scale degeneracies (`OC-3` gap):** 1-ULP `y`-ties, `1e-14`/`1e-15` near-cocircular jitter, and `1e15`-shifted inputs can mismatch the oracle because `locate_arc_above` compares `site.x` directly against floating-point breakpoints (no tolerance), the `y_bot` enqueue check uses a `1e-12` relative tolerance, and `repair_near_tied_edges` only inspects short edges (`<= 1e-10` relative).
2. **Quadratic vertex welding on shared-`x` inputs:** `reconcile_cocircular_diagonals` sorts by `x` only, so two-column point sets with all Voronoi vertices on one vertical line degrade to `O(V²)`. On random inputs it remains near-linear.
3. **5M fuzz campaign scope:** 5 generators with overall `n ∈ [5, 28]` (uniform/grid-snapped `[5, 25]`, clustered `[8, 28]`, cocircular/collinear perturbed `[5, 20]`); only the two perturbed generators add jitter drawn from `U(-1e-9, 1e-9)`. The growth fit spans one decade (`n = 1k → 10k`).
4. **3D viewer provenance:** the embedded default scene and `render_main --json` export cells and `delaunay` triangles from Fortune's own dual via `viz::json::extract_fortune_triangles` (`schema_version: 1`). **Generate new** runs C++17 Fortune compiled to WebAssembly (`docs/wasm`, rebuilt with `scripts/build-wasm.sh`) when loaded, falling back to a lightweight JS preview helper if WASM is unavailable.

---

## Testing & Verification

| Check | What it verifies |
|---|---|
| `predicates_test`, `degeneracy_test`, `predicate_fuzz` | Adaptive/exact predicates, subnormal rounding, SoS, dedup, 1M predicate checks |
| `bowyer_watson_test` | Oracle empty circumcircles, Euler, convex hull coverage |
| `dcel_test` | Twin/origin/target consistency, face cycles, Euler validator |
| `fortune_core_test`, `fortune_degeneracy_test`, `differential_test` | Sweepline core, vertex welding, cocircular canonicalization, 10-category matrix |
| `clip_test` | Ray/segment clipping, boundary closure, OC-3 post-clip, extreme scales |
| `viz_test` | Deterministic SVG output, aspect ratio, overlays, 10k sites < 2.0s, dual crossings |
| `evidence_test` | Reproducible fuzzing, failure persistence, matrix, isolated RSS, `fast_only` demo |

Formatting is enforced in CI with `clang-format --dry-run --Werror` (`.clang-format`: 4-space indent, 100-column limit). ASan/UBSan runs with `-fno-sanitize-recover=undefined`.

---

## Documentation

- **Specs (01–08):** [docs/specs/active/](docs/specs/active/)
- **Report template:** [reports/TEMPLATE.md](reports/TEMPLATE.md)
- **CI workflows:** [.github/workflows/](.github/workflows/) (shared baseline from [SamuelIVX/workflows](https://github.com/SamuelIVX/workflows) + local C++17 CI and CodeQL)

## Tech Stack

C++17 · CMake · CTest · ASan/UBSan · `clang-format` · CodeQL · GitHub Actions · Zero external geometry dependencies.
