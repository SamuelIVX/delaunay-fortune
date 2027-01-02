# delaunay-fortune

A from-scratch **C++17** implementation of **Fortune's `O(n log n)` sweepline algorithm** for 2D Voronoi diagrams and their dual Delaunay triangulations — built with zero external geometry libraries.

**Live 3D Demo:** [samuelivx.github.io/delaunay-fortune](https://samuelivx.github.io/delaunay-fortune/) · **Evidence Report:** [reports/5m-report.md](reports/5m-report.md) (5,000,000 fuzz runs, 0 mismatches) · **Latest Release:** [v1.1.1](https://github.com/SamuelIVX/delaunay-fortune/releases/tag/v1.1.1)

---

## Results (`v1.1.1`)

| Check | Result |
|---|---|
| Differential fuzzing (5 generators, `n ∈ [5, 28]`, seed `20270808`) | **5,000,000** `Status::Ok` runs · **0** overflows · **0** mismatches |
| Degeneracy survival matrix | **10 / 10** categories pass |
| ε-scale & extreme-shift regressions (`fortune_epsilon_test`) | **202 / 202** pass (`audit_4pt`, 1-ULP `y`-ties, `1e-14`/`1e-15` cocircular, near-horizontal, `1e15`-shifted, clipped DCEL validation) |
| Fortune growth fit (random, `n = 1k → 10k`) | Slope **0.93–0.97** (`consistent` with `O(n log n)`) |
| Oracle growth fit (clustered, `n = 1k → 10k`) | Slope **1.90** (`consistent` with `O(n²)`) |
| Robust vs `fast_only` cancellation demo | `fast_wrong: true` · `robust_ok: true` |

### Scaling Benchmarks (after F3/F4 & flat storage, `-O2 -ffp-contract=off`)

| Workload | n | Before (ms) | After (ms) | Notes |
|---|---:|---:|---:|---|
| `uniform` | 10,000 | 304.98 | 270.61 | -11% |
| `uniform` | 50,000 | 1,520.82 | 1,375.31 | -10% |
| `uniform` | 100,000 | 3,223.25 | 2,849.03 | -12% |
| `uniform` | 200,000 | 6,776.55 | 6,715.53 | single-run variance (~1–17% vs PR #13) |
| `grid` | 22,500 | 394.95 | 391.27 | `O(V log V)` sweep |
| `two_column` | 5,000 | 36.94 | 21.12 | **1.75× faster** |
| `two_column` | 10,000 | 94.04 | 44.74 | **2.10× faster** |
| `two_column` | 20,000 | 277.75 | 92.05 | **3.02× faster** (linear) |

*Note:* Profiling on 50K uniform points showed `legalize` (reconcile + repair + link) accounts for only **4%** of runtime (`56 ms` of `1,384 ms`); the remaining **96%** is the sweepline core itself.

---

## The Problem & Approach

Naive floating-point implementations of Fortune's algorithm usually pass random-input tests and then silently break on structured inputs: regular grids, cocircular points, collinear runs, duplicate sites, and `y`-coordinate ties. A single rounding flip in `orient2d` or `incircle` sends the sweep down a topologically impossible branch.

This repo tackles that directly with two design rules:

1. **Exact predicate signs (`src/geo/`):** `orient2d` and `incircle` escalate from fast `double` (Stage A) → Shewchuk floating-point expansions (Stage B) → arbitrary-precision base-`2^32` dyadic fallback (Stage C). A thread-local `geo::set_fast_only(bool)` toggle lets the evidence harness demonstrate where plain `double` breaks. (Post-sweep vertex welding and cocircular reconciliation live in `src/fortune/legalize.{hpp,cpp}`.)
2. **An independent reference oracle:** A simpler `O(n²)` Bowyer–Watson triangulator was built first (`src/oracle/`). Fortune's dual is checked edge-for-edge against the oracle on random and degenerate inputs, both before and after bounding-box clipping.

> **Why Fortune's?** It is deliberately *not* the easiest or fastest route in practice — Bowyer–Watson and randomized-incremental implementations often win on wall-clock speed and simplicity. Fortune's was chosen here for the interesting parts: the parabolic beach line, site/circle event coordination, and floating-point robustness.

---

## What's Included

| Module | Path | Role |
|---|---|---|
| **Predicates & SoS** | `src/geo/` | 3-stage `orient2d` / `incircle`, ties-to-even `circumcenter`, shared `dedup`, `sos_compare`, `cocircular_diagonal_uses_ac`, and `set_fast_only(bool)` |
| **Bowyer–Watson Oracle** | `src/oracle/` | `O(n²)` incremental Delaunay triangulator with symbolic infinity, canonical flip worklist, empty-circumcircle & Euler checks |
| **DCEL** | `src/dcel/` | Index-based half-edge structure with rays, tombstones, topology/Euler validator, and Delaunay dual extractor |
| **Sweepline Core, Legalize & Clipping** | `src/fortune/` | Binary-heap event queue, AVL beach line (`SnapshotCallback`), Sterbenz origin shift, rescaled breakpoint solver, extracted `legalize.{hpp,cpp}` (`O(V log V)` welding, flat-storage Lawson flips, circumcenter reconstruction), exact-bisector Liang–Barsky box clipper |
| **SVG & JSON Export** | `src/viz/` | Deterministic SVG 1.1 renderer (`render_voronoi`, `render_delaunay`, `render_overlay`) and shared Fortune-dual JSON exporter (`json_export.{hpp,cpp}`, `schema_version: 1`) |
| **WebAssembly Viewer** | `docs/viewer.html`, `docs/wasm/`, `tools/wasm_bridge.cpp` | C++17 Fortune compiled with Emscripten (`-O2 -ffp-contract=off`) for live in-browser generation with Three.js (SRI-pinned `0.160.0`) and JS preview fallback |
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

## Audit Status & Scope Notes

All findings from the 2027-01-01 independent code audit against `83ac35f` have been resolved across **PRs #11–#16**:

1. **ε-scale degeneracies & `1e15`-shifted points (fixed):** global exact dual-graph Lawson-flip legalization (`src/fortune/legalize.{hpp,cpp}`), single-flip circumcenter reconstruction, Sterbenz coordinate shifting for far-from-origin inputs, and exact-bisector clipping for far-outside rays/segments. Verified in `test/fortune_epsilon_test.cpp` (202/202 passing, including clipped DCEL validation).
2. **Quadratic shared-`x` vertex welding (fixed):** `reconcile_cocircular_diagonals` now uses an `O(V log V)` sliding `(x, y)` sweep with an expiry min-heap, eliminating quadratic scaling on two-column and grid inputs.
3. **5M fuzz campaign scope:** 5 generators with overall `n ∈ [5, 28]` (uniform/grid-snapped `[5, 25]`, clustered `[8, 28]`, cocircular/collinear perturbed `[5, 20]`); only the two perturbed generators add jitter drawn from `U(-1e-9, 1e-9)`. The growth fit spans one decade (`n = 1k → 10k`).
4. **3D viewer provenance (fixed):** the embedded default scene and `render_main --json` export cells and `delaunay` triangles from Fortune's own dual via `viz::json::extract_fortune_triangles` (`schema_version: 1`). **Generate new** runs C++17 Fortune compiled to WebAssembly (`docs/wasm`, rebuilt with `scripts/build-wasm.sh`) when loaded, falling back to a lightweight JS preview helper if WASM is unavailable. Three.js `0.160.0` is pinned with SHA-384 SRI hashes in the import map.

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
