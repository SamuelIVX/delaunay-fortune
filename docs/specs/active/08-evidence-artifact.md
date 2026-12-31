# Spec: Evidence Artifact — Fuzzing Campaign, Degeneracy Matrix & Performance Study

## Objective
Produce the reproducible proof report turning "I implemented Fortune's" into "I implemented
Fortune's *and proved it robust*": (1) a fuzzing campaign of `>= 5,000,000` random + adversarial
inputs with zero mismatches against the oracle, (2) a degenerate-category survival matrix, (3) an
`n`-vs-wall-clock curve comparing Fortune's `O(n log n)` slope against the oracle's `O(n²)`, and
(4) a `--robust` vs `--fast` demonstration using spec 01's `geo::set_fast_only(bool)` toggle.

## Scope
- Package / Module: `delaunay-fortune` / `bench/`, `test/evidence/`, `reports/`
- Modifies:
  - Creates: `bench/benchmark.cpp`, `test/evidence/fuzz_campaign.cpp`,
    `test/evidence/degeneracy_matrix.cpp`, `test/evidence/robust_vs_fast.cpp`,
    `tools/report_gen.cpp`, `reports/.gitkeep`, `reports/TEMPLATE.md`
- Off-limits: everything under `src/**` (`01`–`07`) and `test/differential_test.cpp` (`05`). This
  spec measures the finished system; any bug found is fixed in the owning spec.

## Non-Goals
- No new algorithm or correctness logic under `src/**`.
- No micro-optimization of the sweep.
- No claims beyond what measured numbers show — the report must state honestly that Bowyer–Watson /
  randomized-incremental often outperform Fortune's in practice.

## Invariants
1. `src/**` is never modified to make a campaign pass; mismatches trigger fixes in owning specs.
2. Every campaign run is seeded and deterministic (identical seed yields identical pass/fail and
   failure artifacts).
3. `demonstrate_robust_vs_fast()` always restores `geo::set_fast_only(false)` before returning.

## Requirements
1. WHEN the fuzz campaign runs `>= 5,000,000` **compared (`Status::Ok`)** inputs (uniform,
   clustered, grid-snapped, cocircular-perturbed, collinear-perturbed), THE SYSTEM SHALL report zero
   triangulation mismatches between Fortune's dual (verified pre-clip and post-clip using spec 06's
   vertex-enclosing `bounding_box(sites, diagram)`) and the oracle (OC-3). Inputs returning
   `Status::UnsupportedOverflow` (or `bounding_box == std::nullopt`) are counted separately in
   `FuzzResult::overflows` and do not count toward the `5M` compared inputs. Cocircular inputs use
   the shared `geo::degeneracy::cocircular_diagonal_uses_ac` rule and zero-length degenerate dual
   edges (spec 05).
2. WHEN a mismatch is found, THE SYSTEM SHALL persist the exact failing input (seed + points) to
   `reports/failures/` for replay and fail the campaign.
3. WHEN the degeneracy matrix runs, THE SYSTEM SHALL execute square grid, hex grid, single
   cocircular ring, concentric rings, collinear run, all-collinear, exact duplicates, near
   duplicates, two-topmost-y ties, and three-topmost-y ties, recording pass/fail per category:
   `Status::Ok` categories pass iff `oracle::checks::same_edge_set(dual_edges, oracle_res.tri.edge_set())`
   is `true` AND `duplicates_removed` matches the oracle; `AllCollinear`/`TooFewPoints` categories
   pass iff both `status` and `duplicates_removed` match the oracle.
4. WHEN the performance study runs, THE SYSTEM SHALL time Fortune's and the oracle over
   `n in {10, 100, 1k, 10k, 100k, 1M}` (oracle capped where impractical) on uniform and clustered
   distributions, `>= 5` trials each, reporting median, p05, and p95.
5. WHEN timing data is fit over `n >= 1,000` (excluding small-`n` warm-up noise), THE SYSTEM SHALL
   report the actual measured log-log OLS slope and `t/(n log2 n)` coefficient of variation (CV).
   Verdict rule: Fortune's is **consistent** iff slope is in `[0.85, 1.25]` and CV `<= 0.35`,
   **failed** if slope `> 1.5`, otherwise **inconclusive**; Oracle (clustered) is **consistent** iff
   slope is in `[1.75, 2.25]`, **failed** if slope `< 1.5`, otherwise **inconclusive**.
6. WHEN `--robust` vs `--fast` runs, THE SYSTEM SHALL first compute and retain the oracle result
   with `geo::set_fast_only(false)` (robust mode), then run Fortune's with `geo::set_fast_only(true)`
   and again with `false` (restoring `false` via RAII guard), exhibiting at least one concrete
   input where `--fast` fails (mismatch, crash, or invalid output) while `--robust` matches the
   oracle.
7. WHEN the report is generated, THE SYSTEM SHALL emit a single Markdown file embedding the
   campaign seed and generator configuration (for both passing and failing runs), all tables, the
   growth fit and verdict, the robust-vs-fast case, the honest practice caveat, and optionally a
   spec-07 SVG.
8. WHEN regenerated from the same seeds and machine, THE SYSTEM SHALL reproduce correctness results
   identically.
9. WHEN run in CI, THE SYSTEM SHALL support a reduced count flag (e.g. `100k`) so it fits CI time
   budgets while keeping `5M` as the documented full target.
10. WHEN memory is measured, THE SYSTEM SHALL record peak RSS deltas across multiple input sizes
    (accounting for process baseline / isolated subprocess runs) and report the observed scaling
    honestly without presenting a single measurement as an asymptotic `O(n)` proof.

## Failure Modes & Edge Cases
1. WHEN `reports/failures/` does not exist during a mismatch, THE SYSTEM SHALL create the directory
   before writing the replayable failure artifact.
2. WHEN `--fast` causes an invalid/non-planar result instead of a clean mismatch, the harness SHALL
   catch/record that failure safely without crashing the report generator itself.
3. WHEN `geo::set_fast_only(true)` is set inside `demonstrate_robust_vs_fast()`, THE SYSTEM SHALL
   guarantee restoration to `false` via an RAII scope guard even if an exception is thrown.
4. WHEN peak RSS is queried across macOS vs Linux, THE SYSTEM SHALL account for platform units
   (`ru_maxrss` is bytes on macOS, KiB on Linux).

## Acceptance Criteria
1. Full `5,000,000` fuzz campaign reports `0` mismatches (and CI `100k` flag passes).
2. Injecting a known-bad build produces a replayable file under `reports/failures/`.
3. All 10 degeneracy matrix categories pass.
4. Generated Markdown report includes all required sections, seeds, serialized generator configs,
   measured growth fit/verdict (targeting `consistent` per README DoD; `inconclusive`/`failed`
   verdicts satisfy honest reporting without suppressing data), peak RSS scaling, and the
   robust-vs-fast failure case.

## Design
```cpp
namespace evidence {

struct Generator {
    std::string name;
    std::string config;   // complete serialized generator parameters (for R7 reproducibility)
    std::function<std::vector<geo::Point2>(std::mt19937&)> gen;
};

struct FuzzResult {
    std::uint64_t seed = 0;
    std::vector<std::pair<std::string, std::string>> generator_configs;  // (name, serialized config)
    std::uint64_t runs = 0, overflows = 0, mismatches = 0;
    std::vector<std::string> failure_paths;
};
FuzzResult run_fuzz(const std::vector<Generator>&, std::uint64_t count, std::uint64_t seed);

struct MatrixRow { std::string category; bool passed; std::string note; };
std::vector<MatrixRow> run_degeneracy_matrix();

struct TimingRow { std::string algo, dist; int n; double median_s, p05_s, p95_s; std::size_t peak_bytes; };
std::vector<TimingRow> run_timing_sweep(std::vector<int> ns, int trials);

struct RobustCase { std::vector<geo::Point2> input; bool fast_wrong; bool robust_ok; };
RobustCase demonstrate_robust_vs_fast();   // uses geo::set_fast_only(bool) from spec 01 (R6)

std::string generate_report(const FuzzResult&, const std::vector<MatrixRow>&,
                            const std::vector<TimingRow>&, const RobustCase&);

}  // namespace evidence
```

## Current State
- Specs 01–07 are specified, including `geo::set_fast_only(bool)` added to spec 01 (R14) to close
  the robust-vs-fast seam gap. `[assumed]` Falsified if any upstream spec is not merged first.
- No benchmark or report code exists. `[verified]` `bench/`, `test/evidence/`, `reports/` are empty.
- Peak RSS units differ between macOS (`mach_task_basic_info` / `ru_maxrss` bytes) and Linux
  (`ru_maxrss` KiB). `[verified]` Handle via `#ifdef __APPLE__`.

## Tests
- `fuzzCampaignZeroMismatch_5M_allGenerators (R1)`
- `mismatchPersistedAndReplayableAsRegression (R2)`
- `degeneracyMatrixAllCategoriesPass (R3)`
- `timingSweepCollectsBothAlgosAllSizes (R4)`
- `fortuneGrowthConsistentWithNLogN_oracleWithNSquared (R5)`
- `robustPathCorrectWhereFastPathFails (R6)` — assert `fast_wrong == true && robust_ok == true` and
  `geo::fast_only() == false` after return.
- `reportEmbedsAllSections (R7)`
- `campaignReproducibleFromSeed (R8)`
- `ciReducedCountFlagRespected (R9)`
- `peakMemoryReportedForLargestRun (R10)`

## Constraints
- Dependencies: `01`–`06` (certified pipeline), `05` (`test/differential_test.cpp`), and `07`
  (optional report SVG). Terminal spec — merges last.
- Backward compatibility: adds measurement/reporting code only; zero library API changes.
- Oracle Contract: certifies **OC-3** (`README.md`) at `>= 5M` scale.

## Context
- Jonathan Shewchuk, *DCG* 18 (1997).
- Steven Fortune, *Algorithmica* 2 (1987).
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 7.
