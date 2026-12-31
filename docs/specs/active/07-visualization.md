# Spec: Visualization & Debug Overlays

## Objective
Render the clipped Voronoi diagram and its Delaunay dual to a deterministic static image (SVG
primary, PNG optional), plus per-stage debug overlays (beach-line arcs at a given `sweep_y`, site
and circle events). Serves as both the shareable visual artifact and a debugging aid.

## Scope
- Package / Module: `delaunay-fortune` / `src/viz/` and `tools/`
- Modifies:
  - `src/viz/svg_writer.hpp`, `src/viz/svg_writer.cpp`
  - `src/viz/render.hpp`, `src/viz/render.cpp`
  - `tools/render_main.cpp`
  - `test/viz_test.cpp`
- Off-limits: `src/geo/**` (`01`), `src/oracle/**` (`02`), `src/dcel/**` (`03`), `src/fortune/**`
  (`04`/`05`/`06`). Visualization is strictly read-only.

## Non-Goals
- No interactive/real-time demo, mouse dragging, or animation loop (static images only).
- No new geometry computation — reads existing structures and `BeachLine::snapshot(sweep_y)`.
- No GPU or external plotting dependency; SVG emitted as plain text.

## Invariants
1. Rendering is strictly read-only over `Dcel`, `Triangulation`, and `BeachLine::snapshot`.
2. Identical inputs and options produce byte-for-byte identical SVG output (stable ordering, fixed
   numeric formatting, `.` locale).
3. Coordinate transforms preserve aspect ratio without clipping drawn content.

## Requirements
1. WHEN `render_voronoi(dcel, sites, opts)` is called on a clipped diagram and its site coordinates,
   THE SYSTEM SHALL emit valid SVG drawing every finite Voronoi edge, every site, and the bounding
   box.
2. WHEN `render_delaunay(triangulation, opts)` is called, THE SYSTEM SHALL draw every Delaunay edge
   and site as SVG.
3. WHEN both layers are requested, THE SYSTEM SHALL overlay Voronoi and Delaunay in visually
   distinct styles so duality is legible.
4. WHEN `opts.beachline` (captured from a live sweep via `fortune::build`'s optional
   `SnapshotCallback` in spec 04) and `opts.beachline_y` are supplied, THE SYSTEM SHALL draw the
   parabolic arcs and sweepline as a debug overlay (without attempting to reconstruct arcs from the
   clipped DCEL).
5. WHEN circle-event and site-event points are supplied, THE SYSTEM SHALL mark them distinctly.
6. WHEN `tools/render_main` is run with a sites file and output path, THE SYSTEM SHALL write the
   image and exit `0`; on malformed input it SHALL print a diagnostic and exit non-zero.
7. WHEN rendering `n = 10,000` sites, THE SYSTEM SHALL emit the SVG in under `2` seconds on a
   developer laptop.
8. WHEN coordinates map to image space, THE SYSTEM SHALL preserve aspect ratio and fit the bounding
   box within the canvas with configurable padding.
9. WHEN run twice with identical inputs/options, THE SYSTEM SHALL emit byte-for-byte identical SVG.
10. WHEN Voronoi and Delaunay layers are overlaid from a diagram clipped to the vertex-enclosing
    box `bounding_box(sites, diagram)`, THE SYSTEM SHALL satisfy full dual adjacency (each Delaunay
    edge corresponds to a Voronoi edge separating its two endpoint sites). For tight caller-supplied
    boxes that drop exterior edges, every retained Voronoi edge must map to an oracle Delaunay
    edge (subset adjacency). Geometric crossing is required only for bounded interior edges whose
    dual vertices lie on opposite sides of the Delaunay segment — hull rays on obtuse triangles
    (e.g. `(0,0),(2,0),(1,0.1)`) extend outward without crossing the Delaunay edge.

## Failure Modes & Edge Cases
1. WHEN `tools/render_main` receives a missing file, unreadable path, non-numeric coordinate, or
   unwritable output path, THE SYSTEM SHALL print a clear diagnostic to `stderr` and exit non-zero.
2. WHEN `world` box has zero width or height, `fit()` SHALL avoid division by zero and center the
   points safely inside the padded viewport.
3. WHEN a diagram with **zero sites** is passed to `render_voronoi` or `render_delaunay`, THE SYSTEM
   SHALL fall back to the default unit box `Box{0.0, 0.0, 1.0, 1.0}` and emit a valid minimal SVG
   containing the box. WHEN sites exist even with zero triangles (e.g., `n == 1` or `AllCollinear`),
   THE SYSTEM SHALL fit the bounding box to those site coordinates so every site is drawn.
4. WHEN `beachline_y` equals an arc's focus `y`, parabola sampling SHALL render the vertical ray
   without dividing by zero.

## Acceptance Criteria
1. All unit tests in `viz_test` pass, including determinism and duality-crossing checks.
2. `render_main` exits `0` on valid sites and non-zero with a diagnostic on malformed input.
3. `renders10kSitesUnder2s` completes under `2.0s`.
4. Byte-for-byte equality holds across repeated runs on identical inputs.

## Design
```cpp
namespace viz {

struct RenderOpts {
    int    width = 1000, height = 1000, padding = 20;
    bool   draw_voronoi = true, draw_delaunay = false, draw_sites = true, draw_box = true;
    std::optional<double>                      beachline_y;
    const std::vector<fortune::ArcSnapshot>*   beachline     = nullptr;
    const std::vector<geo::Point2>*            circle_events = nullptr;
    const std::vector<geo::Point2>*            site_events   = nullptr;
};

std::string render_voronoi (const dcel::Dcel& clipped,
                            const std::vector<geo::Point2>& sites,
                            const RenderOpts&);
std::string render_delaunay(const oracle::Triangulation&, const RenderOpts&);
std::string render_overlay (const dcel::Dcel& clipped,
                            const oracle::Triangulation& dual, const RenderOpts&);

struct View { double sx, sy, tx, ty; geo::Point2 map(const geo::Point2&) const; };
View fit(const fortune::clip::Box& world, const RenderOpts&);

}  // namespace viz
```

## Current State
- Specs 02, 04 (`BeachLine::snapshot`), and 06 (`fortune::clip::Box`, clipped `Dcel`) are
  specified. `[assumed]` Falsified if any upstream seam is missing.
- No rendering code exists. `[verified]` `src/viz/` and `tools/` are empty.

## Tests
- `emitsValidSvg_voronoiEdgesSitesBox (R1)`
- `emitsValidSvg_delaunayEdges (R2)`
- `overlayDrawsBothLayersDistinctly (R3)`
- `beachLineOverlayDrawsArcsAndSweepline (R4)`
- `eventPointsMarkedDistinctly (R5)`
- `cliWritesImageAndExitCodes (R6)`
- `renders10kSitesUnder2s (R7)`
- `aspectRatioPreservedContentNotClipped (R8)` — kill `sx != sy` aspect distortion mutant.
- `svgOutputDeterministicAcrossRuns (R9)`
- `delaunayEdgeCrossesDualVoronoiEdge (R10)`

## Constraints
- Dependencies: `06-unbounded-cell-clipping.md`, `02-bowyer-watson-oracle.md`,
  `04-fortune-sweepline-core.md` (`BeachLine::snapshot`). Read-only over `03`, `05`.
- Backward compatibility: purely additive and read-only.
- Oracle Contract: visually verifies Voronoi/Delaunay duality corresponding to **OC-3**.

## Context
- de Berg et al., *Computational Geometry* (3rd ed.), Ch. 7.
- W3C SVG 1.1 specification.
