#!/usr/bin/env bash
# Build the C++17 Fortune sweepline + exact Shewchuk predicates to WebAssembly for docs/viewer.html.
# Requires Emscripten (`em++`) on PATH. Preserves `-ffp-contract=off` for predicate error bounds.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT_DIR="${ROOT}/docs/wasm"
mkdir -p "${OUT_DIR}"

em++ -std=c++17 -O2 -ffp-contract=off -DNDEBUG \
  -DDF_REQUIRE_NO_FP_CONTRACT=1 \
  -I"${ROOT}/src" \
  "${ROOT}/tools/wasm_bridge.cpp" \
  "${ROOT}/src/geo/predicates.cpp" \
  "${ROOT}/src/geo/degeneracy.cpp" \
  "${ROOT}/src/dcel/dcel.cpp" \
  "${ROOT}/src/dcel/to_triangulation.cpp" \
  "${ROOT}/src/fortune/breakpoint.cpp" \
  "${ROOT}/src/fortune/event_queue.cpp" \
  "${ROOT}/src/fortune/beachline.cpp" \
  "${ROOT}/src/fortune/fortune.cpp" \
  "${ROOT}/src/fortune/clip.cpp" \
  "${ROOT}/src/viz/json_export.cpp" \
  -sMODULARIZE=1 \
  -sEXPORT_ES6=1 \
  -sENVIRONMENT=web,node \
  -sALLOW_MEMORY_GROWTH=1 \
  -sEXPORTED_FUNCTIONS='["_compute_diagram_json","_malloc","_free"]' \
  -sEXPORTED_RUNTIME_METHODS='["UTF8ToString","HEAPF64"]' \
  -o "${OUT_DIR}/fortune.js"

echo "Built ${OUT_DIR}/fortune.js and ${OUT_DIR}/fortune.wasm"
ls -lh "${OUT_DIR}/fortune.js" "${OUT_DIR}/fortune.wasm"
