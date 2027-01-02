// Smoke test for the committed WebAssembly Fortune engine (docs/wasm/fortune.{js,wasm}).
import assert from 'node:assert/strict';
import fs from 'node:fs';
import vm from 'node:vm';
import createFortuneModule from '../docs/wasm/fortune.js';

const html = fs.readFileSync(new URL('../docs/viewer.html', import.meta.url), 'utf8');
const f1 = html.match(/function isFinitePoint[\s\S]*?\n    \}/)[0];
const f2 = html.match(/function isValidDataset[\s\S]*?\n    \}/)[0];
const ctx = {};
vm.runInNewContext(`${f1}\n${f2}`, ctx);
const { isValidDataset } = ctx;

const mod = await createFortuneModule();

function runWasm(sites) {
  const count = sites.length;
  const ptr = mod._malloc(count * 2 * 8);
  assert.ok(ptr !== 0, 'wasm _malloc failed');
  try {
    const view = new Float64Array(mod.HEAPF64.buffer, ptr, count * 2);
    for (let i = 0; i < count; i++) {
      view[i * 2] = sites[i][0];
      view[i * 2 + 1] = sites[i][1];
    }
    const outPtr = mod._compute_diagram_json(ptr, count);
    return JSON.parse(mod.UTF8ToString(outPtr));
  } finally {
    mod._free(ptr);
  }
}

function edgeSet(tris) {
  const s = new Set();
  for (const [a, b, c] of tris) {
    for (const [u, v] of [[a, b], [b, c], [c, a]]) {
      s.add(u < v ? `${u},${v}` : `${v},${u}`);
    }
  }
  return s;
}

// 1. General 7-site sample.
const sample = runWasm([[0, 0], [4, 0], [4, 4], [0, 4], [2, 1.5], [1, 3], [3, 3]]);
assert.equal(sample.schema_version, 1);
assert.equal(sample.provenance, 'fortune-wasm');
assert.equal(isValidDataset(sample), true);
assert.equal(sample.delaunay.length, 8);

// 2. Cocircular 4-site square must produce exactly one of the two valid non-overlapping triangulations.
const sq = runWasm([[0, 0], [1, 0], [1, 1], [0, 1]]);
assert.equal(isValidDataset(sq), true);
const canonTris = sq.delaunay
  .map(t => [...t].sort((a, b) => a - b).join(','))
  .sort()
  .join('|');
assert.ok(
  canonTris === '0,1,2|0,2,3' || canonTris === '0,1,3|1,2,3',
  `unexpected square triangulation: ${canonTris}`
);

// 3. F1 audit 4-pt minimal counterexample — verifies exact predicates inside WebAssembly.
const audit4 = runWasm([
  [1.2987270062683692, 1.0000000000000002],
  [-0.9954912767091727, 1.0],
  [-1.686317615221644, 1.0],
  [-3.4271563936470244, 1.0000000000000002],
]);
assert.equal(isValidDataset(audit4), true);
const edges = edgeSet(audit4.delaunay);
assert.equal(edges.has('1,3'), true, 'audit_4pt must contain exact diagonal (1,3)');
assert.equal(edges.has('0,2'), false, 'audit_4pt must not contain flipped diagonal (0,2)');

// 4. Error handling.
const tooFew = runWasm([[0, 0], [1, 0]]);
assert.ok(tooFew.error, 'expected error for < 3 sites');

console.log('wasm_smoke_test: all checks passed.');
