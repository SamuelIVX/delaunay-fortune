// Smoke test for docs/viewer.html's isValidDataset validator and schema_version contract.
import assert from 'node:assert/strict';
import fs from 'node:fs';
import vm from 'node:vm';

const html = fs.readFileSync(new URL('../docs/viewer.html', import.meta.url), 'utf8');
const fnMatch = html.match(/function isFinitePoint[\s\S]*?\n    \}/);
assert.ok(fnMatch, 'Could not locate isFinitePoint/isValidDataset in docs/viewer.html');
const validMatch = html.match(/function isValidDataset[\s\S]*?\n    \}/);
assert.ok(validMatch, 'Could not locate isValidDataset in docs/viewer.html');

const ctx = {};
vm.runInNewContext(`${fnMatch[0]}\n${validMatch[0]}`, ctx);
const { isValidDataset } = ctx;

const sample = {
  schema_version: 1,
  provenance: 'fortune-dual',
  box: { xmin: 0, ymin: 0, xmax: 10, ymax: 10 },
  sites: [[0, 0], [1, 0], [0, 1]],
  cells: [{ site: 0, poly: [[0, 0], [1, 0], [0, 1]] }],
  delaunay: [[0, 1, 2]],
  voronoi_edges: [],
};

assert.equal(isValidDataset(sample), true, 'valid v1 dataset should pass');
const legacy = { ...sample };
delete legacy.schema_version;
assert.equal(isValidDataset(legacy), true, 'legacy dataset without schema_version should pass');
assert.equal(isValidDataset({ ...sample, schema_version: 2 }), false, 'unknown schema_version must fail');
assert.equal(isValidDataset(null), false, 'null must fail');
assert.equal(isValidDataset([]), false, 'array must fail');
assert.equal(isValidDataset({ ...sample, sites: [[0, NaN], [1, 0], [0, 1]] }), false, 'NaN site must fail');
assert.equal(isValidDataset({ ...sample, delaunay: [[0, 1, 99]] }), false, 'out-of-range tri index must fail');
assert.equal(isValidDataset({ ...sample, cells: [{ site: -1, poly: [[0, 0]] }] }), false, 'negative cell site must fail');

assert.ok(html.includes('"schema_version": 1'), 'DEFAULT_DATA should declare schema_version: 1');
assert.ok(!html.includes('alert('), 'docs/viewer.html should not use blocking alert()');
assert.ok(html.includes('JS preview helper'), 'Generate new should disclose JS preview helper');
assert.ok(html.includes('MAX_JSON_BYTES'), 'docs/viewer.html should enforce JSON upload size cap');

console.log('viewer_schema_test: all checks passed.');
