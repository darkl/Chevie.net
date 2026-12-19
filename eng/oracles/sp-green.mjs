// Odd-characteristic generalized Green tables. See PROVENANCE.md for licenses.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(),
  'b571793bf14802032bca49727c4fa7492c8331e7');
const { greenTable, rootdatum, unipotentClasses } = await import(pathToFileURL(resolve(root, 'dist/index.js')));
const { source, cases } = JSON.parse(readFileSync(resolve(root, 'test/fixtures/oracles/classical-sp.json'), 'utf8'));
assert.equal(source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
const references = cases.filter(c => c.family === 'sp');
assert.equal(references.length, 7);

// Sparse ascending terms, in v for Green entries and q for class sizes.
function terms(p, step) {
  assert(p.valuation >= 0);
  const result = [];
  for (let e = 0; e <= p.degree * step; e++) {
    const value = String(p.coefficient(e / step));
    if (value !== '0') result.push([e, value]);
  }
  return result;
}

function fromOracle(poly, stride) {
  return poly.map(([e, a, b]) => {
    assert.equal(b, '0');
    assert.equal(e % stride, 0);
    return [e / stride, a];
  });
}

const tables = [];
for (let dimension = 2; dimension <= 12; dimension += 2) {
  const classes = unipotentClasses(rootdatum('sp', dimension), 3);
  const t = greenTable(classes, { squareRoots: true });
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 2)));
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, c.rationalClasses.map(([i]) => c.geometricClasses[i].partition));
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 1))));
  }
  console.log(dimension, rowNames.length, columnNames.length);
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions, columnPartitions,
    classes: t.classes, classSizes, values });
}

const target = new URL('../../tests/Chevie.Tests/Fixtures/sp-green.json', import.meta.url);
const encoded = tables.map(({values, ...axes}) =>
  JSON.stringify(axes).slice(0, -1) + ',"values":[\n' + values.map(row => JSON.stringify(row)).join(',\n') + '\n]}');
writeFileSync(target, '[\n' + encoded.join(',\n') + '\n]\n');
