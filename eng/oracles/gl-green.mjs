// Generate from the built public TsChevie API. See PROVENANCE.md for licenses.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = 'b571793bf14802032bca49727c4fa7492c8331e7';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const { greenTable, rootdatum } = await import(pathToFileURL(resolve(root, 'dist/index.js')));
const oracles = ['type-a', 'type-a-higher'].flatMap(name => {
  const file = resolve(root, 'test/fixtures/oracles', name + '.json');
  const { source, cases } = JSON.parse(readFileSync(file, 'utf8'));
  assert.equal(source.revision, '00aacd4d90da277a3ea1567802c254d94c052cc9');
  return cases.filter(c => c.family === 'gl' && c.fieldSize === 'symbolic');
});

// Encode each polynomial as a dense list of decimal integers starting at q^0.
function coefficients(p) {
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
}

function fromOracle(terms) {
  const result = Array((terms.at(-1)?.[0] ?? -1) + 1).fill('0');
  for (const [degree, a, b] of terms) {
    assert.equal(b, '0');
    result[degree] = a;
  }
  return result;
}

const tables = [];
for (let n = 1; n <= 10; n++) {
  const t = greenTable(rootdatum('gl', n));
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const values = t.scalar.map(row => row.map(coefficients));
  const classSizes = t.cardClass.map(coefficients);
  if (n >= 2 && n <= 9) {
    const oracle = oracles.find(c => c.dimension === n);
    assert.deepEqual(rowPartitions, oracle.torusPartitions);
    assert.deepEqual(columnPartitions, oracle.classPartitions);
    assert.deepEqual(values, oracle.green.map(row => row.map(fromOracle)));
    assert.deepEqual(classSizes, oracle.classSizes.map(fromOracle));
  }
  tables.push({ n, rowNames, columnNames, rowPartitions, columnPartitions, classSizes, values });
}

const target = new URL('../../tests/Chevie.Tests/Fixtures/gl-green.json', import.meta.url);
writeFileSync(target, '[\n' + tables.map(t => JSON.stringify(t)).join(',\n') + '\n]\n');
