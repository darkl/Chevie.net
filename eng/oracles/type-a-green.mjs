// Generate from the built public TsChevie API. See PROVENANCE.md for licenses.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = 'b571793bf14802032bca49727c4fa7492c8331e7';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const { greenTable, unipotentValues, rootdatum } = await import(pathToFileURL(resolve(root, 'dist/index.js')));

export { unipotentValues };

// Encode each polynomial as a dense list of decimal integers starting at q^0.
function coefficients(p) {
  if (p.coefficients.length === 0) return [];
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
}

export function oracle(name) {
  return JSON.parse(readFileSync(resolve(root, 'test/fixtures/oracles', name + '.json'), 'utf8'));
}

export function generate(family, file, verify, readTable = greenTable) {
  const tables = [];
  for (let n = 1; n <= 10; n++) {
    const t = readTable(rootdatum(family, n));
    const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
    const values = t.scalar.map(row => row.map(coefficients));
    const classSizes = t.cardClass.map(coefficients);
    const table = { n, rowNames, columnNames, rowPartitions, columnPartitions, classSizes, values };
    verify(table);
    tables.push(table);
  }

  const target = new URL('../../tests/Chevie.Tests/Fixtures/' + file, import.meta.url);
  writeFileSync(target, '[\n' + tables.map(t => JSON.stringify(t)).join(',\n') + '\n]\n');
}
