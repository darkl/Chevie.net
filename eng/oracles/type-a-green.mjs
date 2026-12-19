import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { greenTable, rootdatum } from './ts-reference.mjs';

// Encode each polynomial as a dense list of decimal integers starting at q^0.
function coefficients(p) {
  if (p.coefficients.length === 0) return [];
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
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
