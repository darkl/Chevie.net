// Nonsplit SO(2n) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { fromOracle, terms, save } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses } from './ts-reference.mjs';

const reference = oracle('twisted-d-values');
assert.equal(reference.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
assert.throws(() => rootdatum('so-', 2), /at least 4/);

const tables = [];
for (const dimension of [4, 6, 8, 10, 12]) {
  const t = greenTable(unipotentClasses(rootdatum('so-', dimension), 3));
  const { rowNames, columnNames, rowPartitions, columnPartitions, classes } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  assert.equal(t.rowDegeneracies, undefined);
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  if (dimension >= 8) {
    const c = reference.cases.find(c =>
      c.family === 'so-' && c.dimension === dimension && c.characteristic === 0);
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(classes, c.rationalClasses);
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 2))));
  }
  console.log('SO-', dimension, rowNames.length, columnNames.length);
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    columnPartitions, classes, classSizes, values });
}
save('so-minus-green.json', tables);
