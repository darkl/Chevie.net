// Nonsplit SO(2n) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { fromOracle, terms, save } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

const reference = oracle('twisted-d-values');
assert.equal(reference.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
assert.throws(() => rootdatum('so-', 2), /at least 4/);

const tables = [], characters = [];
for (const dimension of [4, 6, 8, 10, 12]) {
  const data = unipotentClasses(rootdatum('so-', dimension), 3);
  const t = greenTable(data);
  const u = unipotentValues(data);
  const { rowNames, columnNames, rowPartitions, columnPartitions, classes } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  assert.equal(t.rowDegeneracies, undefined);
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  // Share columns only after verifying both ordered axes and cardinalities.
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), classSizes);
  if (dimension >= 8) {
    const c = reference.cases.find(c =>
      c.family === 'so-' && c.dimension === dimension && c.characteristic === 0);
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 2))));
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(classes, c.rationalClasses);
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 2))));
  }
  console.log('SO-', dimension, rowNames.length, u.rowNames.length, columnNames.length);
  characters.push({ dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols, values: restrictions });
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    columnPartitions, classes, classSizes, values });
}
save('so-minus-green.json', tables);
save('so-minus-unipotent.json', characters);
