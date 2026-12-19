// Split SO(2n) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { terms, save } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

const reference = oracle('split-so-values');
assert.equal(reference.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');

// The Chevie.jl fixture uses v = sqrt(q) and coefficients in Q(i).
function inQ(poly) {
  return poly.map(([e, [a, b]]) => {
    assert.equal(e % 2, 0);
    assert.equal(b, '0');
    return [e / 2, a];
  });
}

const tables = [], characters = [];
for (const dimension of [4, 6, 8, 10, 12]) {
  const data = unipotentClasses(rootdatum('so', dimension), 3);
  const t = greenTable(data);
  const u = unipotentValues(data);
  const { rowNames, columnNames, rowPartitions, columnPartitions, classes } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const rowDegeneracies = t.rowDegeneracies ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const constituents = u.rowSymbols?.map(s => s.degeneracy ?? null) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  // Both fixtures use the same rational class axis and cardinalities.
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), classSizes);
  if (dimension >= 8) {
    const c = reference.cases.find(c => c.dimension === dimension && c.characteristic === 0);
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    assert.deepEqual(constituents, c.symbolDegeneracies);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(inQ)));
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(rowDegeneracies, c.rowDegeneracies);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(classes, c.rationalClasses);
    assert.deepEqual(classSizes, c.classSizes.map(inQ));
    assert.deepEqual(values, c.green.map(row => row.map(inQ)));
  }
  console.log('SO+', dimension, rowNames.length, u.rowNames.length, columnNames.length);
  characters.push({ dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols, rowDegeneracies: constituents, values: restrictions });
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    rowDegeneracies, columnPartitions, classes, classSizes, values });
}
save('so-plus-green.json', tables);
save('so-plus-unipotent.json', characters);
