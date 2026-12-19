// Split SO(2n+1) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { terms, fromOracle, save } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

// Odd-dimensional SO has trivial center. Chevie.jl calls its adjoint datum pso.
const lower = oracle('classical-bc'), higher = oracle('classical-bc-higher');
assert.equal(lower.source.revision, '00aacd4d90da277a3ea1567802c254d94c052cc9');
assert.equal(higher.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
const references = [...lower.cases, ...higher.cases].filter(c => c.family === 'pso');
assert.deepEqual(references.filter(c => c.fieldSize === 'symbolic').map(c => c.dimension), [5, 7, 9, 11, 13]);

// Chevie.jl writes the relative groups of ranks zero and one as the
// trivial group and A₁. Express their classes as signed cycles.
function signedCycles(factors) {
  if (factors.length === 0) return [[], []];
  const [cycles] = factors;
  if (Array.isArray(cycles[0])) return cycles;
  assert(cycles.join(',') === '1,1' || cycles.join(',') === '2');
  return cycles[0] === 1 ? [[1], []] : [[], [1]];
}

const tables = [], characters = [];
for (let dimension = 3; dimension <= 13; dimension += 2) {
  const classes = unipotentClasses(rootdatum('so', dimension), 3);
  const t = greenTable(classes);
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  const u = unipotentValues(classes);
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  // Store the rational columns once, after checking both ordered tables.
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, t.classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), classSizes);
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.equal(rowNames.length, c.greenRows);
    assert.equal(u.rowNames.length, c.unipotentRows);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    assert.deepEqual(rowBipartitions, c.torusBipartitions.flatMap(series => series.map(signedCycles)));
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, c.rationalClasses.map(([i]) => c.classPartitions[i]));
    assert.deepEqual(classes.classes.map(x => x.dimBu), c.dimBu);
    assert.deepEqual(classes.classes.map(x => x.componentGroupOrder), c.componentGroupOrders);
    if (c.fieldSize === 'symbolic') {
      assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 1)));
      assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 1))));
      assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 1))));
    } else {
      const group = rootdatum('so', dimension);
      const sample = greenTable(group, Number(c.fieldSize));
      const specialized = unipotentValues(group, Number(c.fieldSize));
      assert.deepEqual(specialized.scalar.map(row => row.map(String)), c.unipotent);
      assert.deepEqual(specialized.cardClass.map(String), c.classSizes);
      assert.deepEqual(sample.scalar.map(row => row.map(String)), c.green);
      assert.deepEqual(sample.cardClass.map(String), c.classSizes);
    }
  }
  console.log('SO', dimension, rowNames.length, u.rowNames.length, columnNames.length);
  characters.push({ dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols, values: restrictions });
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions, columnPartitions,
    classes: t.classes, classSizes, values });
}
save('so-odd-green.json', tables);
save('so-odd-unipotent.json', characters);
