// Split SO(2n+1) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { fromOracle, save } from './bc-fixtures.mjs';
import { orthogonalTables } from './so-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentValues } from './ts-reference.mjs';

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
  const { data, green: t, characters: u } = orthogonalTables('so', dimension);
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.equal(t.rowNames.length, c.greenRows);
    assert.equal(u.rowNames.length, c.unipotentRows);
    assert.deepEqual(u.rowSymbols, c.unipotentSymbols);
    assert.deepEqual(t.rowBipartitions, c.torusBipartitions.flatMap(series => series.map(signedCycles)));
    assert.deepEqual(t.columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(t.columnPartitions, c.rationalClasses.map(([i]) => c.classPartitions[i]));
    assert.deepEqual(data.classes.map(x => x.dimBu), c.dimBu);
    assert.deepEqual(data.classes.map(x => x.componentGroupOrder), c.componentGroupOrders);
    if (c.fieldSize === 'symbolic') {
      assert.deepEqual(t.classSizes, c.classSizes.map(p => fromOracle(p, 1)));
      assert.deepEqual(t.values, c.green.map(row => row.map(p => fromOracle(p, 1))));
      assert.deepEqual(u.values, c.unipotent.map(row => row.map(p => fromOracle(p, 1))));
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
  console.log('SO', dimension, t.rowNames.length, u.rowNames.length, t.columnNames.length);
  characters.push(u);
  tables.push(t);
}
save('so-odd-green.json', tables);
save('so-odd-unipotent.json', characters);
