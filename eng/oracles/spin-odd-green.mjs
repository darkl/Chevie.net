// Simply connected type B in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { save, terms } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

const { source, cases } = oracle('spin-b-values');
assert.equal(source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
assert.deepEqual(cases.filter(c => c.characteristic === 0).map(c => c.dimension), [5, 7, 9, 11, 13, 15]);

// Chevie.jl stores Q(i) coefficients in powers of v. All type B entries
// are real, and the character values and class sizes use powers of q.
function rationalTerms(poly, step) {
  return poly.map(([e, [real, imaginary]]) => {
    assert.equal(imaginary, '0');
    assert.equal(e % step, 0);
    return [e / step, real];
  });
}

const tables = [], characters = [];
for (let dimension = 3; dimension <= 15; dimension += 2) {
  const group = rootdatum('spin', dimension);
  const t = greenTable(group, { squareRoots: true });
  const { rowNames, columnNames, rowPartitions, columnPartitions, classes } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 2)));
  const u = unipotentValues(group);
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  // Share column data only after checking both rational axes and every class size.
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), classSizes);
  const so = unipotentValues(rootdatum('so', dimension));
  assert.deepEqual(u.rowNames, so.rowNames);
  for (const c of cases.filter(c => c.dimension === dimension)) {
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, classes.map(([i]) => c.geometricClasses[i].partition));
    assert.deepEqual(classSizes, c.classSizes.map(p => rationalTerms(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => rationalTerms(p, 1))));
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => rationalTerms(p, 2))));
    assert.deepEqual(so.columnNames, c.adjointColumnNames);
    assert.deepEqual(restrictions, so.scalar.map(row => c.adjointFusion.map(j => terms(row[j], 1))));
    if (c.characteristic !== 0) {
      const data = unipotentClasses(group, c.characteristic);
      const branch = greenTable(data,
        { squareRoots: true, fieldSize: c.fieldBranch });
      const rows = unipotentValues(data, { fieldSize: c.fieldBranch });
      assert.deepEqual(rows.rowNames, u.rowNames);
      assert.deepEqual(rows.columnNames, columnNames);
      assert.deepEqual(rows.scalar.map(row => row.map(p => terms(p, 1))), restrictions);
      assert.deepEqual(rows.cardClass.map(p => terms(p, 1)), classSizes);
      assert.deepEqual(branch.columnNames, columnNames);
      assert.deepEqual(branch.scalar.map(row => row.map(p => terms(p, 2))), values);
      assert.deepEqual(branch.cardClass.map(p => terms(p, 1)), classSizes);
    }
  }
  console.log('Spin', dimension, rowNames.length, u.rowNames.length, columnNames.length);
  characters.push({ dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions, rowSymbols,
    values: restrictions });
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    columnPartitions, classes, classSizes, values });
}
save('spin-odd-green.json', tables);
save('spin-odd-unipotent.json', characters);
