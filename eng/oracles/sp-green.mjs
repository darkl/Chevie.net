// Symplectic fixtures and odd-dimensional SO Green comparisons. See PROVENANCE.md.
import assert from 'node:assert/strict';
import { terms, fromOracle, save } from './bc-fixtures.mjs';
import { greenTable, oracle, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

const { source, cases } = oracle('classical-sp');
assert.equal(source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
const references = cases.filter(c => c.family === 'sp');
assert.equal(references.length, 7);

function integerMatrix(rows) {
  return rows.map(row => row.map(({ a, b }) => {
    assert.equal(b, '0');
    return BigInt(a);
  }));
}

const tables = [], characters = [];
for (let dimension = 2; dimension <= 12; dimension += 2) {
  const classes = unipotentClasses(rootdatum('sp', dimension), 3);
  const t = greenTable(classes, { squareRoots: true });
  const u = unipotentValues(classes);
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, t.classes);
  const rowBipartitions = t.rowBipartitions ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), classSizes);
  const values = t.scalar.map(row => row.map(p => terms(p, 2)));
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    // Character restrictions use rational coefficients and even powers of v.
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 2))));
    for (const specialization of c.specializations) {
      const actual = unipotentValues(rootdatum('sp', dimension), Number(specialization.fieldSize)).scalar;
      assert.deepEqual(actual, integerMatrix(specialization.unipotent));
    }
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, c.rationalClasses.map(([i]) => c.geometricClasses[i].partition));
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 1))));
  }
  console.log(dimension, rowNames.length, u.rowNames.length, columnNames.length);
  characters.push({ dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions, rowSymbols,
    values: restrictions });
  tables.push({ dimension, rowNames, columnNames, rowPartitions, rowBipartitions, columnPartitions,
    classes: t.classes, classSizes, values });
}

save('sp-green.json', tables);
// Both tables use the same rational columns, checked above and stored once.
save('sp-unipotent.json', characters);

const evenSource = oracle('classical-characteristic-two');
assert.equal(evenSource.source.revision, source.revision);
const evenReferences = evenSource.cases.filter(c => c.family === 'sp' && c.characteristic === 2);
assert.deepEqual(evenReferences.map(c => c.dimension), [2, 4, 6, 8, 12]);
const evenSimilitudes = evenSource.cases.filter(c => c.family === 'csp' && c.characteristic === 2);
assert.deepEqual(evenSimilitudes.map(c => c.dimension), [2, 4, 6, 8]);
const evenAdjoint = evenSource.cases.filter(c => c.family === 'psp' && c.characteristic === 2);
assert.deepEqual(evenAdjoint.map(c => c.dimension), [2, 4, 6, 12]);

const oddSOReferences = evenSource.cases.filter(c =>
  c.family === 'so' && c.characteristic === 2 && c.dimension % 2 === 1);
assert.deepEqual(oddSOReferences.map(c => c.dimension), [3, 5, 7, 9]);
assert.throws(() => rootdatum('so', 1), /at least 3/);

function evenGreen(dimension, classes, references) {
  const t = greenTable(classes);
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const epsilonZeroParts = t.classes.map(([i]) => classes.classes[i].epsilonZeroParts ?? []);
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(t.rowBipartitions ?? rowPartitions, c.rowParameters);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, c.rationalClasses.map(([i]) => c.geometricClasses[i].partition));
    assert.deepEqual(epsilonZeroParts, c.rationalClasses.map(([i]) => c.geometricClasses[i].epsilonZeroParts));
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 2))));
    for (const sample of c.specializations) {
      const actual = t.specialize(Number(sample.fieldSize));
      assert.deepEqual(actual.scalar.map(row => row.map(String)), sample.green);
      assert.deepEqual(actual.cardClass.map(String), sample.classSizes);
    }
  }
  return { dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    columnPartitions, epsilonZeroParts, classes: t.classes, classSizes, values };
}

function evenTablesFor(family, dimension, references) {
  const classes = unipotentClasses(rootdatum(family, dimension), 2);
  const t = evenGreen(dimension, classes, references);
  const u = unipotentValues(classes);
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  assert.deepEqual(u.columnNames, t.columnNames);
  assert.deepEqual(u.columnPartitions, t.columnPartitions);
  assert.deepEqual(u.classes, t.classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), t.classSizes);
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    if (dimension === 2) assert.deepEqual(u.rowPartitions, c.unipotentPartitions);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 2))));
    for (const sample of c.specializations) {
      const specialized = u.specialize(Number(sample.fieldSize));
      assert.deepEqual(specialized.scalar.map(row => row.map(String)), sample.unipotent);
      assert.deepEqual(specialized.cardClass.map(String), sample.classSizes);
    }
  }
  const characters = { dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols, values: restrictions };
  return { green: t, characters };
}

const evenTables = [], evenCharacters = [];
for (let dimension = 2; dimension <= 12; dimension += 2) {
  // Compare the ordered Green and character tables for all three groups before sharing fixtures.
  const sp = evenTablesFor('sp', dimension, evenReferences);
  assert.deepEqual(evenTablesFor('csp', dimension, evenSimilitudes), sp);
  assert.deepEqual(evenTablesFor('psp', dimension, evenAdjoint), sp);
  // The polar quotient preserves every Green entry and rational column.
  // Check the public SO table independently before reusing the Sp fixture.
  const oddDimension = dimension + 1;
  const so = unipotentClasses(rootdatum('so', oddDimension), 2);
  assert.deepEqual(evenGreen(oddDimension, so, oddSOReferences), {
    ...sp.green, dimension: oddDimension, rowNames: sp.green.rowNames.map(name => name.replace(/^C/, 'B'))
  });
  console.log('Characteristic two Sp, GSp and PGSp', dimension, 'and SO Green', oddDimension, sp.green.rowNames.length,
    sp.characters.rowNames.length, sp.green.columnNames.length);
  evenTables.push(sp.green);
  evenCharacters.push(sp.characters);
}
save('sp-green-p2.json', evenTables);
save('sp-unipotent-p2.json', evenCharacters);

// The connected-center root datum for GSp is called csp in TsChevie.
const similitudes = cases.filter(c => c.family === 'csp');
assert.deepEqual(similitudes.map(c => c.dimension), [4, 6, 8, 12]);
// TsChevie's psp datum is adjoint. Its full rational points are PGSp.
const adjoint = cases.filter(c => c.family === 'psp');
assert.deepEqual(adjoint.map(c => c.dimension), [4, 6, 8, 12]);

function connectedGreen(dimension, classes, references) {
  const t = greenTable(classes);
  const { rowNames, columnNames, rowPartitions, columnPartitions } = t;
  const rowBipartitions = t.rowBipartitions ?? [];
  const classSizes = t.cardClass.map(p => terms(p, 1));
  const values = t.scalar.map(row => row.map(p => terms(p, 1)));
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(rowNames, c.greenRowNames);
    assert.deepEqual(rowBipartitions, c.rowBipartitions);
    assert.deepEqual(columnNames, c.columnNames);
    assert.deepEqual(t.classes, c.rationalClasses);
    assert.deepEqual(columnPartitions, c.rationalClasses.map(([i]) => c.geometricClasses[i].partition));
    assert.deepEqual(classSizes, c.classSizes.map(p => fromOracle(p, 2)));
    assert.deepEqual(values, c.green.map(row => row.map(p => fromOracle(p, 2))));
    for (const sample of c.specializations) {
      const actual = greenTable(rootdatum(c.family, dimension), Number(sample.fieldSize));
      assert.deepEqual(actual.scalar, integerMatrix(sample.green));
      assert.deepEqual(actual.cardClass.map(String), sample.classSizes);
    }
  }
  return { dimension, rowNames, columnNames, rowPartitions, rowBipartitions,
    columnPartitions, classes: t.classes, classSizes, values };
}

function connectedCharacters(dimension, classes, t, references) {
  const u = unipotentValues(classes);
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  assert.deepEqual(u.columnNames, t.columnNames);
  assert.deepEqual(u.columnPartitions, t.columnPartitions);
  assert.deepEqual(u.classes, t.classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), t.classSizes);
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 2))));
    for (const sample of c.specializations) {
      const specialized = unipotentValues(rootdatum(c.family, dimension), Number(sample.fieldSize));
      assert.deepEqual(specialized.scalar, integerMatrix(sample.unipotent));
      assert.deepEqual(specialized.cardClass.map(String), sample.classSizes);
    }
  }
  return { dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions, rowSymbols,
    values: restrictions };
}

const gspTables = [], gspCharacters = [];
for (let dimension = 2; dimension <= 12; dimension += 2) {
  const classes = unipotentClasses(rootdatum('csp', dimension), 3);
  const t = connectedGreen(dimension, classes, similitudes);
  const projective = unipotentClasses(rootdatum('psp', dimension), 3);
  const sp = unipotentClasses(rootdatum('sp', dimension), 3);
  // Descent retains exactly the Sp series with trivial central character.
  const retained = sp.springerSeries.filter(s => s.centralCharacter.every(c => c.exponent === 0));
  const series = s => [s.relativeRank, s.centralCharacter, s.localSystems.length];
  assert.deepEqual(projective.springerSeries.map(series), retained.map(series));
  // Compare the full ordered adjoint and similitude tables before sharing a fixture.
  assert.deepEqual(connectedGreen(dimension, projective, adjoint), t);
  const u = connectedCharacters(dimension, classes, t, similitudes);
  assert.deepEqual(connectedCharacters(dimension, projective, t, adjoint), u);
  console.log('GSp and adjoint PSp', dimension, t.rowNames.length, u.rowNames.length, t.columnNames.length);
  gspTables.push(t);
  gspCharacters.push(u);
}
save('gsp-green.json', gspTables);
save('gsp-unipotent.json', gspCharacters);
