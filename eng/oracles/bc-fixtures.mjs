// Shared exact fixture encoding for types B, C and D. See PROVENANCE.md.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { greenTable, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

// Sparse ascending terms in v for odd-characteristic Sp and Spin Green entries and q otherwise.
export function terms(p, step) {
  assert(p.valuation >= 0);
  const result = [];
  for (let e = 0; e <= p.degree * step; e++) {
    const value = String(p.coefficient(e / step));
    if (value !== '0') result.push([e, value]);
  }
  return result;
}

export function fromOracle(poly, stride) {
  return poly.map(([e, a, b]) => {
    assert.equal(b, '0');
    assert.equal(e % stride, 0);
    return [e / stride, a];
  });
}

// The characteristic-two tables use q and record epsilon marks per rational class.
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
    if (t.rowDegeneracies) assert.deepEqual(t.rowDegeneracies, c.rowDegeneracies);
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
    rowDegeneracies: t.rowDegeneracies, columnPartitions, epsilonZeroParts, classes: t.classes, classSizes, values };
}

// Share the Green columns only after comparing both ordered rational class axes.
export function evenTablesFor(family, dimension, references) {
  const classes = unipotentClasses(rootdatum(family, dimension), 2);
  const t = evenGreen(dimension, classes, references);
  const u = unipotentValues(classes);
  const rowSymbols = u.rowSymbols?.map(s => s.rows) ?? [];
  const splitD = family === 'so' && dimension % 2 === 0;
  const rowDegeneracies = splitD ? u.rowSymbols?.map(s => s.degeneracy ?? null) ?? [] : undefined;
  const restrictions = u.scalar.map(row => row.map(p => terms(p, 1)));
  assert.deepEqual(u.columnNames, t.columnNames);
  assert.deepEqual(u.columnPartitions, t.columnPartitions);
  assert.deepEqual(u.classes, t.classes);
  assert.deepEqual(u.cardClass.map(p => terms(p, 1)), t.classSizes);
  for (const c of references.filter(c => c.dimension === dimension)) {
    assert.deepEqual(u.rowNames, c.unipotentRowNames);
    assert.deepEqual(rowSymbols, c.unipotentSymbols);
    if (splitD) assert.deepEqual(rowDegeneracies, c.symbolDegeneracies);
    if (dimension <= 3) assert.deepEqual(u.rowPartitions, c.unipotentPartitions);
    assert.deepEqual(restrictions, c.unipotent.map(row => row.map(p => fromOracle(p, 2))));
    for (const sample of c.specializations) {
      const specialized = u.specialize(Number(sample.fieldSize));
      assert.deepEqual(specialized.scalar.map(row => row.map(String)), sample.unipotent);
      assert.deepEqual(specialized.cardClass.map(String), sample.classSizes);
    }
  }
  const characters = { dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols, rowDegeneracies, values: restrictions };
  return { green: t, characters };
}

export function save(file, data) {
  const target = new URL('../../tests/Chevie.Tests/Fixtures/' + file, import.meta.url);
  const encoded = data.map(({ values, ...axes }) =>
    JSON.stringify(axes).slice(0, -1) + ',"values":[\n' + values.map(row => JSON.stringify(row)).join(',\n') + '\n]}');
  writeFileSync(target, '[\n' + encoded.join(',\n') + '\n]\n');
}
