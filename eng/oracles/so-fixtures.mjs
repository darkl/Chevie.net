// Odd-characteristic SO tables from the public TsChevie API. See PROVENANCE.md.
import assert from 'node:assert/strict';
import { terms } from './bc-fixtures.mjs';
import { greenTable, rootdatum, unipotentClasses, unipotentValues } from './ts-reference.mjs';

const inQ = p => terms(p, 1);

export function orthogonalTables(family, dimension) {
  const data = unipotentClasses(rootdatum(family, dimension), 3);
  const t = greenTable(data);
  const u = unipotentValues(data);
  const { rowNames, columnNames, rowPartitions, columnPartitions, classes } = t;
  const classSizes = t.cardClass.map(inQ);

  // Store the rational columns once, after checking both ordered tables.
  assert.deepEqual(u.columnNames, columnNames);
  assert.deepEqual(u.columnPartitions, columnPartitions);
  assert.deepEqual(u.classes, classes);
  assert.deepEqual(u.cardClass.map(inQ), classSizes);

  // Only split type D records separate Weyl class and symbol constituents.
  const splitD = family === 'so' && dimension % 2 === 0;
  if (!splitD) assert.equal(t.rowDegeneracies, undefined);
  const green = {
    dimension, rowNames, columnNames, rowPartitions, rowBipartitions: t.rowBipartitions ?? [],
    rowDegeneracies: splitD ? t.rowDegeneracies ?? [] : undefined,
    columnPartitions, classes, classSizes, values: t.scalar.map(row => row.map(inQ))
  };
  const characters = {
    dimension, rowNames: u.rowNames, rowPartitions: u.rowPartitions,
    rowSymbols: u.rowSymbols?.map(s => s.rows) ?? [],
    rowDegeneracies: splitD ? u.rowSymbols?.map(s => s.degeneracy ?? null) ?? [] : undefined,
    values: u.scalar.map(row => row.map(inQ))
  };
  return { data, green, characters };
}

// Both Chevie.jl type D oracles use v = √q, with different coefficient encodings.
export function checkTypeD(green, characters, reference, decode) {
  assert.deepEqual(characters.rowNames, reference.unipotentRowNames);
  assert.deepEqual(characters.rowSymbols, reference.unipotentSymbols);
  assert.deepEqual(characters.values, reference.unipotent.map(row => row.map(decode)));
  assert.deepEqual(green.rowNames, reference.greenRowNames);
  assert.deepEqual(green.rowBipartitions, reference.rowBipartitions);
  assert.deepEqual(green.columnNames, reference.columnNames);
  assert.deepEqual(green.classes, reference.rationalClasses);
  assert.deepEqual(green.classSizes, reference.classSizes.map(decode));
  assert.deepEqual(green.values, reference.green.map(row => row.map(decode)));
}
