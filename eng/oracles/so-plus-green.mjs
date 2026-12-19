// Split SO(2n) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { save } from './bc-fixtures.mjs';
import { checkTypeD, orthogonalTables } from './so-fixtures.mjs';
import { oracle } from './ts-reference.mjs';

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
  const { green: t, characters: u } = orthogonalTables('so', dimension);
  if (dimension >= 8) {
    const c = reference.cases.find(c => c.dimension === dimension && c.characteristic === 0);
    checkTypeD(t, u, c, inQ);
    assert.deepEqual(u.rowDegeneracies, c.symbolDegeneracies);
    assert.deepEqual(t.rowDegeneracies, c.rowDegeneracies);
  }
  console.log('SO+', dimension, t.rowNames.length, u.rowNames.length, t.columnNames.length);
  characters.push(u);
  tables.push(t);
}
save('so-plus-green.json', tables);
save('so-plus-unipotent.json', characters);
