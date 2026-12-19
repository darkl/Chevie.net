// Nonsplit SO(2n) in odd characteristic. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { fromOracle, save } from './bc-fixtures.mjs';
import { checkTypeD, orthogonalTables } from './so-fixtures.mjs';
import { oracle, rootdatum } from './ts-reference.mjs';

const reference = oracle('twisted-d-values');
assert.equal(reference.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
assert.throws(() => rootdatum('so-', 2), /at least 4/);

const tables = [], characters = [];
for (const dimension of [4, 6, 8, 10, 12]) {
  const { green: t, characters: u } = orthogonalTables('so-', dimension);
  if (dimension >= 8) {
    const c = reference.cases.find(c =>
      c.family === 'so-' && c.dimension === dimension && c.characteristic === 0);
    checkTypeD(t, u, c, p => fromOracle(p, 2));
  }
  console.log('SO-', dimension, t.rowNames.length, u.rowNames.length, t.columnNames.length);
  characters.push(u);
  tables.push(t);
}
save('so-minus-green.json', tables);
save('so-minus-unipotent.json', characters);
