// Split SO(2n) in characteristic two. See PROVENANCE.md for sources and licenses.
import assert from 'node:assert/strict';
import { evenTablesFor, save } from './bc-fixtures.mjs';
import { oracle, rootdatum } from './ts-reference.mjs';

const reference = oracle('classical-characteristic-two');
assert.equal(reference.source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
const cases = reference.cases.filter(c =>
  c.family === 'so' && c.characteristic === 2 && c.dimension % 2 === 0);
assert.deepEqual(cases.map(c => c.dimension), [8, 10]);
assert.throws(() => rootdatum('so', 2), /at least 3/);

const tables = [], characters = [];
for (const dimension of [4, 6, 8, 10, 12]) {
  const { green: t, characters: u } = evenTablesFor('so', dimension, cases);
  // The A₃ table in dimension six has no signed cycle constituents.
  t.rowDegeneracies ??= [];
  tables.push(t);
  characters.push(u);
  console.log('SO+', dimension, t.rowNames.length, u.rowNames.length, t.columnNames.length);
}
save('so-plus-green-p2.json', tables);
save('so-plus-unipotent-p2.json', characters);
