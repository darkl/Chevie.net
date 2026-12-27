// Reopen stored family identifiers in the public selector and replay exact term windows.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { powers } from './gu-character-data.mjs';

const cwd = resolve(process.argv[2]);
const revision = '1782610c2ca606db3adbe961dbdbd76a5e7d2315';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector } = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const file = name => new URL('../../tests/Chevie.Tests/Fixtures/' + name + '.json', import.meta.url);
const primary = JSON.parse(readFileSync(file('linear-selection')));
for (const { kind, dimension, families, examples } of primary) {
  const selector = ordinaryCharacterSelector({ kind, dimension });
  for (const { row, column, terms } of examples) {
    const pair = { characterId: families[row].characterId, classId: families[column].classId };
    for (let offset = 0; offset <= terms.length; offset += 2) {
      const { value } = selector.expression(pair, { offset, limit: 2 });
      assert.equal(value.terms.nextOffset, offset + 2 < terms.length ? offset + 2 : null);
      const encoded = value.terms.items.map(({ coefficient, phase }) => ({
        coefficient: coefficient.terms, arguments: phase.arguments.map(powers),
      }));
      const expected = terms.slice(offset, offset + 2).map(({ coefficient, arguments: args }) => ({
        coefficient: coefficient.map((v, k) => ({ twicePower: 2 * k, coefficient: { order: 1, coefficients: [v] } }))
          .filter(t => t.coefficient.coefficients[0] !== '0'),
        arguments: args,
      }));
      assert.deepEqual(encoded, expected);
    }
  }
}

const samples = JSON.parse(readFileSync(file('determinant-expressions')));
for (const sample of samples) {
  const { group, characterId, classId, originPower, additiveCharacterSquareClass } = sample;
  const selector = ordinaryCharacterSelector(group);
  const pair = { characterId, classId, determinant: { originPower, additiveCharacterSquareClass } };
  const limit = 2;
  let offset = 0;
  do {
    const x = selector.expression(pair, { offset, limit });
    assert.deepEqual(x.selection, pair);
    assert.equal(x.determinant.originPower, sample.origin);
    assert.deepEqual(x.determinant.scalarDiscrepancy.terms, sample.scalarDiscrepancy);
    const cases = x.value.kind === 'generic' ? [x.value] : x.value.branches;
    assert.equal(cases.length, sample.cases.length);
    for (const [i, { condition, terms }] of cases.entries()) {
      const expected = sample.cases[i];
      assert.deepEqual(condition, expected.condition);
      const encoded = terms.items.map(({ coefficient, phase }) => ({
        coefficient: coefficient.terms, order: phase.order, coordinates: phase.coordinates,
        arguments: phase.arguments.map(powers),
      }));
      assert.deepEqual(encoded, expected.terms.slice(offset, offset + limit));
      assert.equal(terms.nextOffset, expected.terms.length > offset + limit ? offset + limit : null);
    }
    offset = cases[0].terms.nextOffset;
  } while (offset !== null);
  for (const { fieldSize, character, classCoordinates, central, value } of sample.values)
    assert.deepEqual(selector.specialize(pair, { fieldSize, character, classCoordinates, central }), value);
}

// The degree-five principal series on five distinct linear eigenvalues gives
// 120 unit coefficients. Store each ordered argument tuple as its permutation.
const profiles = ['gl', 'gu'].map(kind => {
  const group = { kind, dimension: 5 };
  const selector = ordinaryCharacterSelector(group);
  const pair = { characterId: selector.characters().items[0].id, classId: selector.classes().items[0].id };
  const pages = [];
  let offset = 0;
  do {
    const { value } = selector.expression(pair, { offset });
    const { items, nextOffset } = value.terms;
    const permutations = items.map(term => {
      assert.deepEqual(term.coefficient.terms, [{ twicePower: 0, coefficient: { order: 1, coefficients: ['1'] } }]);
      return term.phase.arguments.map(a => {
        assert.deepEqual(a, { kind: 'eigenvalue', name: a.name, degree: kind === 'gu' ? 2 : 1 });
        return a.name.slice(1);
      }).join('');
    });
    pages.push({ offset, nextOffset, permutations });
    offset = nextOffset;
  } while (offset !== null);
  assert.equal(new Set(pages.flatMap(p => p.permutations)).size, 120);
  return { kind, ...pair, pages };
});
writeFileSync(file('type-a-pages'), JSON.stringify(profiles, null, 2) + '\n');
console.log(primary.reduce((n, p) => n + p.examples.length, 0), 'primary pairs,',
  samples.length, 'determinant pairs and', profiles.length, 'degree-five sums');
