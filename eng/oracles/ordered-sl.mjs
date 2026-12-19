// Ordered SL characters from the pinned TsChevie API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { characterTerms, coefficients } from './gl-character-data.mjs';

const { specialLinearCharacterExpression, determinantOneJordanClass, symbolicElement, Rational } =
  await import(pathToFileURL(resolve(process.argv[2], 'dist/index.js')));

const samples = [];
function family(row, column, q, exponents, order, permutation, selections) {
  const factors = row.map(([degree, partition], i) => ({ character: 'a' + i, degree, partition }));
  const primary = column.map(([degree, partition, phase], i) => ({
    orbit: 'x' + i, degree, partition, phase,
  }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('sl', n);
  const parameter = { kind: 'special-linear', primary: primary.map(({ orbit, degree, partition }) =>
    ({ degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }) })) };
  const eigenvalues = Object.fromEntries(primary.map(p =>
    [p.orbit, new Rational(...p.phase.split('/').map(Number))]));
  const options = { fieldSize: q, character: exponents, eigenvalues };
  for (const [labelPower, originPower, squareClass = 1] of selections) {
    const marked = determinantOneJordanClass(group, parameter, labelPower);
    const sl = specialLinearCharacterExpression(group, { factors }, marked);
    assert.equal(sl.restrictionIndex(q, exponents), order);
    const rows = Array.from({ length: order }, (_, index) => {
      const f = sl.orderedConstituent({ order, index, originPower, determinantPermutation: permutation,
        additiveCharacterSquareClass: squareClass });
      const v = f.specialize(options);
      assert.equal(v.label.power, labelPower);
      assert.equal(v.terms.length, f.terms.length);
      const components = f.components.map(c => ({
        order: c.order, coefficient: coefficients(c.coefficient), gaussPower: c.gauss?.power ?? 0,
        coordinates: c.coordinates.map(x => ({ ...x, shift: String(x.shift) })),
        factors: c.source.character.factors,
        partitions: c.source.parameter.map(p => p.partition),
      }));
      const terms = characterTerms(f).map((t, i) => ({
        ...t, order: f.terms[i].order, theta: v.terms[i].theta, gauss: v.terms[i].gauss,
      }));
      return { index, intervals: f.whittakerIntervals, degree: coefficients(f.degree), components, terms,
        value: v.value };
    });
    const total = rows.map(r => r.value).reduce((a, b) => a.add(b));
    assert(total.equals(sl.lift.specialize(options).value));
    samples.push({ factors, primary, q, exponents, order, permutation, labelPower, originPower, squareClass, rows });
  }
}

const cusp = [[2, [1]]];
const regular = n => [[1, [n], '0']];
const lines = n => Array.from({ length: n }, () => [1, [1]]);
const pair = [1, 0];
family(cusp, regular(2), 3, [2], 2, pair, [[0, 0], [0, 1], [1, 0]]);
const [standard, reversed] = samples;
assert(!standard.rows[0].value.equals(standard.rows[1].value));
assert(standard.rows.every((r, i) => r.value.equals(reversed.rows[1 - i].value)));
family(cusp, regular(2), 9, [5], 2, pair, [[0, 0], [0, 0, -1]]);
family(lines(3), regular(3), 4, [0, 1, 2], 3, [1, 2, 0], [[0, 0], [1, 0], [2, -1]]);
family([[3, [1]]], regular(3), 4, [7], 3, [1, 2, 0], [[0, 0]]);
for (const parts of [[2], [1, 1]]) {
  family([[2, parts]], [[2, [2], '1/8']], 3, [2], 2, pair, [[0, 0], [1, 0]]);
  family([[2, parts]], [[2, [2], '1/4']], 3, [2], 2, pair, [[0, 0], [0, 1]]);
}
family([[2, [2]]], [[2, [1, 1], '1/8']], 3, [2], 2, pair, [[0, 0]]);
family(lines(4), [[1, [2, 2], '0']], 5, [0, 1, 2, 3], 4, [1, 2, 3, 0], [[0, 0], [1, 0]]);
family(lines(4), regular(4), 5, [0, 1, 2, 3], 4, [1, 2, 3, 0], [[0, 0]]);
family([[2, [1]], [2, [1]]], [[2, [2], '1/12']], 5, [1, 13], 2, [2, 3, 0, 1], [[0, 1]]);
family([[2, [2, 1]]], [[3, [2], '1/13']], 3, [2], 2, pair, [[1, 0]]);
family(lines(4), [[1, [2], '1/6'], [1, [2], '5/6']], 7, [0, 1, 3, 4], 2, [2, 3, 0, 1], [[0, 1]]);
family(lines(6), regular(6), 7, [0, 1, 2, 3, 4, 5], 6, [1, 2, 3, 4, 5, 0], [[0, 0]]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/ordered-sl.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const rows = samples.flatMap(s => s.rows);
console.log('Families:', samples.length, 'rows:', rows.length, 'components:', rows.flatMap(r => r.components).length,
  'terms:', rows.flatMap(r => r.terms).length);
