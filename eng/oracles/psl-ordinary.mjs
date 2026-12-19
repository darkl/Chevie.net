// PSL descent of irreducible restrictions from the pinned TsChevie API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { characterTerms, coefficients } from './gl-character-data.mjs';

const { specialLinearCharacterExpression, determinantOneJordanClass, symbolicElement, Rational } =
  await import(pathToFileURL(resolve(process.argv[2], 'dist/index.js')));

function sample(row, column, power, q, phases, accepted, nontrivial, split = []) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('sl', n);
  const marked = determinantOneJordanClass(group, { kind: 'special-linear',
    primary: primary.map(({ orbit, degree, partition }) =>
      ({ degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }) })),
  }, power);
  const e = specialLinearCharacterExpression(group, { factors, descent: 'psl' }, marked);
  assert.equal(e.kind, 'psl');
  const condition = e.characterConditions.at(-1);
  assert.equal(condition.kind, 'scalar-trivial');
  const center = Number(condition.modulus.evaluate(q).toBigInt());

  function evaluate(character, shift = 0) {
    const eigenvalues = Object.fromEntries(phases.map((s, i) =>
      [primary[i].orbit, new Rational(...s.split('/').map(Number)).add(new Rational(shift, center))]));
    return e.specialize({ fieldSize: q, eigenvalues, character });
  }

  const values = accepted.map(exponents => {
    const base = evaluate(exponents);
    assert.equal(base.projectiveLabel.power, power);
    for (let k = 1; k < center; k++) {
      const translated = evaluate(exponents, k);
      assert(translated.value.equals(base.value));
      assert.deepEqual(translated.projectiveLabel, base.projectiveLabel);
      assert(translated.terms.every((term, i) => term.theta.equals(base.terms[i].theta)));
    }
    const twist = exponents.map((x, i) => x + Number(e.determinantTwist[i].evaluate(q).toBigInt()));
    assert(evaluate(twist).value.equals(base.value));
    return { exponents, value: base.value };
  });
  for (const input of nontrivial) {
    assert.equal(e.restrictionIndex(q, input), 1);
    assert.throws(() => evaluate(input), /scalar-trivial/);
  }
  for (const input of split) {
    assert(e.restrictionIndex(q, input) > 1);
    assert.throws(() => evaluate(input), /individual SL constituent/);
  }
  return { factors: e.character.factors, primary, power, q, phases, center, values, nontrivial, split,
    degree: coefficients(e.degree), terms: characterTerms(e) };
}

const cusp = [['eta', 2, [1]]];
const principal = [['eta', 1, [1]], ['xi', 1, [1]]];
const elliptic = [['b', 2, [1]]];
const lines = [['x', 1, [1]], ['y', 1, [1]]];
const mixed = [['b', 2, [2]]];
const samples = [
  sample([['eta', 1, [1]]], [['x', 1, [1]]], 0, 5, ['0'], [[3]], []),
  sample(cusp, elliptic, 0, 5, ['1/6'], [[2], [-2], [8]], [[1]]),
  sample(cusp, elliptic, 0, 7, ['1/8'], [[2]], [[1]], [[4]]),
  sample(cusp, elliptic, 0, 9, ['1/10'], [[2]], [[1]]),
  sample(principal, lines, 0, 9, ['1/8', '-1/8'], [[0, 2], [1, 3]], [[1, 0]], [[0, 4]]),
  sample(principal, elliptic, 0, 9, ['1/10'], [[0, 2]], [[1, 0]], [[0, 4]]),
  sample([...principal, ['u', 1, [1]]], [...lines, ['z', 1, [1]]],
    0, 7, ['0', '1/6', '5/6'], [[0, 1, 2]], [[0, 1, 3]], [[0, 2, 4]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    0, 7, ['1/6', '2/3'], [[1, 4], [2, -1]], [[1, 0]]),
  sample([['a', 1, [1]], ['b', 2, [1]]], [['x', 1, [1]], ['y', 2, [1]]],
    0, 5, ['0', '1/6'], [[0, 1]], []),
  ...[0, 1].map(i => sample([['eta', 1, [3, 1]]], mixed, i, 3, ['1/4'], [[0], [1]], [])),
  sample([['eta', 2, [2]]], mixed, 1, 3, ['1/8'], [[1]], [], [[2]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    0, 5, ['1/4', '1/12'], [[2, 1]], [[2, 0], [1, 1]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    0, 5, ['1/24', '-1/24'], [[1, 3]], [[1, 2]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 5, ['1/31'], [[2]], [[1]]),
];

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/psl-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('PSL expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'accepted:', samples.flatMap(s => s.values).length, 'nontrivial center:', samples.flatMap(s => s.nontrivial).length,
  'split:', samples.flatMap(s => s.split).length);
