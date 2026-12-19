// PSU descent of irreducible GU restrictions from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';
import { unitaryTerms } from './gu-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { specialUnitaryCharacterExpression, determinantOneJordanClass, symbolicConstant, Rational } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));

function sample(row, column, power, q, phases, accepted, nontrivial, split = []) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('su', n);
  const parameter = { kind: 'special-unitary', primary: primary.map(({ orbit, degree, partition }) =>
    ({ degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)) })) };
  const marked = determinantOneJordanClass(group, parameter, power);
  const e = specialUnitaryCharacterExpression(group, { factors, descent: 'psu' }, marked);
  assert.equal(e.kind, 'psu');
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
    assert.equal(base.terms.length, e.terms.length);
    for (let k = 1; k < center; k++) {
      const translated = evaluate(exponents, k);
      assert(translated.value.equals(base.value));
      assert.deepEqual(translated.projectiveLabel, base.projectiveLabel);
      assert(translated.terms.every((term, i) => term.theta.equals(base.terms[i].theta)));
    }
    const twist = exponents.map((x, i) => x + Number(e.determinantTwist[i].evaluate(q).toBigInt()));
    assert(evaluate(twist).value.equals(base.value));
    return { exponents, value: base.value, theta: base.terms.map(term => term.theta) };
  });
  for (const input of nontrivial) {
    assert.equal(e.restrictionIndex(q, input), 1);
    assert.throws(() => evaluate(input), /scalar-trivial/);
  }
  for (const input of split) {
    assert(e.restrictionIndex(q, input) > 1);
    assert.throws(() => evaluate(input), /individual SU constituent/);
  }
  return { factors: e.character.factors, primary, power, q, phases, center, values, nontrivial, split,
    degree: coefficients(e.degree), terms: unitaryTerms(e) };
}

const even = [['eta', 2, [1]]];
const pair = [['eta', 1, [1]], ['xi', 1, [1]]];
const orbit = [['b', 2, [1]]];
const lines = [['x', 1, [1]], ['y', 1, [1]]];
const mixed = [['b', 2, [2]]];
const samples = [
  sample([['eta', 1, [1]]], [['x', 1, [1]]], 0, 3, ['0'], [[3]], []),
  sample(even, orbit, 0, 7, ['1/6'], [[2], [-2], [50]], [[1]]),
  sample(even, orbit, 0, 9, ['1/8'], [[2]], [[1]], [[4]]),
  sample(pair, lines, 0, 7, ['1/8', '-1/8'], [[0, 2], [1, 3]], [[1, 0]], [[0, 4]]),
  sample(pair, orbit, 0, 7, ['1/6'], [[0, 2]], [[1, 0]], [[0, 4]]),
  sample([...pair, ['u', 1, [1]]], [...lines, ['z', 1, [1]]],
    0, 5, ['0', '1/6', '5/6'], [[0, 1, 2]], [[0, 1, 3]], [[0, 2, 4]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    0, 5, ['1/6', '2/3'], [[1, 4], [2, -1]], [[1, 0]]),
  sample([['a', 1, [1]], ['b', 2, [1]]], [['x', 1, [1]], ['y', 2, [1]]],
    0, 5, ['1/6', '1/24'], [[2, 1], [1, 2]], [[1, 1], [2, 2]]),
  sample([['a', 1, [1]], ['b', 2, [1]]], [['x', 1, [1, 1, 1]]],
    0, 5, ['0'], [[2, 1]], [[1, 1]]),
  sample([['v', 1, [2]], ['u', 1, [1, 1]]], [['x', 1, [1, 1, 1, 1]]],
    0, 5, ['0'], [[0, 3]], []),
  sample([['eta', 3, [1]]], [['b', 3, [1]]], 0, 5, ['1/21'], [[3]], [[1]]),
  ...[0, 1].map(i => sample([['eta', 1, [3, 1]]], mixed, i, 5, ['1/8'], [[0], [1]], [])),
  sample([['eta', 2, [2]]], mixed, 1, 5, ['1/8'], [[1]], [], [[2]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    0, 5, ['1/6', '1/12'], [[2, 1]], [[3, 0]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    0, 5, ['1/24', '-1/24'], [[1, 5]], [[1, 2]], [[1, 13]]),
  sample([['a', 1, [1]], ['b', 1, [1]], ['c', 1, [1]], ['d', 1, [1]]],
    [['x', 1, [4]]], 3, 7, ['1/4'], [[0, 1, 3, 4]], [[0, 1, 2, 3]], [[0, 2, 4, 6]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 7, ['1/43'], [[2]], [[1]]),
  sample([['t', 1, [3]]], [['x', 1, [3]]], 2, 2, ['1/3'], [[1]], []),
];

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/psu-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('PSU expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'accepted:', samples.flatMap(s => s.values).length, 'nontrivial center:', samples.flatMap(s => s.nontrivial).length,
  'split:', samples.flatMap(s => s.split).length);
