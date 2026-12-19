// GL torus points from the two symbolic TsChevie APIs (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const { deligneLusztigExpression, deligneLusztigCharacter, LaurentPolynomial } =
  await import(pathToFileURL(resolve(process.argv[2], 'dist/index.js')));

function coefficients(p) {
  if (p.isZero) return [];
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
}

function sample(word, ...input) {
  const primary = input.map(([eigenvalue, degree, partition]) => ({ eigenvalue, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('gl', n);
  const expression = deligneLusztigExpression(group, word, primary);
  const { torusCycles, torusDegrees } = expression;
  // Name each component of theta by its first natural weight, in the reference chart.
  const characters = torusCycles.map(c => 'chi' + c[0]);
  const terms = expression.terms.map(({ coefficient, theta }) => {
    assert.equal(theta.kind, 'theta');
    assert.equal(theta.argument.length, characters.length);
    const atoms = theta.argument.map((arg, i) => {
      const point = arg.kind === 'frobenius' ? arg.value : arg;
      assert.equal(point.kind, 'eigenvalue');
      return { character: characters[i], torusDegree: torusDegrees[i],
        orbit: point.name, orbitDegree: point.degree, power: arg.power ?? 0 };
    });
    return { coefficient: coefficients(coefficient), atoms };
  });
  const sum = expression.terms.reduce((p, t) => p.add(t.coefficient), new LaurentPolynomial([]));
  const trivial = coefficients(deligneLusztigCharacter(group, word).value(primary));
  assert.deepEqual(coefficients(sum), trivial);
  return { n, word, characters, primary, torusCycles, torusDegrees, terms, trivial };
}

const samples = [
  sample([], ['a', 1, [1]]),
  ...[[], [0]].flatMap(word => [
    sample(word, ['a', 1, [1, 1]]),
    sample(word, ['a', 1, [2]]),
    sample(word, ['b', 1, [1]], ['a', 1, [1]]),
    sample(word, ['x', 2, [1]]),
  ]),
  sample([1], ['z', 2, [1]], ['y', 1, [1]]),
  sample([0, 1], ['z', 3, [1]]),
  sample([1, 0], ['z', 3, [1]]),
  sample([0, 2], ['z', 2, [1]], ['b', 2, [1]]),
  sample([0, 1, 2], ['b', 2, [1, 1]]),
  sample([2, 0, 1, 3], ['z', 5, [1]]),
  sample([0, 2], ['b', 2, [1]], ['a', 1, [1, 2]]),
  sample([1, 3], ['x', 1, [1, 1, 1]], ['y', 1, [2]]),
  sample([0, 2, 4], ['x', 2, [1, 1]], ['a', 1, [2]]),
  sample([0, 1, 2, 4], ['x', 2, [1, 2]]),
  sample([3, 4, 0, 1, 3], ['a', 1, [1]], ['b', 2, [1]], ['c', 3, [1]]),
  sample([0, 1, 2, 4], ['c', 3, [1]], ['d', 3, [1]]),
  sample([0, 1, 3], ['z', 1, [1, 1, 1]], ['x', 1, [1, 2]]),
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gl-deligne-lusztig.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GL expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length);
