// Regular toral rows of odd-characteristic Sp from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, symplecticCharacterExpression, deligneLusztigExpression, Rational } =
  await import(new URL('index.js', dist));
const { symplecticLeviSign } = await import(new URL(
  'unipotent/class-functions/irreducible/even-symplectic/DualCharacterDomain.js', dist));
const fixtures = new URL('../../tests/Chevie.Tests/Fixtures/', import.meta.url);
const inputs = JSON.parse(readFileSync(new URL('sp-deligne-lusztig.json', fixtures), 'utf8'));

// Class phases follow the canonical x1, x2, … order. Character exponents follow
// the torus cycles. Check the actual reference exception for each negative case.
const checks = new Map();
function check(index, q, phases, exponents, error) {
  if (!checks.has(index)) checks.set(index, []);
  checks.get(index).push({ q, phases, exponents, error });
}
const short = /full reciprocal dual orbit/;
const overlap = /disjoint reciprocal orbits/;
const invalidClass = /class regularity|norm condition|declared extension/;
check(0, 5, ['1/4'], [1]);
check(0, 5, ['1/4'], [0], short);
check(0, 5, ['1/4'], [2], short);
check(0, 5, ['1/2'], [1], invalidClass);
check(1, 5, ['1/6'], [2], short); // A torus miss still requires a regular character.
check(1, 5, ['1/4'], [1], invalidClass);
check(9, 3, ['1/4'], [-1]);
check(10, 3, [], [2], short);
check(16, 7, [], [1, 2]);
check(16, 7, [], [1, -1], overlap);
check(16, 7, [], [1, 7], overlap);
check(21, 5, [], [1, 1]); // Equal integers in different signed coordinates.
check(26, 5, [], [4], short);
check(26, 5, [], [6], short);
check(26, 5, [], [2]);
check(34, 3, ['1/10'], [1]);
check(36, 5, [], [-1, 2]);
check(36, 5, [], [1, 5], overlap);
check(41, 7, ['1/6', '1/3'], [1, 2]);
check(41, 7, ['1/6', '5/6'], [1, 2], invalidClass);
check(42, 7, ['1/6', '1/8'], [1, 1, 2]);
check(42, 7, ['1/6', '1/8'], [1, 1, 5], overlap);
check(46, 3, ['1/28'], [7], short);
check(47, 9, ['1/8'], [1, 1]);
check(56, 5, ['1/4', '1/26'], [1, 1, 2, 1]);
check(56, 5, ['1/4', '1/26'], [1, 1, 5, 1], overlap);
check(56, 5, ['1/4', '1/26'], [1, 1, -5, 1], overlap);

const samples = inputs.map(({ dimension, word, torus, primary, selfDual, typeName }, index) => {
  const group = rootdatum('sp', dimension);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  assert.equal(info.name, typeName);
  const factors = torus.map(t => ({
    degree: t.indices.length, sign: t.sign, character: t.character, partition: [1],
  }));
  const row = symplecticCharacterExpression(group, { characteristic: 0, factors }, info.parameter);
  assert.deepEqual(row.characterCoordinates.map(c => [c.name, c.degree, c.sign, coefficients(c.modulus)]),
    torus.map(t => [t.character, t.indices.length, t.sign, t.modulus]));

  // Refer to the ordered atom tuples in the companion fixture by point index.
  // The ordinary API supplies the independent output order and signed polynomials.
  const dl = deligneLusztigExpression(group, word, info.parameter);
  const points = dl.terms.map(t => JSON.stringify(t.theta.argument));
  assert.equal(new Set(points).size, points.length);
  const terms = row.terms.map(t => {
    const point = points.indexOf(JSON.stringify(t.theta.argument));
    assert(point >= 0);
    return { point, coefficient: coefficients(t.coefficient) };
  });
  const marks = (checks.get(index) ?? []).map(({ q, phases, exponents, error }) => {
    const eigenvalues = Object.fromEntries(phases.map((s, i) => {
      const [a, b] = s.split('/').map(Number);
      return ['x' + (i + 1), new Rational(a, b)];
    }));
    const evaluate = () => row.specialize({ fieldSize: q, eigenvalues, character: exponents });
    if (error) assert.throws(evaluate, error);
    else evaluate();
    return { q, phases, exponents, valid: !error };
  });
  return { index, sign: symplecticLeviSign(factors), degree: coefficients(row.degree), terms, marks };
});
writeFileSync(new URL('sp-regular-characters.json', fixtures),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const marks = samples.flatMap(s => s.marks);
console.log('Sp regular rows:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'accepted:', marks.filter(m => m.valid).length, 'rejected:', marks.filter(m => !m.valid).length);
