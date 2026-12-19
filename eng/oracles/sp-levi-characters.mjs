// Odd-characteristic Sp rows with only GL and GU dual factors (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, symplecticCharacterExpression, Rational } =
  await import(new URL('index.js', dist));
const { symplecticLeviSign } = await import(new URL(
  'unipotent/class-functions/irreducible/even-symplectic/DualCharacterDomain.js', dist));

// Keep a reciprocal inside a norm distinct from a negative outer exponent.
function power(node) {
  const result = { exponent: 1 };
  if (node.kind === 'power') {
    result.exponent = node.exponent;
    node = node.value;
  }
  if (node.kind === 'norm') {
    result.from = node.fromDegree;
    result.to = node.toDegree;
    node = node.value;
    if (node.kind === 'power') {
      assert.equal(node.exponent, -1);
      result.inverted = true;
      node = node.value;
    }
  }
  if (node.kind === 'constant') return { ...result, root: node.value, fieldDegree: 1 };
  if (node.kind === 'frobenius') {
    result.frobenius = node.power;
    node = node.value;
  }
  assert.equal(node.kind, 'eigenvalue');
  return { ...result, orbit: node.name, fieldDegree: node.degree };
}

const samples = [];
function sample(dual, blocks, roots = [], checks = []) {
  const factors = dual.map(([character, degree, sign, ...partition]) =>
    ({ character, degree, sign, partition }));
  const primary = blocks.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const rank = factors.reduce((n, f) => n + f.degree * f.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('sp', 2 * rank);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  const row = symplecticCharacterExpression(group, { characteristic: 0, factors }, info.parameter);
  assert.equal(row.character.residual.rank, 0);
  const terms = row.terms.map(t => ({
    coefficient: coefficients(t.coefficient),
    arguments: t.theta.argument.map(a => (a.kind === 'product' ? a.factors : [a]).map(power)),
  }));
  const marks = checks.map(([q, phases, exponents, error]) => {
    const eigenvalues = Object.fromEntries(phases.map(([a, b], i) => ['x' + (i + 1), new Rational(a, b)]));
    const evaluate = () => row.specialize({ fieldSize: q, eigenvalues, character: exponents });
    if (error) assert.throws(evaluate, error);
    else evaluate();
    return { q, phases: Object.values(eigenvalues).map(String), exponents, valid: !error };
  });
  const coordinates = row.characterCoordinates.map((c, i) => ({
    character: c.name, degree: c.degree, sign: c.sign, partition: row.character.factors[i].partition,
    modulus: coefficients(c.modulus),
  }));
  samples.push({ dimension: 2 * rank, primary, selfDual, typeName: info.name, factors: coordinates,
    sign: symplecticLeviSign(factors), degree: coefficients(row.degree), terms, marks });
}

const short = /full reciprocal dual orbit/;
const overlap = /disjoint reciprocal orbits/;
for (const sign of [1, -1]) {
  for (const parts of [[2], [1, 1]]) {
    const row = [['eta', 1, sign, ...parts]];
    sample(row, [[1, sign, 2]], [], [
      [5, [[1, 5 - sign]], [1]], [5, [[1, 5 - sign]], [(5 - sign) / 2], short],
    ]);
    sample(row, [[2, 1, 1]]);
    sample(row, [[2, -1, 1]], [], [[3, [[1, 10]], [0], short]]);
    sample(row, [], [['minus', 2, '22(2)']]);
    sample(row, [], [['plus', 2, '22(11)']]);
  }
  for (const parts of [[3], [2, 1], [1, 1, 1]]) {
    const row = [['psi', 1, sign, ...parts]];
    sample(row, [[1, sign, 2, 1]]);
    sample(row, [[3, sign, 1]]);
    sample(row, [[1, sign, 1]], [['minus', 1, '2(2)'], ['plus', 1, '2(11)']]);
  }
  sample([['eta', 2, sign, 1, 1]], [[2, sign, 2]]);
  sample([['eta', 2, sign, 2]], [[4, 1, 1]]);
  sample([['eta', 1, sign, 2, 2]], [], [['minus', 4, '11111111']]);
  sample([['zeta', 1, sign, 2], ['alpha', 1, sign, 1]], [[1, sign, 1, 1]], [['minus', 1, '11']], [
    [7, [[1, 7 - sign]], [1, 2]], [7, [[1, 7 - sign]], [1, -1], overlap],
  ]);
}
sample([['zeta', 1, -1, 2], ['alpha', 1, 1, 1, 1]], [[1, -1, 2], [1, 1, 2]], [],
  [[5, [[1, 4], [1, 6]], [1, 1]], [5, [[1, 6], [1, 4]], [1, 1], /declared field/]]);
sample([['eta', 1, 1, 3, 1]], [[1, 1, 1], [1, 1, 2]], [['minus', 1, '2(11)']]);
sample([['psi', 1, -1, 2, 1], ['eta', 2, 1, 1]], [[2, 1, 1], [1, -1, 2]], [['plus', 1, '11']]);
sample([['psi', 2, -1, 2, 1]], [[2, -1, 2, 1]]);
sample([['alpha', 2, 1, 1], ['eta', 1, -1, 1]], [[2, 1, 1], [1, -1, 1]]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-levi-characters.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const marks = samples.flatMap(s => s.marks);
console.log('Rows:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'zero:', samples.filter(s => !s.terms.length).length, 'accepted:', marks.filter(m => m.valid).length,
  'rejected:', marks.filter(m => !m.valid).length);
