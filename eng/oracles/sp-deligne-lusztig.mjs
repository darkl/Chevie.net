// Odd-characteristic Sp expressions from the pinned TsChevie API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, deligneLusztigExpression, cyclicTorusCharacterParameters,
  LaurentPolynomial } = await import(new URL('index.js', dist));
const { integerInverse, multiply } = await import(new URL('algebra/Matrix.js', dist));
const { torusSignedCycles } = await import(
  new URL('unipotent/class-functions/symbolic/signed-cycles/SignedCycleMatching.js', dist));

function argument(node) {
  if (node.kind === 'constant') {
    assert([1, -1].includes(node.value));
    return { root: node.value };
  }
  const inverted = node.kind === 'power';
  if (inverted) {
    assert.equal(node.exponent, -1);
    node = node.value;
  }
  const power = node.kind === 'frobenius' ? node.power : 0;
  if (power) node = node.value;
  assert.equal(node.kind, 'eigenvalue');
  return { orbit: node.name, fieldDegree: node.degree, power, inverted };
}

const samples = [];
function sample(rank, word, factors, roots = []) {
  const group = rootdatum('sp', 2 * rank);
  const primary = factors.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  const f = deligneLusztigExpression(group, word, info.parameter);
  const action = multiply(multiply(f.weightFrame, f.torus.F), integerInverse(f.weightFrame));
  const cycles = torusSignedCycles(action, rank, false);
  assert.deepEqual(f.coordinateWeights, cycles.map(c => f.weightFrame[c.indices[0]]));
  const parameters = cyclicTorusCharacterParameters(f, cycles.map(c => 'chi' + c.indices[0]));
  const torus = cycles.map(({ indices, sign }, i) => ({
    indices, sign, character: parameters[i].name, modulus: coefficients(parameters[i].modulus),
  }));
  const terms = f.terms.map(({ coefficient, theta }) => {
    assert.equal(theta.kind, 'theta');
    assert.equal(theta.argument.length, torus.length);
    const atoms = theta.argument.map((node, i) => ({ character: torus[i].character, ...argument(node) }));
    return { coefficient: coefficients(coefficient), atoms };
  });
  const sum = f.terms.reduce((p, t) => p.add(t.coefficient), new LaurentPolynomial([]));
  samples.push({ dimension: 2 * rank, word, primary, selfDual, typeName: info.name,
    torus, terms, trivial: coefficients(sum) });
}

for (const word of [[], [0]]) {
  sample(1, word, [[1, 1, 1]]);
  sample(1, word, [[1, -1, 1]]);
  for (const root of ['plus', 'minus'])
    for (const label of ['11', '2(11)', '2(2)']) sample(1, word, [], [[root, 1, label]]);
}
for (const word of [[], [0], [1], [0, 1], [0, 1, 0, 1]]) {
  for (const label of ['22(11)', '22(2)']) sample(2, word, [], [['plus', 2, label]]);
  sample(2, word, [[1, -1, 1, 1]]);
  sample(2, word, [[2, -1, 1]]);
  sample(2, word, [], [['minus', 1, '2(2)'], ['plus', 1, '11']]);
}
sample(2, [], [[1, 1, 1], [1, 1, 1]]);
sample(3, [0], [[1, -1, 1], [1, 1, 1]], [['plus', 1, '2(2)']]);
sample(3, [0, 1], [[2, -1, 1]], [['minus', 1, '11']]);
sample(3, [1, 2], [[3, 1, 1]]);
sample(3, [2, 1], [[3, 1, 1]]);
sample(3, [0, 1, 2], [[3, -1, 1]]);
sample(3, [1], [[1, 1, 2, 1]]);
sample(3, [0, 2], [[1, -1, 2, 1]]);
sample(4, [1, 2, 3], [[2, -1, 1, 1]]);
sample(4, [0, 1, 2, 3], [[2, -1, 1, 1]]);
sample(4, [0, 2], [[1, 1, 1]], [['plus', 3, '42(2,11)']]);
sample(4, [1, 0, 1, 3], [[1, -1, 1]], [['minus', 3, '2211(2)']]);
sample(5, [0, 1, 3], [[2, -1, 1], [1, 1, 1, 1]], [['minus', 1, '11']]);
sample(6, [0, 1, 2, 3, 4, 5], [[2, -1, 1, 2]]);
sample(6, [0, 1, 3, 4], [], [['minus', 3, '42(11,2)'], ['plus', 3, '21111(11)']]);
sample(7, [0, 1, 3, 5], [[2, -1, 1], [1, 1, 2, 1]], [['plus', 2, '22(2)']]);
sample(8, [0, 1, 2, 3, 4, 5, 6, 7], [], [['minus', 8, '1'.repeat(16)]]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-deligne-lusztig.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('Sp expressions:', samples.length, 'terms:', samples.reduce((n, s) => n + s.terms.length, 0),
  'misses:', samples.filter(s => !s.terms.length).length);
