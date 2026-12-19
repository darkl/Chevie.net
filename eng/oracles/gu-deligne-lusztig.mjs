// Signed GU torus points from the pinned TsChevie API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum, unipotentValues } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { deligneLusztigExpression, cyclicTorusCharacterParameters, symbolicConstant,
  LaurentPolynomial, lusztigInduction } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));
const { typeATorusCycles } = await import(new URL('symbolic/signed-cycles/SignedCycleMatching.js', classes));

function sample(word, ...input) {
  const primary = input.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const marks = primary.map(({ orbit, degree, partition }) => ({
    degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)),
  }));
  const group = rootdatum('u', n);
  const f = deligneLusztigExpression(group, word, { kind: 'unitary', primary: marks });
  const cycles = typeATorusCycles(f.weightFrame, f.torus.F, -1);
  const torusCycles = cycles.map(c => c.indices);
  assert.deepEqual(f.coordinateWeights, torusCycles.map(c => f.weightFrame[c[0]]));
  const parameters = cyclicTorusCharacterParameters(f, torusCycles.map(c => 'chi' + c[0]));
  const characters = parameters.map(p => p.name);
  const moduli = parameters.map(p => coefficients(p.modulus));
  const terms = f.terms.map(({ coefficient, theta }) => {
    assert.equal(theta.kind, 'theta');
    assert.equal(theta.argument.length, characters.length);
    const atoms = theta.argument.map((arg, i) => {
      const inverted = arg.kind === 'power';
      if (inverted) {
        assert.equal(arg.exponent, -1);
        arg = arg.value;
      }
      const power = arg.kind === 'frobenius' ? arg.power : 0;
      const point = power ? arg.value : arg;
      assert.equal(point.kind, 'eigenvalue');
      const orbitDegree = primary.find(p => p.orbit === point.name).degree;
      assert.equal(point.degree, orbitDegree % 2 ? 2 * orbitDegree : orbitDegree);
      return { character: characters[i], torusDegree: cycles[i].length, orbit: point.name,
        orbitDegree, power, inverted };
    });
    return { coefficient: coefficients(coefficient), atoms };
  });
  const sum = f.terms.reduce((p, t) => p.add(t.coefficient), new LaurentPolynomial([]));
  // Independent decomposition of R_T(1) for comparison with the GU character column.
  const induction = lusztigInduction(group, [], word);
  assert.deepEqual(induction.columnNames, unipotentValues(group).rowNames);
  const decomposition = induction.scalar[0].map(String);
  return { n, word, characters, primary, torusCycles, moduli, terms, trivial: coefficients(sum), decomposition };
}

const samples = [
  sample([], ['a', 1, [1]]),
  ...[[], [0]].flatMap(word => [
    sample(word, ['a', 1, [1, 1]]),
    sample(word, ['a', 1, [2]]),
    sample(word, ['b', 1, [1]], ['a', 1, [1]]),
    sample(word, ['x', 2, [1]]),
  ]),
  sample([0], ['z', 3, [1]]),
  sample([1], ['z', 3, [1]]),
  sample([0], ['b', 4, [1]]),
  sample([0, 1], ['b', 2, [2]]),
  sample([], ['z', 2, [1]], ['a', 2, [1]]),
  sample([1], ['b', 2, [1]], ['a', 1, [1, 1]]),
  sample([1], ['x', 2, [1]], ['y', 3, [1]]),
  sample([0, 1, 0], ['x', 2, [1]], ['y', 3, [1]]),
  sample([1, 2, 1], ['a', 1, [1, 1]], ['b', 1, [1, 2]]),
  sample([], ['x', 2, [1]], ['y', 2, [1]], ['z', 2, [1]]),
  sample([0], ['a', 1, [1, 1, 1, 1]], ['b', 2, [2]]),
  sample([0], ['b', 2, [2]], ['a', 1, [1, 1, 1, 1]]),
];

// Physical cycle partitions of the two multiplicity-three factors GL(3,q²) and GU(3,q³).
for (const [degree, words] of [
  [2, [[], [0], [1, 0]]],
  [3, [[0, 1, 0, 2, 1, 0, 3, 2, 1, 4, 3, 2], [0, 1, 3], [3, 2, 1, 0]]],
]) {
  for (const word of words)
    for (const partition of [[1, 1, 1], [2, 1], [3]])
      samples.push(sample(word, ['x', degree, partition]));
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gu-deligne-lusztig.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GU expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'misses:', samples.filter(s => !s.terms.length).length);
