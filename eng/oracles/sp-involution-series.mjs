// Ordered Sp characters at dual −1 in odd characteristic (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { isDeepStrictEqual } from 'node:util';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';
import { power } from './sp-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, symplecticInvolutionSeriesExpression, ClassicalSymbol } =
  await import(new URL('index.js', dist));

const samples = [];
const plane = [[1], [0]], anisotropic = [[0, 1], []];
const plus = ['plus', 1, '2(11)'], minus = ['minus', 1, '2(2)'];
const mixed = [[1, 1, 1]];
const free = [['eta', 1, 1, 1]];
const other = ([upper, lower]) => [lower, upper];

function sample(negative, blocks, roots, dual = [], positive) {
  const primary = blocks.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const rank = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0)
    + selfDual.reduce((n, b) => n + b.rank, 0);
  const group = rootdatum('sp', 2 * rank);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  const factors = dual.map(([character, degree, sign, ...partition]) => ({ character, degree, sign, partition }));
  const character = { negative, factors };
  if (positive) character.positive = new ClassicalSymbol(positive.rows);
  const row = symplecticInvolutionSeriesExpression(group, character, info.parameter);
  assert.deepEqual(row.character.negative, negative);
  const branches = row.branches.map(({ qMod4, coreCentralSign, terms }) => ({
    qMod4, coreCentralSign, terms: terms.map(t => ({
      coefficient: t.coefficient.toCanonical(4),
      arguments: t.theta.argument.map(a => (a.kind === 'product' ? a.factors : [a]).map(power)),
      quadratic: (t.orthogonalPhase ?? []).map(p => ({
        orbit: p.argument.name, exponent: coefficients(p.exponent),
      })),
    })),
  }));
  const orthogonal = new ClassicalSymbol(negative);
  samples.push({ dimension: 2 * rank, primary, selfDual, typeName: info.name, factors,
    positive, negative, rank: orthogonal.rank, wittSign: branches[0].coreCentralSign,
    degree: coefficients(row.degree), branches });
}

for (const symbol of [plane, anisotropic]) {
  for (const order of [symbol, other(symbol)]) {
    sample(order, [], [plus]);
    sample(order, [], [minus]);
    sample(order, [[1, -1, 1]], []);
    sample(order, mixed, [plus], free);
    sample(order, [[1, -1, 1]], [minus], [['eta', 1, -1, 1]]);
    sample(order, [[2, 1, 1]], [], free);
    sample(order, mixed, [plus], [], { rank: 1, index: 0, rows: [[0, 1], [1]] });
    sample(order, mixed, [plus], [], { rank: 1, index: 1, rows: [[1], []] });
    sample(order, [[1, -1, 2]], [plus], [['eta', 1, -1, 2]]);
    sample(order, [[1, 1, 2], [1, -1, 1]], [minus],
      [['zeta', 1, -1, 1], ['alpha', 1, 1, 1, 1]]);
  }
}

for (const symbol of [[[2], [0]], [[0, 2], []], [[1], [1]]]) {
  const both = isDeepStrictEqual(symbol[0], symbol[1]) ? [symbol] : [symbol, other(symbol)];
  for (const order of both) {
    sample(order, mixed, [plus]);
    sample(order, mixed, [['plus', 1, '2(2)']]);
    sample(order, [[1, -1, 1]], [minus]);
    sample(order, [], [plus, minus]);
    sample(order, [], [['plus', 2, '211(11)']]);
    sample(order, [], [['minus', 2, '22(2)']]);
    sample(order, [[1, 1, 2]], [minus], free);
    sample(order, [[2, -1, 1]], [minus, plus], [['psi', 2, -1, 1]]);
  }
}
// Common shifts preserve the order of the two beta sets.
sample([[0, 3], [0, 1]], mixed, [plus]);
for (const order of [[[2], [1]], [[1], [2]], [[1, 2], []], [[], [1, 2]]]) {
  sample(order, [[1, -1, 1]], [['plus', 2, '211(2)']]);
  sample(order, [[1, 1, 1], [1, -1, 1]], [minus, plus], free);
}
sample([[2], [2]], [[2, 1, 1]], [plus, minus]);
sample([[1, 3], [1, 2]], [[2, -1, 1], [1, 1, 1]], [['minus', 2, '211(2)']]);
sample([[0, 1, 4], [1]], [[1, 1, 1]], [['plus', 2, '211(2)'], minus]);
sample([[2], [0]], [[1, 1, 1], [1, -1, 1]], [minus, plus], [],
  { rank: 2, index: 3, rows: [[2], []] });

const invalid = [[[2], []], [[0], [0]], [[0, 0], []], [[2, 1], []], [[-1], [1]], [[3], [0]]];
const g = rootdatum('sp', 4);
const { parameter } = symplecticClassTypes(g).classInfo({
  primary: [], selfDual: [{ root: 'plus', rank: 2, unipotentLabel: '1111' }],
});
for (const negative of invalid) {
  assert.throws(() => symplecticInvolutionSeriesExpression(g, { negative, factors: [] }, parameter), RangeError);
}
function save(name) {
  const terms = samples.flatMap(s => s.branches.flatMap(b => b.terms));
  writeFileSync(new URL(`../../tests/Chevie.Tests/Fixtures/${name}.json`, import.meta.url),
    '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
  console.log(name, 'rows:', samples.length, 'terms:', terms.length,
    'quadratic:', terms.filter(t => t.quadratic.length).length,
    'Gauss:', terms.filter(t => t.coefficient.some(([k]) => k % 2)).length);
  samples.length = 0;
}
save('sp-involution-series');

// The full four-single family separates the two columns of half-defect ±2.
// Only one of them can fit on a given pair of ranks 3 and 1.
const chain = ['plus', 3, '42(11,11)'];
const reversed = ['minus', 3, '42(11,11)'];
const singles = [0, 1, 2, 3];
for (let mask = 0; mask < 16; mask++) {
  const order = [singles.filter(i => !(mask & (8 >> i))), singles.filter(i => mask & (8 >> i))];
  sample(order, [], [chain, minus]);
  sample(order, [], [plus, reversed]);
}

const split = [[0, 1], [2, 3]], nonsplit = [[0, 1, 2], [3]];
for (const order of [split, other(split), nonsplit, other(nonsplit)]) {
  for (const component of ['42(11,2)', '42(2,11)', '42(2,2)'])
    sample(order, [], [['plus', 3, component], minus]);
  sample(order, mixed, [chain, minus], free);
  sample(order, [[1, -1, 1]], [plus, reversed], [['eta', 1, -1, 1]]);
  sample(order, [[1, 1, 1], [1, -1, 1]], [chain, minus],
    [['zeta', 1, -1, 1], ['alpha', 1, 1, 1]]);
  sample(order, [[1, 1, 2]], [chain, minus], [['psi', 1, 1, 2]]);
  sample(order, [[2, -1, 1]], [plus, reversed], [['eta', 2, -1, 1]]);
  sample(order, [], [chain, ['minus', 2, '211(11)']], [], { rank: 1, index: 0, rows: [[0, 1], [1]] });
  sample(order, mixed, [chain]);
}
sample([[0, 1, 2], [0, 3, 4]], [], [chain, minus]);
for (const order of [[[0, 1, 2, 4], []], [[], [0, 1, 2, 4]], [[0, 2, 4], [1]], [[1], [0, 2, 4]]]) {
  sample(order, mixed, [chain, minus]);
  sample(order, [[1, -1, 1]], [plus, reversed]);
  sample(order, [], [['plus', 4, '4211(11,11)'], minus]);
  sample(order, [], [chain, ['minus', 2, '211(2)']]);
}
// Six singles reach height three. The two heights again exchange roots.
const six = [[0, 1, 2, 3, 4, 5], []];
sample(six, [], [['plus', 6, '642(11,11,11)'], reversed]);
sample(other(six), [], [chain, ['minus', 6, '642(11,11,11)']]);
save('sp-nonuniform-orthogonal');
