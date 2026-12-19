// Odd-characteristic Sp rows with GL, GU and optional residual factors (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, symplecticCharacterExpression, unipotentCharacters, Rational } =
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
function sample(dual, blocks, roots = [], checks = [], residual = { rank: 0, characterIndex: 0 }) {
  const factors = dual.map(([character, degree, sign, ...partition]) =>
    ({ character, degree, sign, partition }));
  const primary = blocks.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const rank = factors.reduce((n, f) => n + f.degree * f.partition.reduce((a, b) => a + b), residual.rank);
  const group = rootdatum('sp', 2 * rank);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  const row = symplecticCharacterExpression(group, { characteristic: 0, factors, residual }, info.parameter);
  assert.deepEqual(row.character.residual, residual);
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

// The ordinary formula accepts a residual unipotent row in catalog order.
// A singleton Fourier family has no nonuniform almost-character columns.
function catalogRows(rank) {
  const catalog = unipotentCharacters(rootdatum('sp', 2 * rank));
  const uniform = new Set(catalog.families.filter(f => f.characterIndices.length === 1)
    .map(f => f.characterIndices[0]));
  return catalog.characters.map(({ name, parameter }, index) => ({
    rowName: parameter.kind === 'partition' ? name : parameter.symbol.toString(),
    uniform: uniform.has(index),
  }));
}
const domain = [1, 2, 3, 4, 5].map(catalogRows);
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-residual-domain.json', import.meta.url),
  '[\n' + domain.map(rows => JSON.stringify(rows)).join(',\n') + '\n]\n');

samples.length = 0;
function residual(rank, characterIndex, dual, blocks, roots = [], checks = []) {
  const { rowName, uniform } = domain[rank - 1][characterIndex];
  assert(uniform);
  sample(dual, blocks, roots, checks, { rank, characterIndex });
  samples.at(-1).residual = { rank, characterIndex, rowName };
}

// Rank one retains the A1 order, Steinberg before trivial.
for (const index of [0, 1]) {
  for (const sign of [1, -1]) {
    const dual = [['eta', 1, sign, 1]];
    residual(1, index, dual, [[1, sign, 1]], [['plus', 1, '11']], [
      [5, [[1, 5 - sign]], [1]], [5, [[1, 5 - sign]], [(5 - sign) / 2], short],
    ]);
    residual(1, index, dual, [[1, sign, 2]]);
    residual(1, index, dual, [], [['minus', 1, '2(2)'], ['plus', 1, '2(11)']]);
    residual(1, index, dual, [[2, -1, 1]], [], [[3, [[1, 10]], [0], short]]);
    residual(1, index, [['eta', 1, sign, 2]], [[1, sign, 2]], [['minus', 1, '11']]);
  }
  residual(1, index, [['zeta', 1, 1, 1], ['alpha', 1, 1, 1]], [[1, 1, 1], [1, 1, 1]],
    [['plus', 1, '2(2)']], [[7, [[1, 6], [1, 3]], [1, 2]], [7, [[1, 6], [1, 3]], [1, -1], overlap]]);
}
for (const index of [2, 3]) {
  residual(2, index, [['eta', 1, -1, 1]], [], [['plus', 1, '2(11)'], ['minus', 2, '211(2)']]);
  residual(2, index, [['psi', 1, 1, 1, 1]], [[1, 1, 2]], [['minus', 2, '22(11)']]);
  residual(2, index, [['psi', 2, -1, 1]], [[2, -1, 1], [1, 1, 1, 1]]);
  residual(2, index, [['zeta', 1, -1, 2], ['alpha', 1, 1, 1]], [[1, 1, 1], [1, -1, 2]],
    [['plus', 2, '22(2)']], [[5, [[1, 4], [1, 6]], [1, 1]], [5, [[1, 6], [1, 4]], [1, 1], /declared field/]]);
}
for (const index of [1, 3, 5, 8]) {
  residual(3, index, [['eta', 1, -1, 1]], [[1, -1, 1]], [['plus', 3, '111111']]);
  residual(3, index, [['eta', 1, 1, 1]], [[1, 1, 2]], [['plus', 1, '2(11)'], ['minus', 1, '2(2)']]);
  residual(3, index, [], [[1, -1, 1]], [['minus', 2, '22(2)']]);
}
residual(4, 7, [['psi', 1, -1, 2, 1]], [[1, -1, 2, 1], [2, 1, 1]], [['minus', 2, '22(11)']]);
residual(4, 8, [['psi', 1, -1, 2, 1]], [[1, -1, 2, 1]], [['plus', 4, '11111111']]);
residual(5, 22, [['psi', 1, 1, 1]], [[1, 1, 1]], [['plus', 2, '211(11)'], ['minus', 3, '42(11,2)']]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-uniform-residual.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const residualMarks = samples.flatMap(s => s.marks);
console.log('Uniform residual rows:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'zero:', samples.filter(s => !s.terms.length).length, 'accepted:', residualMarks.filter(m => m.valid).length,
  'rejected:', residualMarks.filter(m => !m.valid).length);

// Nonuniform Fourier families. Change one rational component while fixing
// the ordinary Green data. The difference detects the paired local traces.
samples.length = 0;
function nonuniform(rank, characterIndex, dual, blocks, roots = [], checks = []) {
  const { rowName, uniform } = domain[rank - 1][characterIndex];
  assert(!uniform);
  sample(dual, blocks, roots, checks, { rank, characterIndex });
  samples.at(-1).residual = { rank, characterIndex, rowName };
}

for (const index of [0, 1, 4, 5]) {
  for (const sign of [1, -1]) {
    const dual = [['eta', 1, sign, 1]];
    for (const label of ['2(11)', '2(2)']) {
      nonuniform(2, index, dual, [[1, sign, 1]], [['minus', 1, label], ['plus', 1, '2(11)']], [
        [5, [[1, 5 - sign]], [1]], [5, [[1, 5 - sign]], [(5 - sign) / 2], short],
      ]);
    }
    assert.notDeepEqual(samples.at(-2).terms, samples.at(-1).terms);
    // The named cycle can also enter a self-dual space in the paired series.
    nonuniform(2, index, dual, [], [['plus', 2, '211(2)'], ['minus', 1, '2(11)']]);
    nonuniform(2, index, dual, [[1, sign, 2]], [['minus', 1, '2(2)']]);
    nonuniform(2, index, dual, [[3, -1, 1]]);
  }
  nonuniform(2, index, [['zeta', 1, -1, 2], ['alpha', 1, 1, 1]], [[1, 1, 1], [1, -1, 2]],
    [['minus', 1, '2(2)'], ['plus', 1, '2(11)']]);
}
for (const index of [0, 2, 4, 6, 7, 9, 10, 11]) {
  nonuniform(3, index, [['eta', 1, -1, 1]], [[1, -1, 2]], [['plus', 1, '2(11)'], ['minus', 1, '2(2)']]);
  nonuniform(3, index, [['eta', 1, 1, 1]], [[1, 1, 1]], [['plus', 1, '2(2)'], ['minus', 2, '211(11)']]);
  nonuniform(3, index, [], [[1, -1, 1]], [['plus', 1, '2(11)'], ['minus', 1, '2(2)']]);
}
nonuniform(4, 21, [['psi', 1, -1, 1, 1]], [[1, -1, 2], [1, 1, 1]],
  [['plus', 1, '2(11)'], ['minus', 2, '211(2)']]);
nonuniform(5, 0, [['psi', 2, -1, 1]], [[2, -1, 1], [1, -1, 2]],
  [['plus', 2, '211(11)'], ['minus', 1, '2(2)']]);

// The defect-five seed requires rank three at both self-dual eigenvalues.
domain.push(catalogRows(6));
const seed = domain[5].findIndex(row => row.rowName === '(0,1,2,3,4|)');
assert(seed >= 0);
nonuniform(6, seed, [['eta', 1, 1, 1]], [[1, 1, 1]],
  [['plus', 3, '42(11,11)'], ['minus', 3, '42(11,11)']]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-nonuniform-residual.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const nonuniformMarks = samples.flatMap(s => s.marks);
console.log('Nonuniform residual rows:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'zero:', samples.filter(s => !s.terms.length).length, 'accepted:', nonuniformMarks.filter(m => m.valid).length,
  'rejected:', nonuniformMarks.filter(m => !m.valid).length);
