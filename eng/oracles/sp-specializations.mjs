// Public TsChevie specialization on supplied Sp marks (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, symplecticCharacterExpression, symplecticInvolutionSeriesExpression,
  ClassicalSymbol, Rational } = await import(new URL('index.js', dist));
const fixtures = new URL('../../tests/Chevie.Tests/Fixtures/', import.meta.url);
const inputs = name => JSON.parse(readFileSync(new URL('sp-' + name + '.json', fixtures), 'utf8'));
const torus = inputs('deligne-lusztig');
const samples = [];

// Reuse labeled inputs only. Recompute every degree, value and ordered
// contribution from the public ordinary character expression.
function sample(input, checks) {
  const { dimension, primary, selfDual, typeName, word, negative, positive } = input;
  const group = rootdatum('sp', dimension);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  assert.equal(info.name, typeName);
  const factors = word ? input.torus.map(t => ({
    degree: t.indices.length, sign: t.sign, character: t.character, partition: [1],
  })) : input.factors.map(({ character, degree, sign, partition }) => ({ character, degree, sign, partition }));
  const residual = input.residual && { rank: input.residual.rank, characterIndex: input.residual.characterIndex };
  const row = negative
    ? symplecticInvolutionSeriesExpression(group, {
      negative, positive: positive && new ClassicalSymbol(positive.rows), factors,
    }, info.parameter)
    : symplecticCharacterExpression(group, { characteristic: 0, factors, residual }, info.parameter);
  const marks = checks.map(({ q, phases, exponents, valid = true }) => {
    const eigenvalues = Object.fromEntries(phases.map((phase, i) => {
      const [a, b] = phase.split('/').map(Number);
      return ['x' + (i + 1), new Rational(a, b)];
    }));
    const evaluate = () => row.specialize({ fieldSize: q, eigenvalues, character: exponents });
    const mark = { q, phases, exponents, valid };
    if (!valid) {
      assert.throws(evaluate, RangeError);
      return mark;
    }
    const result = evaluate();
    const degree = String(row.degree.evaluate(BigInt(q)));
    if (negative) {
      assert.equal(String(result.degree), degree);
      return { ...mark, degree, value: result.value };
    }
    const terms = result.terms.map(({ coefficient, theta, contribution }) =>
      ({ coefficient: String(coefficient), theta, contribution }));
    return { ...mark, degree, value: { a: result.value }, terms };
  });
  samples.push({ dimension, primary, selfDual, typeName, word, factors, negative,
    positive: positive ? { rank: positive.rank, characterIndex: positive.index } : residual, marks });
}

for (const { index, marks } of inputs('regular-characters'))
  if (marks.length) sample(torus[index], marks);
for (const name of ['levi-characters', 'uniform-residual', 'nonuniform-residual'])
  for (const row of inputs(name))
    if (row.marks.length) sample(row, row.marks);

const mark = (q, phases = [], exponents = [], valid = true) => ({ q, phases, exponents, valid });
const levi = inputs('levi-characters');
// Split norms, reciprocals inside norms, unitary returns and the central root.
for (const index of [1, 6, 24, 29]) sample(levi[index], [mark(5, ['1/24'], [-1])]);
for (const index of [3, 26, 21, 44]) sample(levi[index], [mark(5, [], [1])]);

const ordered = inputs('involution-series');
for (const index of [0, 1, 10, 20, 30])
  sample(ordered[index], [3, 5, 9, 25, 27].map(q => mark(q)));
for (const index of [40, 41, 48, 56])
  sample(ordered[index], [mark(5, ['1/4']), mark(9, ['1/8']), mark(27, ['1/13'])]);
sample(ordered[3], [mark(7, ['1/6'], [1]), mark(9, ['-1/8'], [-1]),
  mark(5, ['1/4'], [2], false), mark(5, ['1/6'], [1], false)]);
sample(ordered[4], [mark(5, ['1/6'], [1]), mark(7, ['1/8'], [-1])]);
sample(ordered[9], [mark(7, ['1/6', '1/8'], [1, 2])]);
for (const index of [2, 3, 6]) sample(inputs('nonuniform-orthogonal')[index], [mark(3), mark(9)]);

const combined = inputs('combined-symbols');
for (const index of [0, 1])
  sample(combined[index], [mark(7, ['1/6'], [1]), mark(9, ['1/8'], [1]), mark(27, ['1/13'], [-1])]);
sample(combined[8], [mark(9, ['1/10'], [1]), mark(3, ['1/4'], [1])]);
sample(combined[9], [mark(3), mark(5), mark(9), mark(27)]);

const marks = samples.flatMap(s => s.marks);
writeFileSync(new URL('sp-specializations.json', fixtures),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('Expressions:', samples.length, 'accepted:', marks.filter(m => m.valid).length,
  'rejected:', marks.filter(m => !m.valid).length, 'terms:', marks.flatMap(m => m.terms ?? []).length);
