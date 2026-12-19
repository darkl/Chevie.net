// Odd-characteristic Sp Jordan columns from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes, unipotentCharacterValues } = await import(new URL('index.js', dist));

const samples = [];
function sample(factors, roots = []) {
  const primary = factors.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const rank = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0)
    + selfDual.reduce((n, b) => n + b.rank, 0);
  const group = rootdatum('sp', 2 * rank);
  const info = symplecticClassTypes(group).classInfo({ primary, selfDual });
  const column = unipotentCharacterValues(group, info.parameter);
  const rows = column.characters.map(({ name, parameter }, i) => {
    assert.equal(column.characterIndices[i], i);
    const label = parameter.kind === 'symbol' ? parameter.symbol.toString() : name;
    return [label, ...coefficients(column.scalar[i])];
  });
  samples.push({ dimension: 2 * rank, primary, selfDual, typeName: info.name, rows });
  return column;
}

for (const sign of [1, -1]) {
  sample([[1, sign, 1]]);
  sample([[1, sign, 1, 1]]);
  sample([[1, sign, 2, 1]]);
  sample([[2, sign, 1, 1]]);
  sample([[1, sign, 1]], [['minus', 2, '22(2)']]);
  sample([[1, sign, 1]], [['minus', 1, '2(2)'], ['plus', 1, '2(11)']]);
}
for (const root of ['plus', 'minus']) {
  sample([], [[root, 1, '2(11)']]);
  sample([], [[root, 3, '42(11,2)']]);
}

// Opposite component choices agree on the uniform part but separate the cuspidal row.
const [same, opposite] = ['2(11)', '2(2)'].map(label =>
  sample([], [['plus', 1, '2(11)'], ['minus', 1, label]]));
assert.deepEqual(same.uniform.map(coefficients), opposite.uniform.map(coefficients));
assert.notDeepEqual(coefficients(same.scalar.at(-1)), coefficients(opposite.scalar.at(-1)));

sample([], [['plus', 1, '11'], ['minus', 2, '1111']]);
for (const label of ['211(11)', '211(2)']) {
  sample([], [['plus', 1, '2(11)'], ['minus', 2, label]]);
  sample([[1, -1, 2, 1]], [['plus', 1, '2(11)'], ['minus', 2, label]]);
}
sample([[2, -1, 1], [1, 1, 1], [1, 1, 1]], [['minus', 1, '11']]);
sample([[2, -1, 1, 1]], [['plus', 1, '2(2)'], ['minus', 1, '2(11)']]);
sample([], [['plus', 2, '211(11)'], ['minus', 2, '211(2)']]);
const high = sample([], [['plus', 3, '42(11,11)'], ['minus', 3, '42(11,11)']]);
assert.deepEqual(coefficients(high.almost.at(-1)), ['0', '0', '0', '0', '0', '1']);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-unipotent-columns.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('Sp columns:', samples.length, 'rows:', samples.reduce((n, s) => n + s.rows.length, 0));
