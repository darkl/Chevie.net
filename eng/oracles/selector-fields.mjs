// Exact family counts and attainable determinant branches from the public TsChevie selector.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const cwd = resolve(process.argv[2]);
const revision = 'd0a523d82136a27f9014f6aaf1b7adbd89ab2dbf';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector, ordinaryTypeABranches, intermediateTypeACatalog } =
  await import(pathToFileURL(resolve(cwd, 'dist/index.js')));

function save(name, data) {
  const file = new URL('../../tests/Chevie.Tests/Fixtures/' + name + '.json', import.meta.url);
  writeFileSync(file, '[\n' + data.map(row => JSON.stringify(row)).join(',\n') + '\n]\n');
}

function coefficients({ terms }) {
  const result = [];
  for (const { twicePower, coefficient } of terms) {
    assert.equal(coefficient.order, 1);
    assert.equal(twicePower % 2, 0);
    while (result.length < twicePower / 2) result.push('0');
    result.push(coefficient.coefficients[0]);
  }
  return result;
}

// Include the large extension, large prime and square from ordinary-field-counts.test.ts.
const p = 2n ** 61n - 1n;
const large = [2n ** 127n, p, p ** 2n, 65537n ** 7n, 101n ** 36n];
const counts = [];
for (const kind of ['gl', 'gu']) {
  for (const dimension of [2, 4]) {
    const picker = ordinaryCharacterSelector({ kind, dimension });
    const fields = (dimension === 2 ? [2, 3, 4, ...large] : [2, 3, 5, 9, p]).map(String);
    const rows = picker.characters().items;
    for (const [i, c] of picker.classes().items.entries()) {
      assert.deepEqual(c.multiplicity, rows[i].multiplicity);
      const values = fields.map(q => picker.multiplicity(c.id, q));
      assert.deepEqual(values, fields.map(q => picker.multiplicity(rows[i].id, q)));
      counts.push({ kind, dimension, label: c.label, polynomial: coefficients(c.multiplicity), fields, values });
    }
  }
}
save('linear-counts', counts);

const requests = [
  ...['sl', 'su', 'psl', 'psu', 'pgl', 'pgu'].map(kind => ({ kind, dimension: 3 })),
  { kind: 'sl', dimension: 1 }, { kind: 'sl', dimension: 2 }, { kind: 'su', dimension: 7 },
  { kind: 'type-a', dimension: 6, form: 'linear', kernelOrder: 2 },
  { kind: 'type-a', dimension: 6, form: 'unitary', kernelOrder: 3, kernelCoordinates: ['1'] },
  { kind: 'type-a', dimension: 4, form: 'linear', kernelOrder: 4, kernelCoordinates: ['1', '0'],
    frobenius: [[0, -1], [1, 0]] },
  { kind: 'type-a', dimension: 3, form: 'linear', kernelOrder: 3,
    kernelCoordinates: ['9007199254740994'], frobenius: [[-1]] },
];
const branches = [];
for (const request of requests) {
  for (const { group, id, field } of ordinaryTypeABranches(request)) {
    const picker = ordinaryCharacterSelector(group);
    const first = picker.classes({ limit: 1 }).items[0];
    const fields = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 27, 29, ...large].map(String);
    const admitted = fields.map(q => {
      try {
        picker.multiplicity(first.id, q);
        return true;
      } catch (error) {
        assert.match(error.message, /outside the selected field branch/);
        return false;
      }
    });
    const form = field.step === 1 ? 'linear' : 'unitary';
    const kernelOrder = group.kernelOrder ?? (['pgl', 'pgu'].includes(group.kind) ? group.dimension : 1);
    const { obstructionCount, determinantIndex, scalarKernel } = intermediateTypeACatalog(
      group.dimension, form, { kernelOrder, kernelCoordinates: group.kernelCoordinates?.map(BigInt), frobenius: group.frobenius }).branch(field.index);
    branches.push({ request, id, index: field.index, step: field.step, kernelOrder,
      characteristic: field.characteristic === 'odd' ? null : field.characteristic,
      requiredPrimePart: field.requiredPrimePart, obstructionCount, determinantIndex, scalarKernel, fields, admitted });
  }
}
save('determinant-branches', branches);
console.log(counts.length, 'profiles,', branches.length, 'branches');
