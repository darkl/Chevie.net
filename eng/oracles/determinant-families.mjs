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

// Compare every family with the finite catalog on small fields where the
// intermediate quotient represents the group. PSL and PSU use image descent.
function checkFinite(group, step, q, rows, columns) {
  const { kind, dimension, frobenius, kernelCoordinates } = group;
  if (kind === 'psl' || kind === 'psu') return;
  const form = step === 1 ? 'linear' : 'unitary';
  const kernelOrder = group.kernelOrder ?? (['pgl', 'pgu'].includes(kind) ? dimension : 1);
  const finite = intermediateTypeACatalog(dimension, form, {
    kernelOrder, frobenius, kernelCoordinates: kernelCoordinates?.map(BigInt),
  }).at(q);
  function check(items, families) {
    const keys = new Set(), counts = new Map();
    for (const { key, family } of items) {
      assert(!keys.has(key));
      keys.add(key);
      const profile = family.profile.primary.map(p => p.degree + ':[' + p.partition + ']@' + p.residue).join(' | ');
      const mark = 'index' in family ? ' constituent ' + family.index + '/' + family.order
        : ' obstruction ' + family.obstruction + ' mark ' + family.labelPower + '/' + family.markCount;
      const label = 'h=' + family.profile.order + '/' + profile + mark;
      counts.set(label, (counts.get(label) ?? 0) + 1);
    }
    for (const f of families) assert.equal(counts.get(f.series + '/' + f.label) ?? 0, +f.values[0]);
    assert.equal(keys.size, families.reduce((n, f) => n + Number(f.values[0]), 0));
  }
  check(finite.rows(), rows);
  check(finite.classes(), columns);
}

function sample(request, q) {
  const fields = [String(q), String(BigInt(q) ** 81n)];
  const { group, field, id } = ordinaryTypeABranches(request).find(({ field: f }) => {
    let a = f.modulus, b = q - f.step;
    while (b) [a, b] = [b, a % b];
    return a === f.index;
  });
  const picker = ordinaryCharacterSelector(group);
  function encode({ items, nextOffset }) {
    assert.equal(nextOffset, null);
    assert.equal(new Set(items.map(f => f.id)).size, items.length);
    return items.map(f => {
      const { order, permutation, translationOrder, central, slots } = f.domain;
      const { extensionCount, variables } = central;
      return {
        series: f.series, label: f.label, suffix: f.id.slice(id.length), order, translationOrder,
        extensionCount, variables, permutation, mark: f.marks[0],
        slots: slots.map(({ slope, stride, ...p }, i) => ({
          ...p, name: f.inputs[i].name, modulus: coefficients(f.inputs[i].modulus),
          slope: coefficients(slope), stride: coefficients(stride),
        })),
        capacities: f.capacities.map(({ available, ...c }) => ({ ...c, available: coefficients(available) })),
        invariant: coefficients(f.degree ?? f.centralizerOrder),
        multiplicity: coefficients(f.multiplicity), values: fields.map(q => picker.multiplicity(f.id, q)),
      };
    });
  }
  const rows = encode(picker.characters({ limit: 500 }));
  const columns = encode(picker.classes({ limit: 500 }));
  checkFinite(group, field.step, q, rows, columns);
  console.log(group.kind, group.dimension, q, rows.length, columns.length);
  return { group, fields, rows, columns };
}

const cases = [
  ...['sl', 'psl', 'pgl'].map(kind => sample({ kind, dimension: 3 }, 4)),
  ...['su', 'psu', 'pgu'].map(kind => sample({ kind, dimension: 3 }, 2)),
  sample({ kind: 'sl', dimension: 2 }, 3),
  sample({ kind: 'psl', dimension: 2 }, 5),
  sample({ kind: 'type-a', dimension: 4, form: 'unitary', kernelOrder: 2 }, 3),
  sample({ kind: 'type-a', dimension: 4, form: 'linear', kernelOrder: 2, kernelCoordinates: ['1'] }, 5),
  sample({ kind: 'type-a', dimension: 2, form: 'unitary', kernelOrder: 2,
    kernelCoordinates: ['1', '0'], frobenius: [[0, -1], [1, 0]] }, 2),
];
const file = new URL('../../tests/Chevie.Tests/Fixtures/determinant-families.json', import.meta.url);
writeFileSync(file, '[\n' + cases.map(({ rows, columns, ...info }) =>
  JSON.stringify(info).slice(0, -1) + ',"rows":[\n' + rows.map(r => JSON.stringify(r)).join(',\n')
  + '\n],"columns":[\n' + columns.map(c => JSON.stringify(c)).join(',\n') + '\n]}').join(',\n') + '\n]\n');
