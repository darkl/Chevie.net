// Exact GSp ordinary family metadata from TsChevie (MIT, see PROVENANCE.md).
// node eng/oracles/gsp-characters.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = '99d9c70a6a9c1b2b37bf02191a5955286cb2b61e';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector } = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
function polynomial({ terms }) {
  const out = [];
  for (const { twicePower, coefficient } of terms) {
    assert.equal(coefficient.order, 1);
    assert.equal(twicePower % 2, 0);
    while (out.length <= twicePower / 2) out.push('0');
    out[twicePower / 2] = coefficient.coefficients[0];
  }
  return out;
}
const catalogs = [];
for (const rank of [1, 2, 3, 4]) for (const qMod4 of [1, 3]) {
  const group = { kind: 'gsp', rank, characteristic: 0, qMod4 };
  const picker = ordinaryCharacterSelector(group);
  const page = picker.characters({ limit: 10000 });
  assert.equal(page.nextOffset, null);
  const columns = picker.classes({ limit: 10000 });
  assert.equal(columns.nextOffset, null);
  const identity = columns.items.find(c => c.domain.slots.length === 0 &&
    c.domain.selfDual.length === 1 && c.domain.selfDual[0].root === 'plus' &&
    c.domain.selfDual[0].unipotentLabel === '1'.repeat(2 * rank));
  assert.ok(identity);
  const entries = [];
  for (const [index, row] of page.items.entries()) {
    const { slots, offset, weights, twistStabilizer, negative } = row.domain;
    const mark = row.marks[0];
    const singles = mark.negative.flat().filter(x => !mark.negative.every(r => r.includes(x)));
    const nonuniform = singles.length > 2;
    // Complete lower ranks; higher-rank metadata includes every fixed-only
    // row and a deterministic sample of mixed free/fixed profiles.
    if (rank === 4 && slots.length !== 0 && index % 13 && !nonuniform) continue;
    const pair = { characterId: row.id, classId: identity.id };
    const degree = polynomial(picker.expression(pair).degree);
    const fields = qMod4 === 1 ? [5, 9, 25] : [3, 7, 27];
    entries.push({ index, id: row.id, label: row.label, slots,
      positive: mark.positive, negative: mark.negative, negativeDomain: negative ?? null,
      offset: polynomial(offset), weights, twistStabilizer,
      inputs: row.inputs.map(i => ({ name: i.name, modulus: polynomial(i.modulus) })),
      capacities: row.capacities.map(c => ({ degree: c.degree, sign: c.sign, required: c.required,
        available: polynomial(c.available) })),
      multiplicity: polynomial(row.multiplicity), degree,
      counts: fields.map(q => [String(q), String(picker.multiplicity(row.id, q))])
    });
  }
  const totals = (qMod4 === 1 ? [5, 9, 25] : [3, 7, 27]).map(q => [
    String(q), String(page.items.reduce((s, r) => s + BigInt(picker.multiplicity(r.id, q)), 0n)),
    String(columns.items.reduce((s, c) => s + BigInt(picker.multiplicity(c.id, q)), 0n))
  ]);
  catalogs.push({ rank, qMod4, count: page.items.length, entries, totals });
  console.log('GSp', rank, qMod4, page.items.length, entries.length, 'degree profiles');
}
const filename = new URL('../../tests/Chevie.Tests/Fixtures/gsp-characters.json', import.meta.url);
writeFileSync(filename, JSON.stringify([{ revision, catalogs }])
  .replaceAll('{"rank":', '\n{"rank":').replaceAll('{"index":', '\n{"index":') + '\n');
