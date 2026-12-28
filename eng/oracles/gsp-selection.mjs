// Exact GSp common-selector class IDs and term pages (MIT, see PROVENANCE.md).
// node eng/oracles/gsp-selection.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = '99d9c70a6a9c1b2b37bf02191a5955286cb2b61e';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector } = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const supplied = JSON.parse(readFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gsp-values.json', import.meta.url)));
function polynomial({ terms }) {
  const out = ['0'];
  for (const { twicePower, coefficient } of terms) {
    assert.equal(coefficient.order, 1);
    assert.equal(twicePower % 2, 0);
    assert.equal(coefficient.coefficients.length, 1);
    while (out.length <= twicePower / 2) out.push('0');
    out[twicePower / 2] = coefficient.coefficients[0];
  }
  return out;
}
function terms(message) {
  assert.equal(message.kind, 'generic');
  return { nextOffset: message.terms.nextOffset, items: message.terms.items.map(t => ({
    coefficient: polynomial(t.coefficient),
    arguments: t.phase.arguments,
    powers: t.phase.powers.map(p => ({ argument: p.argument, exponent: polynomial(p.exponent) }))
  })) };
}
const catalogs = [];
for (const [rank, residue] of [[1, 1], [1, 3], [2, 1], [2, 3], [3, 1], [3, 3], [4, 3], [5, 1]]) {
  const picker = ordinaryCharacterSelector({ kind: 'gsp', rank, characteristic: 0, qMod4: residue });
  const columns = [];
  let next = 0;
  const advance = () => {
    if (next === null) return;
    const page = picker.classes({ offset: next, limit: 32 });
    columns.push(...page.items);
    next = page.nextOffset;
  };
  if (rank <= 3) while (next !== null) advance();
  const chosen = supplied.filter(s => s.rank === rank && s.qMod4 === residue && s.multiplier === 'mu');
  const pairs = [];
  for (const test of chosen) {
    const matches = c => c.domain.multiplierSquareClass === test.branch &&
      JSON.stringify(c.domain.slots) === JSON.stringify(test.profile.primary) &&
      JSON.stringify(c.domain.selfDual) === JSON.stringify(test.profile.selfDual);
    let column = columns.findIndex(matches);
    while (column < 0 && next !== null) { advance(); column = columns.findIndex(matches); }
    assert.ok(column >= 0, test.name);
    const selection = { characterId: test.characterId, classId: columns[column].id };
    const expression = picker.expression(selection, { limit: 100000 });
    const full = terms(expression.value);
    assert.equal(full.nextOffset, null);
    assert.deepEqual(full.items, test.terms);
    const pages = [...new Set([0, 1, Math.max(0, full.items.length - 1), full.items.length, full.items.length + 3])]
      .map(offset => ({ offset, limit: 1, ...terms(picker.expression(selection, { offset, limit: 1 }).value) }));
    const points = test.points.map(point => {
      const input = { fieldSize: point.q, eigenvalues: point.eigenvalues, character: point.exponents };
      const value = picker.specialize(selection, input);
      assert.deepEqual(value.b, { order: 1, coefficients: ['0'] });
      assert.equal(value.radicand, '1');
      assert.deepEqual(value.a, point.value);
      return { ...input, degree: point.degree, value: value.a };
    });
    pairs.push({ name: test.name, column, ...selection, characterLabel: test.characterLabel,
      degree: polynomial(expression.degree), terms: full.items, pages, points });
  }
  const fields = residue === 1 ? [5n, 9n, 25n, 3n ** 100n] : [3n, 7n, 27n, 3n ** 101n];
  const indices = rank <= 3 ? columns.map((_, i) => i) : [...new Set(pairs.map(p => p.column))];
  const entries = indices.map(index => {
    const c = columns[index];
    const inputs = c.inputs.map(i => {
      assert.equal(i.kind, 'eigenvalue');
      assert.equal(i.element.expression.kind, 'eigenvalue');
      return { name: i.name, fieldDegree: i.element.expression.degree };
    });
    return { index, id: c.id, label: c.label, domain: c.domain, inputs,
      multiplicity: polynomial(c.multiplicity), centralizer: polynomial(c.centralizerOrder),
      capacities: c.capacities.map(s => ({ degree: s.degree, sign: s.sign,
        required: s.required, available: polynomial(s.available) })),
      counts: fields.map(q => [String(q), picker.multiplicity(c.id, String(q))]) };
  });
  const totals = rank <= 3 ? fields.map(q => [String(q),
    String(columns.reduce((sum, c) => sum + BigInt(picker.multiplicity(c.id, String(q))), 0n))]) : [];
  catalogs.push({ rank, residue, complete: rank <= 3, classCount: next === null ? columns.length : null,
    columns: entries, pairs, totals });
  console.log('GSp', rank, residue, entries.length, 'class records,', pairs.length, 'selected values');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gsp-selection.json', import.meta.url),
  JSON.stringify([{ revision, catalogs }])
    .replaceAll('{"rank":', '\n{"rank":').replaceAll('{"index":', '\n{"index":').replaceAll('{"name":', '\n{"name":') + '\n');
