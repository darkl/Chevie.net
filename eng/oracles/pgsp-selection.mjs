// Exact adjoint PGSp catalogs and marked descent from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/pgsp-selection.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial, terms, marked } from './pgsp-data.mjs';
const root = resolve(process.argv[2]);
const revision = '30a4cb03a71fdbf96b6f1a8c6aa1644063a0b32e';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const catalogs = [];
for (const rank of [1, 2, 3, 4]) for (const residue of [1, 3]) {
  if (rank === 4 && residue === 1) continue;
  const picker = a.ordinaryCharacterSelector({ kind: 'pgsp', rank, characteristic: 0, qMod4: residue });
  const rows = picker.characters({ limit: 10000 }).items;
  const columns = picker.classes({ limit: 10000 }).items;
  const identity = columns.find(c => !c.domain.slots.length && c.domain.selfDual.length === 1 &&
    c.domain.selfDual[0].root === 'plus' && c.domain.selfDual[0].unipotentLabel === '1'.repeat(2 * rank));
  assert.ok(identity);
  const qs = residue === 1 ? [5, 9, 25] : [3, 7, 27];
  const fields = [...qs.map(String), String(3n ** BigInt(residue === 1 ? 100 : 101))];
  function entry(f, index, character = false) {
    const inputs = f.inputs.map(i => ({ name: i.name,
      ...(i.kind === 'residue' ? { modulus: polynomial(i.modulus) } : { fieldDegree: i.element.expression.degree }) }));
    return { index, id: f.id, label: f.label, domain: f.domain, marks: f.marks, inputs,
      capacities: f.capacities.map(c => ({ ...c, available: polynomial(c.available) })),
      multiplicity: polynomial(f.multiplicity),
      ...(character ? { degree: polynomial(picker.expression({ characterId: f.id, classId: identity.id }).degree),
        offset: polynomial(f.domain.offset), constant: polynomial(f.domain.multiplier.constant) } :
        { centralizer: polynomial(f.centralizerOrder) }),
      counts: fields.map(q => [q, picker.multiplicity(f.id, q)]) };
  }
  const selected = new Map();
  const add = (r, c) => selected.set(r + '/' + c, [r, c]);
  if (rank === 1) for (let r = 0; r < rows.length; r++) for (let c = 0; c < columns.length; c++) add(r, c);
  else if (rank < 4) {
    for (let i = 0; i < Math.min(20, rows.length); i++)
      add(Math.floor(i * (rows.length - 1) / 19), Math.floor(i * (columns.length - 1) / 19));
    for (const [r, row] of rows.entries()) if (!row.domain.slots.length && row.domain.negative?.degenerate)
      for (const [c, col] of columns.entries()) if (col.domain.selfDual[0]?.root === 'exchanged') add(r, c);
    if (rank === 2) for (const [r, row] of rows.entries())
      if (!row.domain.slots.length && row.marks[0].positive[0].join() === '0,1,2')
        for (const [c, col] of columns.entries()) if (!col.domain.slots.length && col.domain.selfDual.length === 2) add(r, c);
  } else {
    const r = rows.findIndex(row => row.marks[0].negative[0]?.join() === '0,1,2,3' &&
      !row.marks[0].negative[1].length && !row.domain.slots.length && row.marks[0].positive[0].join() === '0');
    const c = columns.findIndex(col => col.domain.selfDual.length === 2 &&
      col.domain.selfDual[0].rank === 1 && col.domain.selfDual[0].unipotentLabel === '2(11)' &&
      col.domain.selfDual[1].rank === 3 && col.domain.selfDual[1].unipotentLabel === '42(11,11)');
    assert.ok(r >= 0 && c >= 0); add(r, c);
  }
  const pairs = [];
  for (const [r, c] of selected.values()) {
    const selection = { characterId: rows[r].id, classId: columns[c].id };
    const full = picker.expression(selection, { limit: 100000 });
    const decoded = terms(full.value); assert.equal(decoded.nextOffset, null);
    const pages = [...new Set([0, 1, decoded.items.length, decoded.items.length + 2])].map(offset => ({
      offset, limit: 1, ...terms(picker.expression(selection, { offset, limit: 1 }).value)
    }));
    const points = [];
    for (const q of qs) {
      if (BigInt(picker.multiplicity(rows[r].id, String(q))) === 0n ||
          BigInt(picker.multiplicity(columns[c].id, String(q))) === 0n) continue;
      const point = marked(a, columns[c], rows[r], q);
      if (!point) continue;
      const value = picker.specialize(selection, point);
      assert.equal(value.radicand, '1'); assert.deepEqual(value.b.coefficients, ['0']);
      const parse = x => new a.Rational(...x.split('/').map(BigInt));
      const transported = { ...point, eigenvalues: Object.fromEntries(Object.entries(point.eigenvalues)
        .map(([name, x]) => [name, String(parse(x).add(new a.Rational(BigInt(name === 'mu' ? 2 : 1), BigInt(q - 1))))])) };
      assert.deepEqual(picker.specialize(selection, transported), value);
      points.push({ ...point, transported: transported.eigenvalues, value: value.a });
    }
    pairs.push({ row: r, column: c, ...selection, degree: polynomial(full.degree), terms: decoded.items, pages, points });
  }
  const rs = rank < 4 ? rows.map((_, i) => i) : [...new Set(pairs.map(p => p.row))];
  const cs = rank < 4 ? columns.map((_, i) => i) : [...new Set(pairs.map(p => p.column))];
  catalogs.push({ rank, residue, complete: rank < 4, rowCount: rows.length, classCount: columns.length,
    rows: rs.map(i => entry(rows[i], i, true)), columns: cs.map(i => entry(columns[i], i)), pairs,
    totals: qs.map(q => [String(q),
      String(rows.reduce((s, r) => s + BigInt(picker.multiplicity(r.id, String(q))), 0n)),
      String(columns.reduce((s, c) => s + BigInt(picker.multiplicity(c.id, String(q))), 0n))]) });
  console.log('PGSp', rank, residue, rows.length, columns.length, pairs.length, 'pairs');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/pgsp-selection.json', import.meta.url),
  JSON.stringify([{ revision, previousRevision: '99d9c70a6a9c1b2b37bf02191a5955286cb2b61e', catalogs }])
    .replaceAll('{"rank":', '\n{"rank":').replaceAll('{"index":', '\n{"index":').replaceAll('{"row":', '\n{"row":') + '\n');
