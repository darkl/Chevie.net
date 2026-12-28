// Finite-image PSp catalogs and marked Sp descent from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/psp-selection.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial, marked } from './pgsp-data.mjs';
import { power } from './sp-character-data.mjs';
const root = resolve(process.argv[2]);
const revision = '3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
function terms(value, residue, coreSign) {
  const branch = value.kind === 'cases' ?
    value.branches.find(b => b.condition.residue === residue) : value;
  assert.ok(branch);
  if (branch.coreCentralSign !== undefined) assert.equal(branch.coreCentralSign, coreSign);
  return { coreSign, nextOffset: branch.terms.nextOffset,
    items: branch.terms.items.map(t => ({
      coefficient: t.coefficient.terms,
      arguments: t.phase.arguments.map(x => (x.kind === 'product' ? x.factors : [x]).map(power)),
      quadratic: t.phase.powers.map(p => {
        assert.equal(p.argument.kind, 'eigenvalue');
        return { orbit: p.argument.name, exponent: polynomial(p.exponent) };
      })
    })) };
}
const catalogs = [];
for (const rank of [1, 2, 3, 4]) for (const residue of [1, 3]) {
  const picker = a.ordinaryCharacterSelector({ kind: 'psp', rank, characteristic: 0, qMod4: residue });
  const rows = picker.characters({ limit: 10000 }).items;
  const columns = picker.classes({ limit: 10000 }).items;
  const identity = columns.find(c => !c.domain.slots.length && c.domain.selfDual.length === 1 &&
    c.domain.selfDual[0].root === 'plus' && c.domain.selfDual[0].unipotentLabel === '1'.repeat(2 * rank));
  assert.ok(identity);
  const qs = residue === 1 ? [5, 9, 25] : [3, 7, 27];
  const fields = [...qs.map(String), String(3n ** BigInt(residue === 1 ? 100 : 101))];
  function entry(f, index, character = false) {
    return { index, id: f.id, label: f.label, domain: f.domain, marks: f.marks,
      inputs: f.inputs.map(i => ({ name: i.name, ...(i.kind === 'residue' ?
        { modulus: polynomial(i.modulus) } : { fieldDegree: i.element.expression.degree }) })),
      capacities: f.capacities.map(c => ({ ...c, available: polynomial(c.available) })),
      multiplicity: polynomial(f.multiplicity),
      ...(character ? { degree: polynomial(picker.expression({ characterId: f.id, classId: identity.id }).degree),
        offset: polynomial(f.domain.offset) } : { centralizer: polynomial(f.centralizerOrder) }),
      counts: fields.map(q => [q, picker.multiplicity(f.id, q)]) };
  }
  const selected = new Map();
  const add = (r, c) => selected.set(r + '/' + c, [r, c]);
  if (rank === 1) for (let r = 0; r < rows.length; r++) for (let c = 0; c < columns.length; c++) add(r, c);
  else if (rank < 4) {
    for (let i = 0; i < Math.min(24, rows.length); i++)
      add(Math.floor(i * (rows.length - 1) / 23), Math.floor(i * (columns.length - 1) / 23));
    if (rank === 2) {
      for (const [r, row] of rows.entries())
        if (!row.domain.slots.length && (row.domain.negative ||
          row.marks[0].positive[0].join() === '0,1,2' && !row.marks[0].positive[1].length))
          for (const [c, col] of columns.entries())
            if (col.domain.selfDual.length === 2 && !col.domain.slots.length) add(r, c);
    }
  } else {
    for (const [r, row] of rows.entries()) {
      const n = row.marks[0].negative;
      if (!row.domain.slots.length && (n[0]?.join() === '0,1,2,3' && !n[1].length ||
        n[1]?.join() === '0,1,2,3' && !n[0].length))
        for (const [c, col] of columns.entries())
          if (!col.domain.slots.length && col.domain.selfDual.length === 2 &&
            col.domain.selfDual[0].rank === 1 && col.domain.selfDual[0].unipotentLabel === '2(11)' &&
            col.domain.selfDual[1].rank === 3 && col.domain.selfDual[1].unipotentLabel === '42(11,11)') add(r, c);
    }
    assert.equal(selected.size, 2);
  }
  const pairs = [];
  for (const [r, c] of selected.values()) {
    const selection = { characterId: rows[r].id, classId: columns[c].id };
    const full = picker.expression(selection, { limit: 100000 });
    // The fixed-residue selector omits the native core sign from its term page.
    // Recover that inspectable invariant from the exact declared scalar offset.
    const offset = polynomial(rows[r].domain.offset);
    let scalar = new a.Rational(0n);
    for (const c of offset.toReversed())
      scalar = scalar.mul(residue).add(new a.Rational(...c.split('/').map(BigInt)));
    assert.equal(scalar.denominator, 1n);
    const coreSign = scalar.numerator % 2n === 0n ? 1 : -1;
    const decoded = terms(full.value, residue, coreSign); assert.equal(decoded.nextOffset, null);
    const pages = [...new Set([0, 1, decoded.items.length, decoded.items.length + 2])].map(offset => ({
      offset, limit: 1, ...terms(picker.expression(selection, { offset, limit: 1 }).value, residue, coreSign)
    }));
    const points = [];
    for (const q of qs) {
      // Keep exact cyclotomic fixtures small; symbolic coefficients cover every selected pair.
      if (q > 9 && [...rows[r].domain.slots, ...columns[c].domain.slots].some(s => s.degree > 1)) continue;
      if (BigInt(picker.multiplicity(rows[r].id, String(q))) === 0n ||
        BigInt(picker.multiplicity(columns[c].id, String(q))) === 0n) continue;
      const point = marked(a, columns[c], rows[r], q, { fixedMultiplier: true });
      if (!point) continue;
      const value = picker.specialize(selection, point);
      let transported;
      if (columns[c].domain.selfDualFixed) {
        transported = Object.fromEntries(Object.entries(point.eigenvalues)
          .map(([name, x]) => [name, String(new a.Rational(...x.split('/').map(BigInt)).add(new a.Rational(1n, 2n)))]));
        assert.deepEqual(picker.specialize(selection, { ...point, eigenvalues: transported }), value);
      }
      points.push({ ...point, transported, value });
    }
    pairs.push({ row: r, column: c, ...selection, degree: polynomial(full.degree),
      coreSign: decoded.coreSign, terms: decoded.items, pages, points });
  }
  const rs = rank < 4 ? rows.map((_, i) => i) : [...new Set(pairs.map(p => p.row))];
  const cs = rank < 4 ? columns.map((_, i) => i) : [...new Set(pairs.map(p => p.column))];
  catalogs.push({ rank, residue, complete: rank < 4, rowCount: rows.length, classCount: columns.length,
    rows: rs.map(i => entry(rows[i], i, true)), columns: cs.map(i => entry(columns[i], i)), pairs,
    totals: rank < 4 ? qs.map(q => [String(q),
      String(rows.reduce((s, r) => s + BigInt(picker.multiplicity(r.id, String(q))), 0n)),
      String(columns.reduce((s, c) => s + BigInt(picker.multiplicity(c.id, String(q))), 0n))]) : [] });
  console.log('PSp', rank, residue, rows.length, columns.length, pairs.length, 'pairs');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/psp-selection.json', import.meta.url),
  JSON.stringify([{ revision, catalogs }]).replaceAll('{"rank":', '\n{"rank":')
    .replaceAll('{"index":', '\n{"index":').replaceAll('{"row":', '\n{"row":') + '\n');
