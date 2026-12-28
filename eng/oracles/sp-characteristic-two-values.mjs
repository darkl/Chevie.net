// Exact characteristic-two Sp ordinary values from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/sp-characteristic-two-values.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';
import { power } from './sp-character-data.mjs';
const root = resolve(process.argv[2]);
const revision = '3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const R = (n, d = 1) => new a.Rational(BigInt(n), BigInt(d));
const mod = x => R((x.numerator % x.denominator + x.denominator) % x.denominator, x.denominator);
function marked(row, column, q) {
  const choose = (slots, names) => {
    const values = [], used = new Set();
    for (const [i, s] of slots.entries()) {
      const m = BigInt(q) ** BigInt(s.degree) - BigInt(s.sign);
      let found;
      for (let k = 1n; k < m; k++) {
        const orbit = [];
        for (let j = 0; j < s.degree; j++) {
          const x = mod(R(k * BigInt(q) ** BigInt(j), m));
          orbit.push(String(x), String(mod(x.neg())));
        }
        if (new Set(orbit).size !== 2 * s.degree || orbit.some(x => used.has(x))) continue;
        for (const x of orbit) used.add(x);
        found = names ? String(mod(R(k, m))) : String(k); break;
      }
      if (found === undefined) return;
      values.push(found);
    }
    return values;
  };
  const character = choose(row.domain.slots, false), turns = choose(column.domain.slots, true);
  if (!character || !turns) return;
  return { fieldSize: String(q), character, eigenvalues: Object.fromEntries(turns.map((x, i) => ['x' + (i + 1), x])) };
}
function terms(value) {
  assert.equal(value.kind, 'generic');
  return { nextOffset: value.terms.nextOffset, items: value.terms.items.map(t => {
    assert.deepEqual(t.phase.powers, []);
    return { coefficient: polynomial(t.coefficient),
      arguments: t.phase.arguments.map(x => (x.kind === 'product' ? x.factors : [x]).map(power)) };
  }) };
}
const catalogs = [];
for (const rank of [1, 2, 3, 4, 6]) {
  const picker = a.ordinaryCharacterSelector({ kind: 'sp', rank, characteristic: 2 });
  const rows = picker.characters({ limit: 100000 }).items, cols = picker.classes({ limit: 100000 }).items;
  const pairs = new Map(), add = (r, c) => { assert.ok(r >= 0 && c >= 0); pairs.set(r + '/' + c, [r, c]); };
  const fixed = col => col.marks.find(m => m.kind === 'block');
  if (rank < 3) for (let r = 0; r < rows.length; r++) for (let c = 0; c < cols.length; c++) add(r, c);
  else if (rank < 5) {
    for (let i = 0; i < 24; i++) add(Math.floor(i * (rows.length - 1) / 23), Math.floor(i * (cols.length - 1) / 23));
    for (const [r, row] of rows.entries()) if (row.marks[0].positive[0].join() === '0,1,2' &&
      !row.marks[0].positive[1].length)
      for (const [c, col] of cols.entries()) if (fixed(col)?.rank === 2 &&
        ['(22)', '4(11)', '4(2)'].includes(fixed(col).label) && col.domain.slots.length) add(r, c);
    if (rank === 4) {
      const r = rows.findIndex(row => row.marks[0].positive[0].join() === '0,1,2' &&
        !row.marks[0].positive[1].length && row.domain.slots.length === 1 &&
        row.domain.slots[0].degree === 1 && row.domain.slots[0].sign === 1 &&
        row.domain.slots[0].partition.join() === '2');
      const c = cols.findIndex(col => fixed(col)?.rank === 2 && fixed(col).label === '4(11)' &&
        col.domain.slots.length === 1 && col.domain.slots[0].degree === 2 && col.domain.slots[0].sign === 1);
      add(r, c);
    }
  } else {
    const r = rows.findIndex(row => row.marks[0].positive[0].join() === '0,1,2,3,4' &&
      !row.marks[0].positive[1].length && !row.domain.slots.length);
    const c = cols.findIndex(col => fixed(col)?.rank === 6 && fixed(col).label === '84(11,11)');
    add(r, c);
  }
  const output = [];
  for (const [r, c] of pairs.values()) {
    const selection = { characterId: rows[r].id, classId: cols[c].id };
    const full = picker.expression(selection, { limit: 100000 });
    const decoded = terms(full.value); assert.equal(decoded.nextOffset, null);
    const pages = [...new Set([0, 1, decoded.items.length, decoded.items.length + 2])].map(offset => ({
      offset, limit: 1, ...terms(picker.expression(selection, { offset, limit: 1 }).value) }));
    const points = [];
    for (const q of rank === 6 ? [2] : [2, 4, 8]) {
      // Keep oracle cyclotomic costs finite; every selected pair retains its exact symbolic coefficients.
      if (q > 4 && [...rows[r].domain.slots, ...cols[c].domain.slots].some(s => s.degree > 2)) continue;
      if ([rows[r], cols[c]].some(f => picker.multiplicity(f.id, String(q)) === '0')) continue;
      const point = marked(rows[r], cols[c], q); if (!point) continue;
      // Phase denominators bound the required cyclotomic field, independently of q.
      let conductor = 1n;
      const gcd = (x, y) => y === 0n ? x : gcd(y, x % y);
      for (const x of Object.values(point.eigenvalues)) {
        const d = new a.Rational(...x.split('/').map(BigInt)).denominator;
        conductor = conductor / gcd(conductor, d) * d;
      }
      if (conductor > 128n) continue;
      const value = picker.specialize(selection, point);
      assert.equal(value.radicand, '1'); assert.deepEqual(value.b.coefficients, ['0']);
      points.push({ ...point, value: value.a });
    }
    output.push({ row: r, column: c, ...selection, degree: polynomial(full.degree), terms: decoded.items, pages, points });
  }
  catalogs.push({ rank, pairs: output });
  console.log('Sp even values', rank, output.length, 'pairs');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-characteristic-two-values.json', import.meta.url),
  JSON.stringify([{ revision, catalogs }]).replaceAll('{"row":', '\n{"row":') + '\n');
