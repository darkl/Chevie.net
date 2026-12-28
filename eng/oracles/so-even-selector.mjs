// Proper even-SO family IDs, compressed marks and exact term pages (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { power } from './sp-character-data.mjs';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(),
  'f0307aafd07d9ff70b222ccb907dde8567c356fb');
const a = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
function polynomial(p) {
  const result = [];
  for (const t of p.terms) {
    assert.equal(t.twicePower % 2, 0); assert.equal(t.coefficient.order, 1);
    while (result.length < t.twicePower / 2) result.push('0');
    result.push(t.coefficient.coefficients[0]);
  }
  return result;
}
function formalPower(node) {
  if (node.kind === 'frobenius' && node.value.kind === 'norm')
    return { ...power(node.value), frobenius: node.power };
  if (node.kind === 'power' && node.value.kind === 'frobenius' && node.value.value.kind === 'norm')
    return { ...formalPower(node.value), exponent: node.exponent };
  return power(node);
}
function terms(value) {
  assert.equal(value.kind, 'generic');
  return { nextOffset: value.terms.nextOffset, items: value.terms.items.map(t => ({
    coefficient: polynomial(t.coefficient),
    arguments: t.phase.arguments.map(x => (x.kind === 'product' ? x.factors : [x]).map(formalPower)),
    powers: t.phase.powers.map(p => ({ orbit: p.argument.name, exponent: polynomial(p.exponent) })),
  })) };
}
function marks(slots, q) {
  const chosen = [], used = new Set();
  for (const s of slots) {
    const m = BigInt(q) ** BigInt(s.degree) - BigInt(s.sign);
    let found = false;
    for (let k = 1n; k < m; k++) {
      let v = k;
      const points = new Set();
      for (let j = 0; j < s.degree; j++) {
        points.add(String(new a.Rational(v, m)));
        points.add(String(new a.Rational((m - v) % m, m)));
        v = v * BigInt(q) % m;
      }
      if (points.size !== 2 * s.degree || [...points].some(p => used.has(p))) continue;
      chosen.push(k);
      for (const p of points) used.add(p);
      found = true; break;
    }
    if (!found) return;
  }
  return chosen;
}
function entry(f, index, qs) {
  return { index, id: f.id, label: f.label, domain: f.domain, symbols: f.marks[0],
    multiplicity: polynomial(f.multiplicity), ...(f.degree && { degree: polynomial(f.degree) }),
    ...(f.centralizerOrder && { centralizer: polynomial(f.centralizerOrder) }),
    capacities: f.capacities.map(c => ({ ...c, available: polynomial(c.available) })),
    inputs: f.inputs.map(i => ({ name: i.name, ...(i.kind === 'residue' && { modulus: polynomial(i.modulus) }) })),
    counts: qs.map(q => ({ fieldSize: String(q), count: selector.multiplicity(f.id, String(q)) })) };
}
let selector;
const catalogs = [];
for (const rank of [2, 3, 4, 5]) for (const witt of [1, -1]) for (const residue of [1, 3]) {
  const form = witt === 1 ? 'split' : 'nonsplit';
  selector = a.ordinaryCharacterSelector({ kind: 'orthogonal', group: 'SO', dimension: 2 * rank,
    form, characteristic: 0, qMod4: residue });
  const rows = selector.characters({ limit: 20000 }).items;
  const columns = selector.classes({ limit: 20000 }).items;
  const qs = residue === 1 ? [5, 9] : [3, 7];
  const chosen = new Map();
  const add = (r, c) => chosen.set(r + '/' + c, [r, c]);
  if (rank < 5) {
    // Diagonal free shapes, marked fixed embeddings, and component constituents.
    for (let i = 0; i < Math.min(rows.length, 16); i++) {
      const r = Math.floor(i * (rows.length - 1) / 15);
      const c = Math.floor(i * (columns.length - 1) / 15);
      add(r, c);
    }
    for (const [r, row] of rows.entries()) {
      if (row.domain.positive?.rank === 1 && row.domain.negative?.rank === 1 && row.domain.slots.length === rank - 2)
        for (const [c, column] of columns.entries()) if (column.domain.plusOne?.rank === 2 && !column.domain.minusOne && column.domain.slots.length === rank - 2) add(r, c);
      if (rank === 2 && row.domain.positive?.degenerate && !row.domain.negative)
        for (const [c, column] of columns.entries()) if (column.domain.plusOne?.partition.every(n => n % 2 === 0)) add(r, c);
    }
  } else {
    // A nonuniform SO8 row with a line Levi in SO10. The four rational
    // regular fixed-block choices isolate the nonprincipal correction.
    for (const [r, row] of rows.entries()) {
      const d = row.domain;
      const singles = row.marks[0].positive.flat();
      if (d.positive?.rank !== 4 || d.negative || d.slots.length !== 1 || d.slots[0].degree !== 1 || d.slots[0].sign !== 1 || singles.length !== 4 || new Set(singles).size !== 4) continue;
      for (const [c, column] of columns.entries()) {
        const p = column.domain;
        if (p.plusOne?.rank === 2 && p.plusOne.form === 'split' && p.minusOne?.rank === 2 && p.minusOne.form === form &&
          ['2,2(11)', '2,2(2)'].includes(p.plusOne.label) && ['2,2(11)', '2,2(2)'].includes(p.minusOne.label) &&
          p.slots.length === 1 && p.slots[0].degree === 1 && p.slots[0].sign === 1) add(r, c);
      }
    }
  }
  const pairs = [];
  for (const [r, c] of chosen.values()) {
    const selection = { characterId: rows[r].id, classId: columns[c].id };
    const full = selector.expression(selection, { limit: 10000 });
    const allTerms = terms(full.value);
    assert.equal(allTerms.nextOffset, null);
    const pages = [0, 1, Math.max(0, allTerms.items.length - 1), allTerms.items.length, allTerms.items.length + 2]
      .map(offset => ({ offset, limit: 1, ...terms(selector.expression(selection, { offset, limit: 1 }).value) }));
    const points = [];
    for (const q of qs) {
      const character = marks(rows[r].domain.slots, q), classMarks = marks(columns[c].domain.slots, q);
      if (!character || !classMarks) continue;
      const eigenvalues = Object.fromEntries(columns[c].domain.slots.map((s, i) => ['x' + (i + 1), String(new a.Rational(classMarks[i], BigInt(q) ** BigInt(s.degree) - BigInt(s.sign)))]));
      const point = { fieldSize: String(q), character: character.map(String), eigenvalues };
      const value = selector.specialize(selection, point);
      assert.deepEqual(value.b, { order: 1, coefficients: ['0'] });
      assert.equal(value.radicand, '1');
      points.push({ ...point, value: value.a });
    }
    pairs.push({ row: r, column: c, ...selection, degree: polynomial(full.degree), terms: allTerms.items, pages, points });
  }
  const rowIndices = rank < 5 ? rows.map((_, i) => i) : [...new Set(pairs.map(p => p.row))];
  const columnIndices = rank < 5 ? columns.map((_, i) => i) : [...new Set(pairs.map(p => p.column))];
  catalogs.push({ rank, witt, residue, rowCount: rows.length, classCount: columns.length,
    rows: rowIndices.map(i => entry(rows[i], i, qs)), columns: columnIndices.map(i => entry(columns[i], i, qs)), pairs });
  console.log('SO', 2 * rank, witt, residue, rows.length, columns.length, pairs.length, 'pairs');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-selector.json', import.meta.url),
  '[\n' + catalogs.map(c => JSON.stringify(c).replaceAll('{"index":', '\n{"index":').replaceAll('{"row":', '\n{"row":')).join(',\n') + '\n]\n');
