// Exact marked fixtures for the central images of SO and O (MIT, PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { marked, polynomial } from './pgsp-data.mjs';
import { terms } from './so-even-data.mjs';

function intern(table) {
  const keys = new Map();
  return value => {
    const key = JSON.stringify(value);
    if (!keys.has(key)) keys.set(key, table.push(value) - 1);
    return keys.get(key);
  };
}
function all(page) {
  assert.equal(page.nextOffset, null);
  return page.items;
}
function rowKey(d) {
  return JSON.stringify([d.slots.map(({quadratic, ...s}) => s), d.positive, d.negative,
    d.orientation, d.spinorTwist, d.constituent, d.extension]);
}
function columnKey(d, negative = false) {
  const roots = [d.plusOne, d.minusOne];
  return JSON.stringify([d.component, d.slots, negative ? roots.reverse() : roots, d.orientation]);
}
function index(entries, key) {
  const result = new Map(entries.map((e, i) => [key(e.domain), i]));
  assert.equal(result.size, entries.length);
  return result;
}
export async function generateImage(revision, groupName, file, select) {
  const cwd = resolve(process.argv[2]);
  assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
  const api = await import(pathToFileURL(resolve(process.argv[3] ?? cwd + '/dist/index.js')));
  const catalogs = [], data = [], atoms = [];
  const metadata = intern(data), atom = intern(atoms);
  function number(z) {
    return new api.CyclotomicNumber(z.order, z.coefficients.map(x => new api.Rational(...x.split('/').map(BigInt))));
  }
  function negate(turns) {
    return Object.fromEntries(Object.entries(turns).map(([name, x]) => {
      const t = new api.Rational(...x.split('/').map(BigInt));
      return [name, String(t.add(new api.Rational(1n, 2n)))];
    }));
  }

  for (const rank of [2, 3, 4]) for (const witt of [1, -1]) for (const residue of [1, 3]) {
    const group = {kind: 'orthogonal', group: 'P' + groupName + '-image', dimension: 2 * rank,
      form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: residue};
    const image = api.ordinaryCharacterSelector(group);
    const cover = api.ordinaryCharacterSelector({...group, group: groupName});
    const window = {limit: 20000};
    const rows = all(image.characters(window)), columns = all(image.classes(window));
    const vectorRows = all(cover.characters(window)), vectorColumns = all(cover.classes(window));
    const rowIndex = index(vectorRows, rowKey), columnIndex = index(vectorColumns, columnKey);
    const prefix = rows[0].id.split('/character/')[0];
    const fields = residue === 1 ? [5, 9] : [3, 7];
    const sizes = [...fields, 3n ** (residue === 1 ? 100n : 101n)].map(String);
    function record(e, lift, extra) {
      assert.notEqual(lift, undefined);
      assert.ok(e.id.startsWith(prefix + '/'));
      return {suffix: e.id.slice(prefix.length), label: e.label, lift, data: metadata({
        multiplicity: polynomial(e.multiplicity), counts: sizes.map(q => image.multiplicity(e.id, q)),
        capacities: e.capacities.map(c => ({...c, available: polynomial(c.available)})), ...extra})};
    }
    const characters = rows.map(r => {
      const d = r.domain;
      assert.equal(d.multiplier, undefined);
      return record(r, rowIndex.get(rowKey(d)), {degree: polynomial(r.degree), signs: d.slots.map(s => s.quadratic),
        weights: d.weights, offset: polynomial(d.offset),
        inputs: r.inputs.map(i => ({name: i.name, modulus: polynomial(i.modulus)}))});
    });
    const classes = columns.map(c => {
      const d = c.domain;
      const lift = columnIndex.get(columnKey(d)), opposite = columnIndex.get(columnKey(d, true));
      assert.notEqual(opposite, undefined);
      assert.deepEqual(d.representatives, vectorColumns[lift].domain.representatives);
      return {...record(c, lift, {centralizer: polynomial(c.centralizerOrder)}),
        ...(groupName === 'O' && {component: d.component, alpha: d.plusOne?.discriminantSign,
          beta: d.minusOne?.discriminantSign}),
        opposite, fixed: lift === opposite, order: d.scalarOrder, fullOrder: d.fullScalarOrder, fused: !!d.fused,
        orientation: d.orientation, representatives: d.representatives, inputs: c.inputs.map(i => i.name)};
    });

    const chosen = new Set(), pairs = [];
    function add(i, j) {
      if (i < 0 || j < 0 || chosen.has(i + '/' + j)) return;
      chosen.add(i + '/' + j);
      const row = rows[i], column = columns[j], d = column.domain;
      const key = {characterId: row.id, classId: column.id};
      const full = terms(image.expression(key, {limit: 100000}).value);
      assert.equal(full.nextOffset, null);
      const pages = [0, 1, full.items.length + 1].map(offset => {
        const page = terms(image.expression(key, {offset, limit: 1}).value);
        return {offset, nextOffset: page.nextOffset, items: page.items.map(atom)};
      });
      const points = [];
      const chart = {domain: {...d, multiplierSquareClass: 'square', selfDual: [],
        selfDualFixed: classes[j].fixed, scalarOrder: d.fullScalarOrder}};
      for (const q of fields) {
        if ([...row.domain.slots, ...d.slots].some(s => s.degree > 2)) continue;
        // Keep the standard fixture fast. Mixed degree-two norm-one pools
        // can introduce large cyclotomic composita at 7 and 9. Their full
        // symbolic terms and all term windows are checked at every rank.
        if (q >= 7 && column.capacities.length > 1 &&
            d.slots.some(s => s.degree === 2 && s.sign === -1)) continue;
        if ([row, column].some(x => image.multiplicity(x.id, String(q)) === '0')) continue;
        const point = marked(api, chart, row, q, {fixedMultiplier: true});
        if (!point) continue;
        if (q > 5 && point.character.length) {
          const s = row.domain.slots[0];
          point.character[0] = String(BigInt(point.character[0]) - (BigInt(q) ** BigInt(s.degree) - BigInt(s.sign)));
        }
        const value = image.specialize(key, point);
        const negative = {characterId: vectorRows[characters[i].lift].id, classId: vectorColumns[classes[j].opposite].id};
        // Equivalent lifts may use different cyclotomic conductors.
        const other = cover.specialize(negative, {...point, eigenvalues: negate(point.eigenvalues)});
        assert.equal(other.radicand, value.radicand);
        assert.ok(number(value.a).equals(number(other.a)) && number(value.b).equals(number(other.b)));
        assert.equal(value.radicand, '1');
        assert.deepEqual(value.b.coefficients, ['0']);
        points.push({...point, value: value.a});
      }
      pairs.push({row: i, column: j, terms: full.items.map(atom), pages, points});
    }

    select({rank, rows, columns, add, viable: (i, j) => fields.some((_, k) =>
      data[characters[i].data].counts[k] !== '0' && data[classes[j].data].counts[k] !== '0')});
    catalogs.push({rank, witt, residue, prefix, sizes, characters, classes, pairs});
    console.log(rank, witt, residue, characters.length, classes.length, pairs.length,
      pairs.reduce((n, p) => n + p.points.length, 0));
  }
  writeFileSync(file,
    JSON.stringify([{revision, catalogs, data, atoms}])
      .replaceAll('{"suffix":', '\n{"suffix":').replaceAll('{"row":', '\n{"row":')
      .replaceAll('{"multiplicity":', '\n{"multiplicity":').replaceAll('{"coefficient":', '\n{"coefficient":') + '\n');
}
