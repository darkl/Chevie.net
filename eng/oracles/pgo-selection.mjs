// Exact ordinary PGO and PSO family pages and scalar descent from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/pgo-selection.mjs /path/to/pinned/TsChevie [optional-api-bundle] [--proper]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {marked, polynomial, terms} from './pgsp-data.mjs';

const proper = process.argv.includes('--proper');
const [checkout, bundle] = process.argv.slice(2).filter(a => a !== '--proper');
const root = resolve(checkout);
const revision = proper ? '757b97acffbc8475539b0c9904ef0e317461a08c' : '0aff9a341c1a38decd51762a39ba7b89f8077a5a';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], {cwd: root, encoding: 'utf8'}).trim(), revision);
const a = await import(pathToFileURL(resolve(bundle ?? root + '/dist/index.js')));
const rational = x => new a.Rational(...String(x).split('/').map(BigInt));
const coefficients = p => Array.from({length: p.numerator.degree + 1},
  (_, i) => String(rational(p.numerator.coefficient(i)).div(p.denominator)));
const capacities = entry => entry.capacities.map(c => ({...c, available: polynomial(c.available)}));
const catalogs = [];

// Polynomial metadata repeats across Clifford extensions. Store each distinct
// payload once, retaining the exact order and repetitions of all references.
function pool() {
  const data = [], keys = new Map();
  function index(value) {
    const key = JSON.stringify(value);
    if (!keys.has(key)) { keys.set(key, data.length); data.push(value); }
    return keys.get(key);
  }
  return {data, index};
}
const rowData = pool(), termData = pool();

// Identify a similitude lift structurally, without parsing the two selectors' labels.
function signature({domain: d}) {
  return JSON.stringify([d.slots.map(({quadratic, ...slot}) => slot), d.positive, d.negative,
    d.spinorTwist, d.orientation, d.constituent, d.connectedExtension, d.graphAction, d.extension]);
}

function selectAll(page) {
  assert.equal(page.nextOffset, null);
  return page.items;
}

function transport(point, square) {
  const scalar = new a.Rational(1n, BigInt(point.fieldSize) - 1n);
  const values = {...point.eigenvalues};
  for (const [name, x] of Object.entries(values)) {
    if (!square || !name.startsWith('x'))
      values[name] = String(rational(x).add(name === 'mu' ? scalar.mul(2) : scalar));
  }
  return values;
}

// Retain all determinant starts, including coupled, negative unitary starts.
// Each transported point must have exactly the same cyclotomic value.
function values(selector, row, column, info, fields) {
  const key = {characterId: row.id, classId: column.id};
  const expression = selector.expression(key, {limit: 100000});
  const full = terms(expression.value);
  assert.equal(full.nextOffset, null);
  const pages = [0, 1, full.items.length + 1].map(offset =>
    ({offset, ...terms(selector.expression(key, {offset, limit: 1}).value)}));
  const d = column.domain;
  // The supplied torus marks are validated in the full similitude chart.
  const chart = {domain: {...d, selfDual: [], selfDualFixed: info.selfDualFixed, scalarOrder: d.fullScalarOrder}};
  const points = [];
  if ([...d.slots, ...row.domain.slots].every(s => s.degree <= 2)) {
    for (const q of fields) {
      // Exercise q=27 on the single-trace and fixed-space charts. For longer
      // trace profiles use the smaller fields to bound cyclotomic test cost.
      if (q === 27 && d.slots.reduce((n, s) => n + s.degree, 0) > 1) continue;
      if ([row, column].some(x => selector.multiplicity(x.id, String(q)) === '0')) continue;
      const point = marked(a, chart, row, q);
      if (!point) continue;
      point.eigenvalues.c = String(rational(point.eigenvalues.mu).div(2));
      const shift = row.domain.slots.findIndex(s => s.sign === -1);
      if (shift >= 0 && q >= 7) {
        const period = BigInt(q) ** BigInt(row.domain.slots[shift].degree) + 1n;
        point.character[shift] = String(BigInt(point.character[shift]) - period);
      }
      const transported = transport(point, d.multiplierSquareClass === 'square');
      const value = selector.specialize(key, point);
      assert.deepEqual(selector.specialize(key, {...point, eigenvalues: transported}), value);
      assert.equal(value.radicand, '1');
      assert.deepEqual(value.b.coefficients, ['0']);
      points.push({...point, transported, value: value.a});
    }
  }
  return {terms: full.items.map(termData.index), points,
    pages: pages.map(p => ({...p, items: p.items.map(termData.index)}))};
}

for (const rank of [2, 3, 4]) for (const witt of [1, -1]) for (const residue of [1, 3]) {
  const group = {kind: 'orthogonal', group: proper ? 'PSO' : 'PGO', dimension: 2 * rank,
    form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: residue};
  const selector = a.ordinaryCharacterSelector(group);
  const go = a.ordinaryCharacterSelector({...group, group: proper ? 'GSO' : 'GO'});
  const window = {limit: 20000};
  const rows = selectAll(selector.characters(window)), columns = selectAll(selector.classes(window));
  const lifts = new Map(selectAll(go.characters(window)).map((r, i) => [signature(r), i]));
  const classes = selectAll(go.classes(window));
  const source = a.pgoClassTypes(a.rootdatum(witt === 1 ? 'pso' : 'pso-', 2 * rank));
  const profiles = [...source.classTypes].filter(c => (!proper || c.determinantSign === 1) &&
    !c.classMultiplicity.branches.find(b => b.residue === residue).polynomial.isZero);
  // A separate odd orientation reuses the same full projective class.
  let next = 0;
  const infos = columns.map(c => profiles[c.domain.orientation === 'odd' ? next - 1 : next++]);
  assert.equal(next, profiles.length);
  if (!proper) assert.equal(columns.length, classes.length);
  const prefix = rows[0].id.split('/character/')[0];
  const fields = residue === 1 ? [5, 9] : [3, 7, 27];
  const sizes = [...fields, 3n ** (residue === 1 ? 100n : 101n)].map(String);
  function base(entry) {
    assert.ok(entry.id.startsWith(prefix + '/'));
    return {suffix: entry.id.slice(prefix.length), label: entry.label,
      multiplicity: polynomial(entry.multiplicity), capacities: capacities(entry),
      counts: sizes.map(q => selector.multiplicity(entry.id, q))};
  }
  const characters = rows.map(r => {
    const lift = lifts.get(signature(r)), d = r.domain;
    assert.notEqual(lift, undefined);
    assert.equal(d.multiplier.solution, 0);
    assert.deepEqual(d.weights, d.multiplier.weights);
    const {suffix, label, ...rest} = base(r);
    const data = rowData.index({...rest, degree: polynomial(r.degree), offset: polynomial(d.offset),
      constant: polynomial(d.multiplier.constant), weights: d.weights, signs: d.slots.map(s => s.quadratic),
      inputs: r.inputs.map(i => ({name: i.name, modulus: polynomial(i.modulus)}))});
    return {suffix, label, lift, data};
  });
  let lift = 0;
  const families = columns.map((c, i) => {
    const d = c.domain, info = infos[i];
    const j = lift++;
    assert.equal(c.label, classes[j].label);
    assert.deepEqual(d.slots, info.profile.primary);
    assert.equal(d.fullScalarOrder, info.profile.scalarOrder);
    if (!proper) assert.deepEqual(d, classes[j].domain);
    if (proper && d.fused) {
      assert.equal(classes[lift].domain.orientation, 'odd');
      assert.equal(classes[lift++].label, c.label.replace(' even scalar', ' odd scalar'));
    }
    const separate = proper && d.orientation !== 'unique' && !d.fused;
    const size = coefficients(info.classSize).map(x => String(rational(x).div(separate ? 2 : 1)));
    const fiber = coefficients(info.scalarFiber).map(x => String(rational(x).mul(d.fullScalarOrder / d.scalarOrder)));
    return {...base(c), name: info.name, representatives: d.representatives,
      branch: d.multiplierSquareClass, component: d.component, order: d.scalarOrder, fixed: info.selfDualFixed,
      inputs: c.inputs.map(x => ({name: x.name, degree: x.element.field.degree})),
      centralizer: polynomial(c.centralizerOrder), size, fiber,
      ...(proper && {lift: j, orientation: d.orientation, fused: !!d.fused, fullOrder: d.fullScalarOrder})};
  });
  assert.equal(lift, classes.length);
  const pairs = [];
  // Select all rank-two rows, then stratify by chart, extension and orbit signs.
  const seen = new Set();
  for (const [i, r] of rows.entries()) {
    const u = r.domain;
    const key = [proper && u.orientation, u.graphAction, u.extension, u.connectedExtension, u.spinorTwist,
      u.slots[0]?.sign, u.slots[0]?.quadratic].join('/');
    if (rank > 2 && seen.has(key) && !(u.positive?.rank === 4 && !u.positive.degenerate)) continue;
    seen.add(key);
    const compatible = columns.map((c, j) => ({c, j})).filter(({c, j}) =>
      fields.some((_, k) => rowData.data[characters[i].data].counts[k] !== '0' && families[j].counts[k] !== '0') &&
      c.domain.slots.every(s => s.degree <= 2) && (u.extension !== 'induced' || c.domain.component === 1));
    const j = compatible.length ? compatible[(7 * i + 3) % compatible.length].j : i % columns.length;
    const indices = new Set([j]);
    if (rank === 2) {
      const same = columns.findIndex(c => c.domain.slots.length === u.slots.length &&
        u.slots.every((s, k) => s.sign === c.domain.slots[k].sign && s.degree === c.domain.slots[k].degree) &&
        c.domain.multiplierSquareClass === 'square' && c.domain.component === 1);
      if (same >= 0) indices.add(same);
      if (u.extension === 'induced') indices.add(columns.findLastIndex(c => c.domain.component === -1));
    }
    if (proper && indices.size === 1 && pairs.length < 4) {
      for (const branch of ['square', 'nonsquare']) {
        const fused = columns.findIndex(c => c.domain.fused && c.domain.multiplierSquareClass === branch);
        if (fused >= 0) indices.add(fused);
      }
    }
    for (const column of indices)
      pairs.push({row: i, column, ...values(selector, r, columns[column], infos[column], fields)});
  }
  console.log(rank, witt, residue, characters.length, families.length, pairs.length,
    pairs.reduce((n, p) => n + p.points.length, 0));
  catalogs.push({rank, witt, residue, prefix, sizes, characters, families, pairs});
}
writeFileSync(new URL(`../../tests/Chevie.Tests/Fixtures/${proper ? 'pso' : 'pgo'}-selection.json`, import.meta.url),
  JSON.stringify([{revision, catalogs, rows: rowData.data, terms: termData.data}])
    .replaceAll('{"suffix":', '\n{"suffix":').replaceAll('{"row":', '\n{"row":')
    .replaceAll('{"multiplicity":', '\n{"multiplicity":').replaceAll('{"coefficient":', '\n{"coefficient":') + '\n');
