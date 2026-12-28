// Exact supplied-class ordinary GSp values from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/gsp-values.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = '99d9c70a6a9c1b2b37bf02191a5955286cb2b61e';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const { gspCharacterRows, symplecticValueForm } = process.argv[3] ? a :
  { ...await import(pathToFileURL(resolve(root, 'dist/unipotent/class-functions/selection/symplectic/Characters.js'))),
    ...await import(pathToFileURL(resolve(root, 'dist/unipotent/class-functions/irreducible/SymplecticValueForms.js'))) };
const rawRows = gspCharacterRows ?? (await import(pathToFileURL(resolve(root,
  'dist/unipotent/class-functions/selection/symplectic/Characters.js')))).rows;
const rat = x => new a.Rational(...String(x).split('/').map(BigInt));
const mod = x => new a.Rational(((x.numerator % x.denominator) + x.denominator) % x.denominator, x.denominator);
const coefficients = p => {
  const j = p.toJSON();
  assert.ok(j.valuation >= 0);
  return [...Array(j.valuation).fill('0'), ...j.coefficients];
};
const selected = new Map(), selectorIds = new WeakMap();
let nextSelector = 0;
function rowAt(rank, residue, select) {
  if (typeof select === 'function' && !selectorIds.has(select)) selectorIds.set(select, nextSelector++);
  const key = rank + ':' + residue + ':' + typeof select + ':' +
    (typeof select === 'function' ? selectorIds.get(select) : select);
  if (selected.has(key)) return selected.get(key);
  const group = { kind: 'gsp', rank, characteristic: 0, qMod4: residue };
  const datum = a.rootdatum('csp', 2 * rank), picker = a.ordinaryCharacterSelector(group);
  let index = 0;
  for (const entry of rawRows(group, symplecticValueForm(datum))) {
    if (typeof select === 'number' ? index === select : select(entry)) {
      const row = picker.characters({ offset: index, limit: 1 }).items[0];
      assert.equal(row.label, entry.label);
      const result = { datum, row, native: entry.native, picker };
      selected.set(key, result);
      return result;
    }
    index++;
  }
  throw new Error('Missing selected family');
}
function character(native) {
  const { positive, negative, factors } = native;
  const result = { characteristic: 0, factors, multiplierCharacter: 'omega',
    ...(positive.core && { residual: positive.core }) };
  if (negative?.core) {
    const { rank, characterIndex } = negative.core;
    if (rank === 1) result.factors = [...factors, { degree: 1, sign: negative.witt, partition: [1], character: 'plane' }];
    else result.orthogonal = { rank, sign: negative.witt, characterIndex };
  }
  return result;
}
function freeDigits(slots, q) {
  const used = new Set(), result = [];
  for (const slot of slots) {
    const m = BigInt(q) ** BigInt(slot.degree) - BigInt(slot.sign);
    let found;
    for (let k = 1n; k < m; k++) {
      const set = new Set();
      for (let j = 0; j < slot.degree; j++) {
        const v = mod(new a.Rational(k * BigInt(q) ** BigInt(j), m));
        set.add(String(v)); set.add(String(mod(v.neg())));
      }
      if (set.size === 2 * slot.degree && [...set].every(v => !used.has(v))) { found = k; for (const v of set) used.add(v); break; }
    }
    if (found === undefined) return;
    result.push(found);
  }
  return result;
}
function classPoint(info, branch, q, mu, omega = 0, digits, flip = false) {
  const supplied = {}, values = [];
  if (info.parameter.multiplier.expression.kind === 'eigenvalue')
    supplied[info.parameter.multiplier.expression.name] = String(mod(mu));
  for (const c of info.parameter.cycles) {
    let found;
    for (let k = 1; k <= q * q + 10; k++) {
      const x = c.sign === 1 ? new a.Rational(k, BigInt(q) ** BigInt(c.length) - 1n) :
        mu.add(k).div(BigInt(q) ** BigInt(c.length) + 1n);
      const orbit = new Set();
      for (let j = 0; j < c.length; j++) {
        const v = mod(x.mul(BigInt(q) ** BigInt(j)));
        orbit.add(String(v)); orbit.add(String(mod(mu.sub(v))));
      }
      if (orbit.size === 2 * c.length && [...orbit].every(v => !values.includes(v)) &&
          mod(x.mul(BigInt(q) ** BigInt(c.length))).equals(mod(c.sign === 1 ? x : mu.sub(x)))) {
        found = mod(x); values.push(...orbit); break;
      }
    }
    if (found === undefined) throw new Error('No supplied formal class mark');
    supplied[c.element.expression.name] = String(found);
  }
  if (info.parameter.selfDualBlocks.length && info.parameter.selfDualBlocks[0].element.variables.length) {
    const name = info.parameter.selfDualBlocks[0].element.variables[0].name;
    supplied[name] = String(mod(mu.div(2).add(flip ? new a.Rational(1, 2) : 0)));
  }
  return { q: String(q), eigenvalues: supplied, exponents: [...digits.map(String), String(omega)] };
}
const cases = [];
function sample(name, rank, residue, select, branch, primary, selfDual, points, multiplier = 'mu') {
  const { datum, row, native, picker } = rowAt(rank, residue, select);
  const mu = multiplier === 'one' ? a.symbolicConstant(1) : multiplier === 'minus-one' ?
    a.symbolicConstant(-1) : a.symbolicElement(multiplier, { fieldDegree: 1 });
  const catalog = a.symplecticClassTypes(datum, { multiplierSquareClass: branch, multiplier: mu });
  const info = catalog.classInfo({
    primary: primary.map(([degree, sign, ...partition]) => ({ degree, sign, partition })),
    selfDual: selfDual.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }))
  });
  const expression = a.symplecticCharacterExpression(datum, character(native), info.parameter);
  let terms = expression.terms.filter(t => t.qMod4 === undefined || t.qMod4 === residue).map(t => {
    const args = [...t.theta.argument], powers = [...(t.orthogonalPhase ?? [])];
    if (native.negative?.core?.rank === 1) {
      const [argument] = args.splice(native.factors.length, 1);
      powers.push({ argument, exponent: native.offset });
    }
    return { coefficient: coefficients(t.coefficient), arguments: args,
      powers: powers.map(p => ({ argument: p.argument, exponent: coefficients(p.exponent) })) };
  });
  if (row.domain.twistStabilizer === 2 && branch === 'nonsquare') terms = [];
  const realized = [];
  for (const [q, u, omega = 0, flip = false] of points) {
    const digits = freeDigits(row.domain.slots, q);
    if (!digits) continue;
    const point = classPoint(info, branch, q, rat(u), omega, digits, flip);
    const input = point.exponents.map(BigInt);
    if (native.negative?.core?.rank === 1) input.splice(native.factors.length, 0, native.offset.evaluate(q).toBigInt());
    const result = expression.specialize({ fieldSize: q, character: input,
      eigenvalues: Object.fromEntries(Object.entries(point.eigenvalues).map(([k, v]) => [k, rat(v)])) });
    realized.push({ ...point, degree: String(expression.degree.evaluate(q)), value: result.value.toJSON() });
  }
  if (rank <= 3 && multiplier === 'mu') {
    const page = picker.classes({ limit: 10000 });
    const column = page.items.find(c => c.domain.multiplierSquareClass === branch &&
      JSON.stringify(c.domain.slots) === JSON.stringify(info.profile.primary) &&
      JSON.stringify(c.domain.selfDual) === JSON.stringify(info.profile.selfDual));
    assert.ok(column);
    const message = picker.expression({ characterId: row.id, classId: column.id }, { limit: 100000 });
    assert.equal(message.value.terms.nextOffset, null);
    const dense = polynomial => {
      const result = ['0'];
      for (const term of polynomial.terms) {
        assert.equal(term.twicePower % 2, 0);
        assert.equal(term.coefficient.order, 1);
        assert.equal(term.coefficient.coefficients.length, 1);
        while (result.length <= term.twicePower / 2) result.push('0');
        result[term.twicePower / 2] = term.coefficient.coefficients[0];
      }
      return result;
    };
    const publicTerms = message.value.terms.items.map(t => ({
      coefficient: dense(t.coefficient),
      arguments: t.phase.arguments,
      powers: t.phase.powers.map(p => ({ argument: p.argument, exponent: dense(p.exponent) }))
    }));
    assert.deepEqual(publicTerms, terms);
    for (const p of realized) {
      const actual = picker.specialize({ characterId: row.id, classId: column.id },
        { fieldSize: p.q, eigenvalues: p.eigenvalues, character: p.exponents });
      if (actual.a) {
        assert.equal(actual.radicand, '1');
        assert.deepEqual(actual.b.coefficients, ['0']);
      }
      assert.deepEqual(actual.a ?? actual, p.value);
    }
  }
  cases.push({ name, rank, qMod4: residue, characterId: row.id, characterLabel: row.label,
    branch, multiplier, profile: info.profile, typeName: info.name,
    degree: coefficients(expression.degree), terms, points: realized });
  console.log(name, terms.length, realized.length);
}
for (const r of [0, 1, 2, 3, 4, 5]) {
  sample('GL2-square-split-' + r, 1, 3, r, 'square', [[1, 1, 1]], [], [[7, '1/3', 2]]);
  sample('GL2-nonsquare-norm-' + r, 1, 1, r, 'nonsquare', [[1, -1, 1]], [], [[9, '1/8', 2]]);
  sample('GL2-rooted-regular-' + r, 1, 3, r, 'square', [], [['minus', 1, '2(11)']], [[7, '1/3', 1]]);
}
const positive = e => !e.native.negative && e.native.positive.rows[1].length === 0 &&
  e.native.positive.rows[0].join() === '0,1,2' && e.native.factors.length === 0;
sample('GSp4-nonuniform-split', 2, 3, positive, 'square', [], [['plus', 1, '2(11)'], ['minus', 1, '2(2)']],
  [[3, 0], [7, '1/3'], [27, 0]]);
for (const label of ['11', '2(11)', '2(2)'])
  sample('GSp4-nonuniform-exchanged-' + label, 2, 1, positive, 'nonsquare', [], [['exchanged', 1, label]], [[9, '1/8']]);
const fork = e => e.domain.negative?.rank === 2 && e.domain.negative.degenerate && e.domain.slots.length === 0 && e.native.positive.core === undefined;
sample('GSp4-fork-square-unit', 2, 3, fork, 'square', [],
  [['plus', 1, '2(11)'], ['minus', 1, '2(2)']], [[3, 0]], 'one');
sample('GSp4-fork-square-formal', 2, 3, fork, 'square', [],
  [['plus', 1, '2(11)'], ['minus', 1, '2(2)']], [[7, '1/3', 2], [7, '1/3', 2, true]]);
sample('GSp4-fork-nonsquare', 2, 3, fork, 'nonsquare', [], [['exchanged', 1, '11']], [[3, '1/2', 0], [3, '1/2', 1]]);
sample('GSp4-fork-nonprime', 2, 1, fork, 'nonsquare', [], [['exchanged', 1, '11']], [[9, '1/8', 0], [9, '1/8', 4]]);
const factor = (degree, sign, partition) => e => !e.native.negative && e.native.positive.core === undefined &&
  e.domain.slots.length === 1 && e.domain.slots[0].degree === degree && e.domain.slots[0].sign === sign &&
  e.domain.slots[0].partition.join() === partition.join();
for (const sign of [1, -1]) {
  sample('GSp4-degree-two-' + sign, 2, 3, factor(2, sign, [1]), 'nonsquare', [[2, -1, 1]], [], [[7, '1/6', 1]]);
  sample('GSp4-relative-determinant-' + sign, 2, 3, factor(1, sign, [2]), 'nonsquare', [], [['exchanged', 1, '11']], [[7, '1/6', 1]]);
}
const mixedPositive = e => !e.native.negative && e.native.positive.rows[0].join() === '0,1,2' &&
  e.native.positive.rows[1].length === 0 && e.domain.slots.length === 1 && e.domain.slots[0].sign === -1;
sample('GSp6-mixed-positive', 3, 1, mixedPositive, 'square', [[1, -1, 1]],
  [['plus', 1, '2(11)'], ['minus', 1, '2(2)']], [[9, '1/4', 2], [25, 0, 1]]);
const negative = e => e.native.negative?.rows[0].join() === '0,1,2,3' && !e.native.negative.rows[1].length &&
  e.native.positive.core === undefined && !e.domain.slots.length;
sample('GSp8-nonuniform-negative-square', 4, 3, negative, 'square', [],
  [['plus', 1, '2(11)'], ['minus', 3, '42(11,11)']], [[3, 0], [7, '1/3', 1], [7, '1/3', 1, true]]);
sample('GSp8-nonuniform-negative-nonsquare', 4, 3, negative, 'nonsquare', [], [['exchanged', 2, '22(11)']], [[3, '1/2']]);
const mixedNegative = e => e.native.negative?.rows[0].join() === '0,1,2,3' && !e.native.negative.rows[1].length &&
  e.native.positive.core === undefined && e.domain.slots.length === 1 && e.domain.slots[0].sign === -1;
sample('GSp10-mixed-nonuniform-negative', 5, 1, mixedNegative, 'square', [[1, -1, 1]],
  [['plus', 1, '2(11)'], ['minus', 3, '42(11,11)']], [[9, '1/4', 2], [9, '1/4', 2, true]]);
const heightTwo = e => !e.native.negative && e.native.positive.rows[0].join() === '0,1,2,3,4' &&
  !e.native.positive.rows[1].length && !e.domain.slots.length;
sample('GSp12-exchanged-height-two', 6, 3, heightTwo, 'nonsquare', [],
  [['exchanged', 3, '42(11,11)']], [[3, '1/2']]);
sample('GSp4-unit-multiplier', 2, 3, positive, 'square', [], [['plus', 1, '2(11)'], ['minus', 1, '2(2)']],
  [[3, 0]], 'one');
sample('GL2-reserved-multiplier-name', 1, 3, 1, 'nonsquare', [[1, -1, 1]], [], [[7, '1/6', 1]], 'x1');
sample('GL2-constant-minus-one', 1, 3, 1, 'nonsquare', [[1, -1, 1]], [], [[7, '1/2', 1]], 'minus-one');
sample('GSp4-constant-square-minus-one', 2, 1, positive, 'square', [],
  [['plus', 1, '2(11)'], ['minus', 1, '2(2)']], [[9, '1/2', 1], [9, '1/2', 1, true]], 'minus-one');
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gsp-values.json', import.meta.url),
  '[\n' + cases.map(c => JSON.stringify(c)).join(',\n') + '\n]\n');
console.log('GSp supplied-class cases:', cases.length);
