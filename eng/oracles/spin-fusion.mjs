// Spin centre, marked transports and finite image catalogs (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/spin-fusion.mjs /path/to/built/TsChevie [pinned-source-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';

const revision = '4f394629ff7c0f1f85aa1f3a98191cc1440f3ee7';
const cwd = resolve(process.argv[2]);
const ref = process.argv[3] ? revision : 'HEAD';
assert.equal(execFileSync('git', ['rev-parse', '--verify', ref + '^{commit}'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', name + '.js')));
const base = 'unipotent/class-functions/';
const ir = base + 'irreducible/';
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('algebra/Rational'),
  ...await dist(base + 'symbolic/SymbolicElements'),
  ...await dist(base + 'symbolic/SymbolicElementArithmetic'),
  ...await dist(ir + 'spin-central/SpinClassFusion'),
  ...await dist(ir + 'spin-catalog/classes/SpinClassCatalog'),
  ...await dist(ir + 'spin-catalog/OrbitStarts'),
  ...await dist(base + 'selection/spin/Catalog'),
  ...await dist(base + 'selection/Exact')
};
const coefficients = x => polynomial(api.polynomial(x));
const rational = s => new api.Rational(...s.split('/').map(BigInt));
const save = (file, data) => writeFileSync('tests/Chevie.Tests/Fixtures/' + file + '.json',
  JSON.stringify([{ revision, data }]) + '\n');

function free(name, quadratic, size = 1, degree = 1, sign = 1, negated = false) {
  return { name, quadratic, partition: [size], degree, sign, negated };
}
function primary(b) {
  if ('eigenvalue' in b) return b;
  const { name, negated, ...block } = b;
  const { degree, sign } = b;
  const start = api.symbolicElement(name, sign === 1 ? { fieldDegree: degree }
    : { fieldDegree: 2 * degree, norm: api.symbolicConstant(1), normToDegree: degree });
  return { ...block, element: negated ? api.elementProduct([api.symbolicConstant(-1), start]) : start };
}
function power({ argument, exponent }) {
  let value = argument;
  const negated = value.kind === 'product';
  if (negated) {
    assert.equal(value.factors[0].value, -1);
    value = value.factors[1];
  }
  const frobenius = value.kind === 'frobenius' ? value.power : 0;
  if (frobenius) value = value.value;
  if (value.kind === 'constant') assert.equal(value.value, -1);
  else assert.equal(value.kind, 'eigenvalue');
  return { name: value.name, negated, frobenius, exponent: String(exponent.evaluate(1)) };
}
function image({ kernel, stabilizer, orbits, centralizerOrder, quotient, volumeIndex }) {
  return { kernel, stabilizer, orbits, order: coefficients(centralizerOrder), quotient, volumeIndex };
}
const data = [];
function check(residue, blocks, orientation = 'unique', inputs = [], comparison) {
  const f = api.spinClassFusion({ primary: blocks.map(primary), orientation }, residue, comparison);
  const marks = (f.opposite ? [0, 1] : [0]).flatMap(side =>
    [1, -1].flatMap(spinor => [1, -1].map(lift => ({ side, spinor, lift }))));
  const translations = marks.map(m => f.branches[0].projectiveOmega.kernel.map(k => f.translate(m, k)));
  const branches = f.branches.map(b => ({
    kind: b.kind, residues: b.reversalResidues, classes: b.spinClasses, indices: marks.map(b.classIndex),
    images: [b.spin, b.omega, b.projectiveOmega, ...b.halfSpin].map(image)
  }));
  const points = inputs.map(([q, values]) => {
    const eigenvalues = Object.fromEntries(Object.entries(values).map(([k, v]) => [k, rational(v)]));
    const options = { fieldSize: q, eigenvalues };
    return { q, values, branch: f.branches.indexOf(f.specialize(options)), sign: f.oppositeLift?.specialize(options) };
  });
  data.push({ residue, blocks, orientation, comparison, translations, branches, points,
    opposite: f.opposite?.primary.map(b => b.eigenvalue ?? b.quadratic),
    sign: f.oppositeLift?.sign, powers: f.oppositeLift?.powers.map(power),
    matches: f.matches.map(row => row.map(({ target, power, inverse, reversals }) =>
      ({ target, power, inverse, reversals }))) });
}

// Signed frames, repeated primaries and unitary wraps from spin-class-fusion.test.ts.
const plus = { eigenvalue: 1, partition: [3, 1], signs: [1, 1] };
const minus = { ...plus, eigenvalue: -1 };
const even = { eigenvalue: 1, partition: [2, 2], signs: [] };
for (const r of [1, 3, 5, 7]) check(r, [{ ...plus, partition: [5, 1] }]);
check(3, [{ ...plus, partition: [5], signs: [-1] }]);
check(3, [{ ...plus, partition: [7, 1], signs: [-1, 1] }]);
check(3, [plus, minus]);
check(3, [plus, { ...minus, signs: [-1, -1] }], 'unique', [], { spinor: -1, lift: 1 });
check(5, [plus, minus, free('x', -1, 2)], 'unique',
  [[5, { x: '1/4' }], [13, { x: '1/12' }]], { spinor: -1, lift: -1 });
for (const end of ['even', 'odd']) {
  check(5, [even, { ...even, eigenvalue: -1 }], end);
  check(5, [free('a', -1), free('b', -1)], end, [[13, { a: '1/12', b: '9/12' }]]);
}
const repeated = ['a', 'b', 'c'].map(x => free(x, -1, 2));
check(1, repeated.slice(0, 2), 'even');
check(1, repeated, 'even');
check(7, [...repeated, free('d', 1, 2)], 'even');
check(1, [repeated[0], free('a', -1, 2, 1, 1, true)], 'even', [[9, { a: '1/8' }]]);
check(1, [free('a', -1), free('b', -1), free('c', 1), free('d', 1)], 'even',
  [[9, 10], [7, 10], [7, 6], [3, 10]].map(([b, d]) => [17, { a: '1/16', b: b + '/16', c: '2/16', d: d + '/16' }]));
check(7, [free('a', 1, 3, 1, -1)], 'even', [[7, { a: '1/4' }]]);
check(3, [free('x', -1, 18)], 'odd');
check(1, [free('a', -1, 1, 2, -1), free('b', 1, 1, 2, -1), free('c', -1, 1, 1, -1), free('d', 1, 1, 1, -1)],
  'even', [6, 4].map(d => [9, { a: '1/82', b: '32/82', c: '1/10', d: d + '/10' }]));
check(1, [free('x', 1, 3, 2)], 'even', [[9, { x: '1/20' }], [9, { x: '1/40' }]]);
save('spin-fusion', data);

const catalogs = [];
function catalog(dimension, q, witt, kind, limit, quotient) {
  const qMod8 = q % 8, form = witt === 1 ? 'split' : 'nonsplit';
  const g = { kind, dimension, form, qMod8, ...(quotient !== undefined && { quotient }) };
  const publicPage = api.spin(g).classes({ limit });
  const native = api.spinClassCatalog(dimension, qMod8, form);
  const target = quotient !== undefined ? { quotient } : kind === 'pomega' ? 'projectiveOmega' : kind;
  const stream = native.families(target);
  const families = publicPage.items.map(({ id, label }) => {
    const f = stream.next().value;
    const tuple = api.orbitTuples(f, 1, BigInt(q)).next().value;
    let point;
    if (tuple) {
      const p = f.specialize(q, tuple.residues);
      point = { residues: p.residues.map(String), lift: p.point.lift,
        phases: p.point.primary.filter(b => 'phase' in b).map(b => String(b.phase)) };
    }
    return { id, label, marks: f.marks, orbit: f.orbit, stabilizer: f.quotient.stabilizer, point,
      multiplicity: coefficients(f.multiplicity), centralizer: coefficients(f.centralizerOrder),
      size: coefficients(f.classSize) };
  });
  catalogs.push({ dimension, q, witt, kind, quotient, families, next: publicPage.nextOffset,
    order: coefficients(native.order(target)),
    count: publicPage.nextOffset === null ? coefficients(native.classNumber(target)) : undefined });
}
for (const kind of ['spin', 'omega', 'pomega']) catalog(3, 9, 1, kind, 32);
catalog(4, 3, 1, 'spin', 256);
catalog(4, 5, -1, 'omega', 64);
catalog(6, 3, -1, 'spin', 24);
catalog(6, 5, 1, 'pomega', 24);
catalog(6, 7, -1, 'omega', 12);
for (const i of [0, 1]) {
  catalog(8, 3, 1, 'half-spin-image', 12, i);
  catalog(12, 9, 1, 'half-spin-image', 6, i);
}
save('spin-image-classes', catalogs);
