// Exact proper even-SO ordinary values (MIT, see PROVENANCE.md).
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
const coefficients = p => Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
function native(d) {
  return { factors: d.slots.map((s, i) => ({ ...s, character: 'k' + (i + 1) })),
    ...((d.positive ?? d.negative) && { residual: d.positive ?? d.negative }),
    ...(d.positive && d.negative && { negative: d.negative }),
    ...(d.orientation && { orientation: d.orientation }),
    ...(d.constituent && { constituent: d.constituent }), spinorTwist: d.spinorTwist };
}
function formalPower(node) {
  if (node.kind === 'frobenius' && node.value.kind === 'norm')
    return { ...power(node.value), frobenius: node.power };
  if (node.kind === 'power' && node.value.kind === 'frobenius' && node.value.value.kind === 'norm')
    return { ...formalPower(node.value), exponent: node.exponent };
  return power(node);
}
function terms(f) {
  return f.terms.map(t => ({ coefficient: coefficients(t.coefficient), minusOne: !!t.quadraticMinusOne,
    arguments: t.theta.argument.map(x => (x.kind === 'product' ? x.factors : [x]).map(formalPower)),
    powers: (t.orthogonalPhase ?? []).map(x => {
      assert.equal(x.argument.kind, 'eigenvalue');
      return { orbit: x.argument.name, exponent: coefficients(x.exponent) };
    }) }));
}
function marks(slots, q) {
  const digits = [], used = new Set();
  for (const p of slots) {
    const modulus = BigInt(q) ** BigInt(p.degree) - BigInt(p.sign);
    let found = false;
    for (let k = 1n; k < modulus; k++) {
      let v = k;
      const orbit = new Set();
      for (let j = 0; j < p.degree; j++) {
        orbit.add(String(new a.Rational(v, modulus)));
        orbit.add(String(new a.Rational((modulus - v) % modulus, modulus)));
        v = v * BigInt(q) % modulus;
      }
      if (orbit.size !== 2 * p.degree || [...orbit].some(x => used.has(x))) continue;
      for (const x of orbit) used.add(x);
      digits.push(k); found = true; break;
    }
    if (!found) return;
  }
  return digits;
}
const result = [];
if (!process.argv.includes('--norms-only')) for (const rank of [2, 3, 4]) for (const witt of [1, -1]) {
  const G = a.rootdatum(witt === 1 ? 'so' : 'so-', 2 * rank);
  const selector = a.ordinaryCharacterSelector({ kind: 'orthogonal', group: 'SO', dimension: 2 * rank,
    form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: 1 });
  const rows = selector.characters({ limit: 10000 }).items;
  const classes = [...a.evenOrthogonalClassTypes(G, { scope: 'all' }).classTypes];
  const pairs = [];
  for (const [r, row] of rows.entries()) for (const [c, column] of classes.entries()) {
    if (rank > 2) {
      // Fixed pairs exercise the signed local defects. Sparse mixed profiles
      // retain both reciprocal parities, graph marks and genuine free arguments.
      const noFreeRow = !row.domain.slots.length;
      const mixedClass = column.profile.primary.length && (column.profile.plusOne || column.profile.minusOne);
      const fixedPair = row.domain.positive && row.domain.negative;
      if (!(noFreeRow && c % (rank === 3 ? 13 : 53) === 0) &&
          !(fixedPair && mixedClass && (r + c) % (rank === 3 ? 19 : 71) === 0) &&
          !((r * 17 + c * 29) % (rank === 3 ? 347 : 4001) === 0)) continue;
    }
    const expression = a.orthogonalCharacterExpression(G, native(row.domain), column.parameter);
    const points = [];
    for (const q of rank === 4 ? [3] : [3, 5, 9]) {
      const digits = marks(row.domain.slots, q), classDigits = marks(column.profile.primary, q);
      if (!digits || !classDigits) continue;
      const eigenvalues = Object.fromEntries(column.profile.primary.map((p, i) =>
        ['x' + (i + 1), String(new a.Rational(classDigits[i], BigInt(q) ** BigInt(p.degree) - BigInt(p.sign)))]));
      const point = { fieldSize: q, eigenvalues: Object.fromEntries(Object.entries(eigenvalues).map(([k, v]) =>
        [k, new a.Rational(...v.split('/').map(BigInt))])), character: digits };
      const value = expression.specialize(point);
      points.push({ fieldSize: String(q), eigenvalues, character: digits.map(String),
        degree: String(value.degree), value: value.value.toJSON(),
        terms: value.terms.map(t => ({ coefficient: String(t.coefficient),
          theta: t.theta.toJSON(), contribution: t.contribution.toJSON() })) });
    }
    pairs.push({ row: r, rowLabel: row.label, profile: column.profile,
      degree: coefficients(expression.degree), terms: terms(expression), points });
  }
  result.push({ dimension: 2 * rank, witt, pairs });
  console.log('SO', 2 * rank, witt, pairs.length, 'ordered values');
}
if (!process.argv.includes('--norms-only')) writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-values.json', import.meta.url),
  '[\n' + result.map(c => JSON.stringify(c).replaceAll('{"row":', '\n{"row":')).join(',\n') + '\n]\n');

// GL(4, q²) in SO+(16), retaining genuine norms and both relative embeddings.
const G = a.rootdatum('so', 16);
const nativeCases = [];
for (const orientation of ['even', 'odd']) for (const classOrientation of ['even', 'odd']) {
  const profile = { primary: [{ degree: 4, sign: 1, partition: [1, 1] }], orientation: classOrientation };
  const info = a.evenOrthogonalClassTypes(G, { scope: 'all' }).classInfo(profile);
  const f = a.orthogonalCharacterExpression(G,
    { factors: [{ degree: 2, sign: 1, partition: [2, 2], character: 'k1' }], orientation }, info.parameter);
  const points = [3, 5].map(q => {
    const turn = new a.Rational(1, BigInt(q) ** 4n - 1n);
    const value = f.specialize({ fieldSize: q, eigenvalues: { x1: turn }, character: [1] });
    return { fieldSize: String(q), eigenvalues: { x1: String(turn) }, character: ['1'],
      degree: String(value.degree), value: value.value.toJSON(),
      terms: value.terms.map(t => ({ coefficient: String(t.coefficient),
        theta: t.theta.toJSON(), contribution: t.contribution.toJSON() })) };
  });
  nativeCases.push({ dimension: 16, witt: 1, degree: 2, sign: 1, partition: [2, 2], orientation,
    profile, characterDegree: coefficients(f.degree), terms: terms(f), points });
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-norms.json', import.meta.url),
  JSON.stringify(nativeCases, null, 2) + '\n');
console.log('SO 16', nativeCases.length, 'marked norm cases');
