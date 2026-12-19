// Ordered SU and PSU constituents from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';
import { unitaryTerms } from './gu-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { specialUnitaryCharacterExpression, determinantOneJordanClass, symbolicConstant, Rational } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));

// Keep the exact terms and values in the SU fixture. The companion fixture
// records the central condition and the change of Hermitian origin for each case.
const descents = [];
function checkDescent(psu, rebased, selection, options, symbolic, value, descent) {
  const f = psu.orderedConstituent(selection);
  assert.deepEqual(f.degree, symbolic.degree);
  assert.deepEqual(f.terms, symbolic.terms);
  assert.deepEqual(f.components.map(c => c.coordinates), symbolic.components.map(c => c.coordinates));
  if (!descent.descends) {
    assert.throws(() => f.specialize(options), /scalar-trivial/);
    return;
  }

  const alternate = rebased.orderedConstituent({ ...selection, originPower: descent.newOrigin });
  for (let k = 0; k < descent.centerOrder; k++) {
    const shift = new Rational(k, descent.centerOrder);
    const eigenvalues = Object.fromEntries(Object.entries(options.eigenvalues)
      .map(([name, phase]) => [name, phase.add(shift)]));
    const input = { ...options, eigenvalues };
    const translated = f.specialize(input);
    assert.deepEqual(translated.projectiveLabel, value.label);
    const transported = alternate.specialize(input);
    assert.equal(transported.projectiveLabel.power, descent.newLabel);
    for (const result of [translated, transported]) {
      assert(result.value.equals(value.value));
      assert(result.degree.equals(value.degree));
      assert.deepEqual(result.terms, value.terms);
    }
  }
}

const samples = [];
function family(row, column, q, exponents, order, permutation, selections) {
  const factors = row.map(([degree, partition], i) => ({ character: 'a' + i, degree, partition }));
  const primary = column.map(([degree, partition, phase], i) => ({
    orbit: 'x' + i, degree, partition, phase,
  }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('su', n);
  const parameter = { kind: 'special-unitary', primary: primary.map(({ orbit, degree, partition }) =>
    ({ degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)) })) };
  const eigenvalues = Object.fromEntries(primary.map(p =>
    [p.orbit, new Rational(...p.phase.split('/').map(Number))]));
  const options = { fieldSize: q, character: exponents, eigenvalues };
  for (const [labelPower, originPower, squareClass = 1] of selections) {
    const marked = determinantOneJordanClass(group, parameter, labelPower);
    const su = specialUnitaryCharacterExpression(group, { factors }, marked);
    assert.equal(su.restrictionIndex(q, exponents), order);
    const character = { factors, descent: 'psu' };
    const psu = specialUnitaryCharacterExpression(group, character, marked);
    const central = psu.characterConditions.at(-1);
    assert.equal(central.kind, 'scalar-trivial');
    const centerOrder = Number(central.modulus.evaluate(q).toBigInt());
    const weight = central.weights.reduce((sum, m, i) => sum + m * exponents[i], 0);
    const classOrder = Number(marked.splittingIndex.evaluate(q).toBigInt());
    // Move one unit from the cut origin into the relative column label.
    const newOrigin = originPower - 1;
    const newLabel = (labelPower + 1) % classOrder;
    const rebased = specialUnitaryCharacterExpression(group, character,
      determinantOneJordanClass(group, parameter, newLabel));
    const descent = { q, exponents, order, labelPower, originPower, squareClass,
      centerOrder, classOrder, newLabel, newOrigin, descends: weight % centerOrder === 0 };
    descents.push(descent);
    const rows = Array.from({ length: order }, (_, index) => {
      const selection = { order, index, originPower, determinantPermutation: permutation,
        additiveCharacterSquareClass: squareClass };
      const f = su.orderedConstituent(selection);
      const v = f.specialize(options);
      assert.equal(v.label.power, labelPower);
      checkDescent(psu, rebased, selection, options, f, v, descent);
      assert.equal(v.terms.length, f.terms.length);
      const components = f.components.map(c => ({
        order: c.order, coefficient: coefficients(c.coefficient), regularScalar: c.regularScalar,
        coordinates: c.coordinates.map(x => ({ ...x, shift: String(x.shift) })),
        factors: c.source.character.factors,
        partitions: c.source.parameter.map(p => p.partition),
      }));
      const terms = unitaryTerms(f).map((t, i) => ({
        ...t, order: f.terms[i].order, theta: v.terms[i].theta, regularScalar: v.terms[i].regularScalar,
        contribution: v.terms[i].contribution,
      }));
      return { index, degree: coefficients(f.degree), components, terms,
        value: v.value };
    });
    const total = rows.map(r => r.value).reduce((a, b) => a.add(b));
    assert(total.equals(su.lift.specialize(options).value));
    samples.push({ factors, primary, q, exponents, order, permutation, labelPower, originPower, squareClass, rows });
  }
}

const even = [[2, [1]]];
const regular = n => [[1, [n], '0']];
const lines = n => Array.from({ length: n }, () => [1, [1]]);
const pair = [1, 0];
family(even, regular(2), 3, [1], 2, pair, [[0, 0], [0, 1], [1, 0]]);
const [standard, reversed] = samples;
assert(!standard.rows[0].value.equals(standard.rows[1].value));
assert(standard.rows.every((r, i) => r.value.equals(reversed.rows[1 - i].value)));
family(even, regular(2), 9, [4], 2, pair, [[0, 0], [0, 0, -1]]);
family(even, [[1, [1, 1], '0']], 3, [1], 2, pair, [[0, 0]]);
family([[3, [1]]], [[1, [3], '1/3']], 2, [1], 3, [2, 0, 1], [[0, 0], [2, -1]]);
for (const q of [2, 5]) {
  const third = (q + 1) / 3;
  family(lines(3), regular(3), q, [0, third, 2 * third], 3, [1, 2, 0], [[0, 0], [1, 0]]);
}
const mixed = [[1, [2], '0'], [1, [2], '1/2']];
for (const column of [regular(4), [[1, [2, 2], '0']], mixed])
  family([[2, [2]]], column, 3, [1], 2, pair, [[0, 0], [1, 0]]);
family([[1, [2]], [1, [2]]], mixed, 3, [0, 2], 2, pair, [[0, 0], [1, 0]]);
for (const parts of [[2], [1, 1]])
  family([[2, parts]], [[2, [2], '1/8']], 5, [2], 2, pair, [[0, 0], [0, 1]]);
family([[2, [1]], [2, [1]]], [[2, [2], '1/8']], 5, [1, 13], 2, [2, 3, 0, 1], [[0, 1]]);
for (const q of [3, 7]) {
  const fourth = (q + 1) / 4;
  family(lines(4), regular(4), q, [0, fourth, 2 * fourth, 3 * fourth], 4, [1, 2, 3, 0], [[0, 0], [3, 0]]);
}
family([[2, [2, 1]]], [[3, [2], '1/21']], 5, [2], 2, pair, [[1, 0]]);
// Three even-period orbits. In the signed coordinates +1/3 subtracts 8 from the residue.
family([[2, [1]], [2, [1]], [2, [1]]], [[2, [3], '1/12']], 5, [1, 17, 9], 3,
  [2, 3, 4, 5, 0, 1], [[0, 0], [1, 0]]);
family(lines(6), regular(6), 5, [0, 1, 2, 3, 4, 5], 6, [1, 2, 3, 4, 5, 0], [[0, 0]]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/ordered-su.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/ordered-psu.json', import.meta.url),
  '[\n' + descents.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
const rows = samples.flatMap(s => s.rows);
console.log('Families:', samples.length, 'rows:', rows.length, 'components:', rows.flatMap(r => r.components).length,
  'terms:', rows.flatMap(r => r.terms).length);
