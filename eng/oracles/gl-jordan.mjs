// GL class data only. See PROVENANCE.md for the pinned TsChevie sources.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import './ts-reference.mjs';

// Call the evaluator's class helpers directly to avoid building any character sums or catalogs.
const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { symbolicElement, symbolicFrobenius } = await import(new URL('index.js', dist));
const { generalLinearClassInfo } = await import(new URL('GeneralLinearClasses.js', classes));
const { normalizedTypeAPrimary } = await import(new URL('symbolic/signed-cycles/TypeAPrimaryMatching.js', classes));
const { orbitConditions } = await import(new URL('symbolic/PrimarySpectrum.js', classes));

function coefficients(p) {
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
}

function sample(dimension, labels) {
  const input = labels.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const marked = input.map(({ orbit, degree, partition }) => ({
    element: symbolicElement(orbit, { fieldDegree: degree }), degree, partition,
  }));
  const primary = normalizedTypeAPrimary(dimension, marked, 'GL');
  const parameter = primary.map(p => ({
    orbit: p.element.expression.name, degree: p.degree, partition: p.partition,
  }));
  const orbits = primary.map(p =>
    Array.from({ length: p.degree }, (_, i) => symbolicFrobenius(p.element, i)));
  const conditions = orbitConditions(orbits).map(({ kind, left, right }) => {
    assert.equal(kind, 'not-equal');
    assert.equal(left.kind, 'eigenvalue');
    if (right.kind === 'eigenvalue') return { left: left.name, right: right.name, power: 0 };
    assert.equal(right.kind, 'frobenius');
    return { left: left.name, right: right.value.name, power: right.power };
  });
  const info = generalLinearClassInfo(dimension, primary);
  return { dimension, input, parameter, conditions, typeName: info.name,
    centralizerOrder: coefficients(info.centralizerOrder),
    classSize: coefficients(info.classSize),
    classMultiplicity: coefficients(info.classMultiplicity) };
}

const samples = [
  sample(1, [['a', 1, [1]]]),
  sample(2, [['a', 1, [1, 1]]]),
  sample(2, [['a', 1, [2]]]),
  sample(2, [['x', 1, [1]], ['y', 1, [1]]]),
  sample(2, [['b', 2, [1]]]),
  sample(4, [['b', 2, [1]], ['a', 1, [2]]]),
  sample(5, [['c', 2, [1]], ['x', 1, [1]], ['b', 2, [1]]]),
  sample(6, [['z', 1, [2]], ['a', 1, [1, 1]], ['b', 1, [2]]]),
  sample(6, [['alpha', 2, [1, 2]]]),
  sample(6, [['β_1', 6, [1]]]),
  sample(8, [['_x', 1, [1, 2, 1, 2]], ['y', 2, [1]]]),
  sample(9, [['c', 3, [1]], ['a', 3, [1]], ['b', 3, [1]]]),
  sample(10, [['b', 2, [2, 2]], ['x', 1, [1]], ['y', 1, [1]]]),
  sample(12, [['b', 4, [1]], ['c', 2, [1, 2]], ['d', 2, [1]]]),
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gl-jordan.json', import.meta.url),
  JSON.stringify(samples, null, 2) + '\n');
console.log('GL Jordan classes:', samples.length);
