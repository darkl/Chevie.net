// Full unitary isometry classes from the pinned TsChevie revision (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const symbolic = new URL('unipotent/class-functions/symbolic/', dist);
const { symbolicElement, symbolicConstant, unitaryClassTypes } = await import(new URL('index.js', dist));
const { orbitConditions } = await import(new URL('PrimarySpectrum.js', symbolic));
const { normalizedTypeAPrimary, unitaryPhases } =
  await import(new URL('signed-cycles/TypeAPrimaryMatching.js', symbolic));

// Read inversion from the actual expression for each phase.
function condition({ kind, left, right }) {
  assert.equal(kind, 'not-equal');
  assert.equal(left.kind, 'eigenvalue');
  const inverted = right.kind === 'power';
  if (inverted) {
    assert.equal(right.exponent, -1);
    right = right.value;
  }
  const power = right.kind === 'frobenius' ? right.power : 0;
  if (power) right = right.value;
  assert.equal(right.kind, 'eigenvalue');
  return { left: left.name, right: right.name, power, inverted };
}

function sample(dimension, labels) {
  const input = labels.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const catalog = unitaryClassTypes(rootdatum('u', dimension));
  const info = catalog.classInfo({ primary: input });
  // Retain input order. The catalog supplies the field and norm for each degree.
  const domains = new Map(info.parameter.primary.map(p => [p.degree, p.element]));
  const marked = input.map(({ orbit, degree, partition }) => {
    const { field, constraints } = domains.get(degree);
    const options = { fieldDegree: field.degree };
    if (constraints.length) {
      const [norm] = constraints;
      assert.equal(norm.kind, 'norm');
      assert.deepEqual(norm.equals, { kind: 'constant', value: 1 });
      options.norm = symbolicConstant(1);
      options.normToDegree = norm.toDegree;
    }
    return { degree, partition, element: symbolicElement(orbit, options) };
  });
  const primary = normalizedTypeAPrimary(dimension, marked, 'U');
  const parameter = primary.map(({ degree, partition, element }) => ({
    orbit: element.expression.name, degree, partition, fieldDegree: element.field.degree,
    normToDegree: element.constraints[0]?.toDegree ?? null,
  }));
  const conditions = orbitConditions(primary.map(p => unitaryPhases(p.element, p.degree))).map(condition);
  return { dimension, input, parameter, conditions, typeName: info.name, isSemisimple: info.isSemisimple,
    centralizerOrder: coefficients(info.centralizerOrder), classSize: coefficients(info.classSize),
    classMultiplicity: coefficients(info.classMultiplicity) };
}

const samples = [
  sample(1, [['a', 1, [1]]]),
  sample(2, [['a', 1, [1, 1]]]),
  sample(2, [['a', 1, [2]]]),
  sample(2, [['x', 1, [1]], ['y', 1, [1]]]),
  sample(2, [['b', 2, [1]]]),
  sample(3, [['c', 3, [1]]]),
  sample(4, [['b', 2, [1]], ['a', 1, [2]]]),
  sample(5, [['c', 2, [1]], ['x', 1, [1]], ['b', 2, [1]]]),
  sample(6, [['z', 1, [2]], ['a', 1, [1, 1]], ['b', 1, [2]]]),
  sample(6, [['alpha', 2, [1, 2]]]),
  sample(6, [['β_1', 6, [1]]]),
  sample(7, [['odd', 3, [1, 1]], ['a', 1, [1]]]),
  sample(8, [['_x', 1, [1, 2, 1, 2]], ['y', 2, [1]]]),
  sample(9, [['c', 3, [1]], ['a', 3, [1]], ['b', 3, [1]]]),
  sample(10, [['b', 2, [2, 2]], ['x', 1, [1]], ['y', 1, [1]]]),
  sample(12, [['b', 4, [1]], ['c', 2, [1, 2]], ['d', 2, [1]]]),
  sample(12, [['y', 3, [1, 2]], ['x', 2, [1]], ['z', 1, [1]]]),
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gu-jordan.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GU Jordan classes:', samples.length);
