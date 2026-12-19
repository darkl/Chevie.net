// Odd-characteristic Sp profiles from the pinned TsChevie revision (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { symplecticClassTypes } = await import(new URL('index.js', dist));
const { q } = await import(new URL('algebra/LaurentPolynomial.js', dist));
const { projectiveSymplecticJordanCentralizer, projectiveSymplecticJordanSize } =
  await import(new URL('unipotent/class-functions/catalogs/projective/ProjectiveSymplecticJordanData.js', dist));

function sample(rank, info) {
  // The Sp catalog supplies the profiles and counts. Its centralizer is the product
  // inside the projective helper, with both scalar and similitude indices set to one.
  const centralizer = projectiveSymplecticJordanCentralizer(info, 0, 1, 1);
  let order = q.pow(rank * rank);
  for (let i = 1; i <= rank; i++) order = order.mul(q.pow(2 * i).sub(1));
  const primary = info.parameter.cycles.map(c => {
    const { expression, field, constraints } = c.element;
    const norm = constraints.find(t => t.kind === 'norm');
    if (norm) assert.deepEqual(norm.equals, { kind: 'constant', value: 1 });
    return { orbit: expression.name, degree: c.length, sign: c.sign, partition: c.unipotentPartition,
      fieldDegree: field.degree, normToDegree: norm?.toDegree ?? null };
  });
  const capacities = info.conditions.filter(t => t.kind === 'orbit-capacity')
    .map(({ degree, sign, required, available }) => ({ degree, sign, required, available: coefficients(available) }));
  return { dimension: 2 * rank, typeName: info.name, primary, selfDual: info.selfDualClasses, capacities,
    classMultiplicity: coefficients(info.classMultiplicity), centralizerOrder: coefficients(centralizer),
    classSize: coefficients(projectiveSymplecticJordanSize(order, centralizer)) };
}

const samples = [];
for (const rank of [1, 2]) {
  const catalog = symplecticClassTypes(rootdatum('sp', 2 * rank));
  for (const info of catalog.classTypes) samples.push(sample(rank, info));
}

function mixed(rank, factors, roots = []) {
  const primary = factors.map(([degree, sign, ...partition]) => ({ degree, sign, partition }));
  const selfDual = roots.map(([root, rank, unipotentLabel]) => ({ root, rank, unipotentLabel }));
  const catalog = symplecticClassTypes(rootdatum('sp', 2 * rank));
  samples.push(sample(rank, catalog.classInfo({ primary, selfDual })));
}

mixed(3, [[1, -1, 1], [1, 1, 1]], [['plus', 1, '2(2)']]);
mixed(4, [[2, -1, 1, 1]]);
mixed(4, [[2, 1, 2]]);
mixed(5, [[1, 1, 1]], [['minus', 1, '2(11)'], ['plus', 3, '42(11,2)']]);
mixed(5, [[1, 1, 1]], [['minus', 1, '2(2)'], ['plus', 3, '42(2,11)']]);
mixed(6, [[1, -1, 2], [1, -1, 1, 1], [1, -1, 2]]);
mixed(6, [[6, 1, 1]]);
mixed(6, [[6, -1, 1]]);
mixed(8, [[2, -1, 1], [1, 1, 1, 2]], [['minus', 2, '22(11)'], ['plus', 1, '2(2)']]);
mixed(8, [[2, -1, 1], [1, 1, 1, 2]], [['minus', 2, '22(2)'], ['plus', 1, '2(2)']]);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-jordan.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('Sp Jordan classes:', samples.length);
