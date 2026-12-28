// Exact odd-characteristic GSp fixed-multiplier profiles from TsChevie (MIT, PROVENANCE.md).
// After building the pinned source: node eng/oracles/gsp-jordan.mjs /path/to/TsChevie
// An optional second path supplies a bundle exporting the same catalog and centralizer helpers.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = '99d9c70a6a9c1b2b37bf02191a5955286cb2b61e';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const api = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const { rootdatum, symplecticClassTypes, symbolicElement } = api;
const { projectiveSymplecticJordanCentralizer } = process.argv[3] ? api :
  await import(pathToFileURL(resolve(root, 'dist/unipotent/class-functions/catalogs/projective/ProjectiveSymplecticJordanData.js')));
const { q } = process.argv[3] ? api : await import(pathToFileURL(resolve(root, 'dist/algebra/LaurentPolynomial.js')));
const { RationalLaurentPolynomial } = process.argv[3] ? api :
  await import(pathToFileURL(resolve(root, 'dist/algebra/RationalLaurentPolynomial.js')));
function coefficients(polynomial) {
  const { coefficients, valuation } = polynomial.toJSON();
  assert.ok(valuation >= 0);
  return [...Array(valuation).fill('0'), ...coefficients];
}
function record(info, rank) {
  const orbit = info.selfDualUnipotentOrbit?.representatives ?? [];
  const index = orbit.length || 1;
  const kernel = projectiveSymplecticJordanCentralizer(info, 0, 1, 1);
  const centralizer = kernel.mul(q.sub(1)).divExact(index);
  let order = q.pow(rank * rank).mul(q.sub(1));
  for (let i = 1; i <= rank; i++) order = order.mul(q.pow(2 * i).sub(1));
  const cycles = info.parameter.cycles;
  for (const cycle of cycles) {
    const norm = cycle.element.constraints.find(c => c.kind === 'norm');
    if (norm) assert.deepEqual(norm.equals, info.parameter.multiplier.expression);
  }
  return {
    name: info.name,
    primary: cycles.map(c => ({ name: c.element.expression.name, degree: c.length, sign: c.sign,
      partition: c.unipotentPartition, fieldDegree: c.element.field.degree,
      normToDegree: c.element.constraints.find(x => x.kind === 'norm')?.toDegree ?? null })),
    selfDual: info.selfDualClasses, orbit, tracePairs: info.traceOrbits.map(o => o.terms),
    capacities: info.conditions.filter(c => c.kind === 'orbit-capacity').map(c =>
      ({ degree: c.degree, sign: c.sign, required: c.required, available: coefficients(c.available) })),
    multiplicity: coefficients(info.classMultiplicity),
    centralizer: coefficients(centralizer), size: coefficients(new RationalLaurentPolynomial(
      order.mul(centralizer.coefficient(centralizer.degree)).divExact(centralizer), centralizer.coefficient(centralizer.degree)))
  };
}
const catalogs = [];
for (const rank of [1, 2, 3]) for (const branch of ['square', 'nonsquare']) {
  const catalog = symplecticClassTypes(rootdatum('csp', 2 * rank), { multiplierSquareClass: branch });
  catalogs.push({ dimension: 2 * rank, branch,
    entries: [...catalog.classTypes].map(c => record(c, rank)),
    counts: [3, 5, 7, 9, 25, 27].map(q => [String(q), String(catalog.classCount(q))])
  });
}
const samples = [];
for (const branch of ['square', 'nonsquare']) {
  const rank = 8;
  const catalog = symplecticClassTypes(rootdatum('csp', 2 * rank), {
    multiplierSquareClass: branch, multiplier: symbolicElement('x1', { fieldDegree: 1 })
  });
  const primary = [{ degree: 1, sign: 1, partition: [2, 1] }, { degree: 1, sign: -1, partition: [1] }];
  const selfDual = branch === 'square' ?
    [{ root: 'plus', rank: 3, unipotentLabel: '42(11,2)' }, { root: 'minus', rank: 1, unipotentLabel: '2(2)' }] :
    [{ root: 'exchanged', rank: 2, unipotentLabel: '22(11)' }];
  samples.push({ dimension: 2 * rank, branch, multiplier: 'x1',
    entry: record(catalog.classInfo({ primary, selfDual }), rank) });
}
const pools = [];
for (const branch of ['square', 'nonsquare']) {
  const c = symplecticClassTypes(rootdatum('csp', 2), { multiplierSquareClass: branch });
  for (let degree = 1; degree <= 8; degree++) for (const sign of [1, -1])
    pools.push({ branch, degree, sign, coefficients: coefficients(c.orbitCount(degree, sign)) });
}
const counts = [];
for (const branch of ['square', 'nonsquare']) {
  const c = symplecticClassTypes(rootdatum('csp', 8), { multiplierSquareClass: branch });
  counts.push({ dimension: 8, branch, values: [3, 9, 25].map(q => [String(q), String(c.classCount(q))]) });
}
const filename = new URL('../../tests/Chevie.Tests/Fixtures/gsp-jordan.json', import.meta.url);
writeFileSync(filename, JSON.stringify([{ revision, catalogs, samples, pools, counts }])
  .replaceAll('{"name":', '\n{"name":').replaceAll('{"dimension":', '\n{"dimension":')
  .replaceAll('{"branch":', '\n{"branch":') + '\n');
console.log(catalogs.reduce((n, c) => n + c.entries.length, 0), 'ordered GSp profiles;',
  samples.length, 'mixed profiles;', pools.length, 'exact pools');
