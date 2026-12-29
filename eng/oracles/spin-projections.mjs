// Signed vector projections and rational lift fibers (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/spin-projections.mjs /path/to/built/TsChevie [pinned-source-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';

const revision = '4c958b14cd759aeb6cb729f856951ec0b33d3b76';
const cwd = resolve(process.argv[2]);
const ref = process.argv[3] ? revision : 'HEAD';
assert.equal(execFileSync('git', ['rev-parse', '--verify', ref + '^{commit}'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', name + '.js')));
const base = 'unipotent/class-functions/';
const ir = base + 'irreducible/';
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('algebra/Rational'),
  ...await dist(ir + 'spin-catalog/classes/ClassLabels'),
  ...await dist(ir + 'spin-catalog/CatalogDomain'),
  ...await dist(ir + 'spin-catalog/DualOrbits'),
  ...await dist(ir + 'spin-catalog/OrbitStarts'),
  ...await dist(ir + 'spin-central/SpinClassFibre'),
  ...await dist(ir + 'spin-central/SpinClassFusion'),
  ...await dist(ir + 'signed/SignedSpinDomain'),
  ...await dist(base + 'symbolic/EigenvalueSpecialization'),
  ...await dist(base + 'selection/spin/Catalog'),
  ...await dist(base + 'selection/Exact')
};

const catalogs = [], primaries = [], orders = [], fibers = [], points = [], profiles = [];
function intern(table) {
  const seen = new Map();
  return value => {
    const key = JSON.stringify(value);
    if (!seen.has(key)) seen.set(key, table.push(value) - 1);
    return seen.get(key);
  };
}
const primary = intern(primaries), order = intern(orders), fiber = intern(fibers);
const point = intern(points), profile = intern(profiles);
const coefficients = x => order(polynomial(api.polynomial(x)));
const marks = [1, -1].flatMap(spinor => [1, -1].map(lift => ({ spinor, lift })));

function block(b) {
  if ('eigenvalue' in b) return primary(b);
  const { degree, sign, partition, quadratic, element } = b;
  const { expression, variables } = element;
  assert.equal(variables.length, 1);
  return primary({ degree, sign, partition, quadratic, name: variables[0].name, negated: expression.kind === 'product' });
}

function lift(projection, residue, norm) {
  if (norm === -1) {
    assert.throws(() => api.spinClassFibre(projection, residue), /spinor kernel/);
    return null;
  }
  const f = api.spinClassFibre(projection, residue);
  return fiber({ stabilizer: f.stabilizer, representatives: f.representatives,
    indices: marks.map(f.classIndex), ratio: String(f.centralizerRatio) });
}

function representative(domain, entry, data, q, norm) {
  const { coordinates, projection } = entry;
  const tuple = api.orbitTuples({ ...domain, ...data, coordinates }, 1, q).next().value;
  if (!tuple) return null;
  const phases = new Map(coordinates.map((c, i) => [c.name, tuple.phases[i]]));
  phases.set('i', new api.Rational(1, 4));
  const input = projection.primary.map(b => {
    if ('eigenvalue' in b) return b;
    const { element, ...rest } = b;
    return { ...rest, phase: api.eigenvaluePhase(element.expression, q, phases) };
  });
  const signed = api.signedVectorClass(input, q, projection.orientation, domain.dimension,
    api.projectionDeterminant(domain), norm ?? 1);
  return point({ residues: tuple.residues.map(String), orbits: signed.orbits.map(o => ({ ...o, phase: String(o.phase) })) });
}

function catalog(dimension, witt, field, norm) {
  const residue = field % 8;
  const domain = api.spinDomain(dimension, residue, witt === 1 ? 'split' : 'nonsplit');
  const { minus } = api.quadraticSigns(BigInt(field));
  const indices = [];
  for (const entry of api.classLabels(domain, norm)) {
    const { coordinates, projection, orderFour, reversalResidue } = entry;
    const data = api.orbitCounts(coordinates, 1, residue);
    indices.push(profile({
      returns: api.returns(coordinates), orderFour, reversalResidue,
      primary: projection.primary.map(block), orientation: projection.orientation,
      centralizer: coefficients(api.projectionOrder(projection, minus)),
      multiplicity: coefficients(data.multiplicity), fiber: lift(projection, residue, norm),
      point: representative(domain, entry, data, BigInt(field), norm)
    }));
  }
  catalogs.push({ dimension, witt, field, norm, indices });
}

for (const q of [9, 3, 5, 7]) {
  for (const norm of [undefined, 1, -1]) {
    catalog(3, 1, q, norm);
    catalog(4, 1, q, norm);
    catalog(4, -1, q, norm);
  }
}
catalog(5, 1, 27);
catalog(6, 1, 9);
catalog(6, -1, 3);
catalog(6, -1, 5, -1);
writeFileSync('tests/Chevie.Tests/Fixtures/spin-projections.json',
  JSON.stringify([{ revision, catalogs, profiles, primaries, orders, fibers, points }]) + '\n');
