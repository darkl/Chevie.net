// Spin orbit domains and marked starts (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/spin-orbits.mjs /path/to/built/TsChevie [optional-source-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';

const revision = '4c958b14cd759aeb6cb729f856951ec0b33d3b76';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist/unipotent/class-functions', name + '.js')));
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('irreducible/spin-catalog/DualOrbits'),
  ...await dist('irreducible/spin-catalog/OrbitStarts'),
  ...await dist('irreducible/signed/SignedSpinDomain'),
  ...await dist('selection/spin/Catalog'),
  ...await dist('selection/Exact')
};

const rank = 3;
const profiles = [...api.orbitProfiles(rank)];
const labels = profiles.map(({ oppositeSize, order, coordinates }) => ({
  oppositeSize, order, reversals: api.negationReversals(coordinates, oppositeSize),
  label: api.returns(coordinates),
  coordinates: coordinates.map(({ degree, sign, exchanged, first, second, modulus }) =>
    ({ degree, sign, exchanged, first, second, modulus: polynomial(api.polynomial(modulus)) }))
}));

const capacity = c => ({ ...c, available: polynomial(c.available) });
const branches = [];
for (const field of [9n, 3n, 5n, 7n]) for (const side of ['dual', 'faithful', 'vector']) {
  const residue = Number(field % 8n);
  const { minus, two } = api.quadraticSigns(field);
  const coveringSign = side === 'faithful' ? -1 : 1;
  const vector = side === 'vector';
  const marked = list => vector ? api.markOrbits(list, minus) : [list];
  // Starts depend on the ordered return pools, independently of the partitions.
  const keys = new Map(), pools = [], profileIndices = [], poolIndices = [];
  for (const [index, p] of profiles.entries()) for (const coordinates of marked(p.coordinates)) {
    const { slots } = api.shape(coordinates, Number(coveringSign === -1));
    const key = JSON.stringify(slots.map(s => [s.degree, s.sign, s.exchanged, s.quadratic]));
    if (!keys.has(key)) {
      const family = { coordinates, residue, ...api.orbitCounts(coordinates, coveringSign, residue) };
      const c = api.counts(family);
      const points = [];
      for (const t of api.orbitTuples(family, coveringSign, field)) {
        assert.deepEqual(api.checkedTuple(family, coveringSign, field, t.residues), t);
        points.push({ residues: t.residues.map(String), phases: t.phases.map(String), multiplier: String(t.multiplier) });
      }
      assert.equal(BigInt(points.length), family.multiplicity.evaluate(field).toBigInt());
      const invalid = [];
      if (slots.length) {
        const base = points.length ? points[0].residues.map(BigInt) : slots.map(() => 0n);
        const trials = [[-1n, ...base.slice(1)], [0n, ...base.slice(1)], [1n, ...base.slice(1)],
          [coordinates[0].modulus.evaluate(field).toBigInt(), ...base.slice(1)]];
        if (slots[1]?.increasing) trials.push([base[0], base[0], ...base.slice(2)]);
        for (const digits of trials) {
          try { api.checkedTuple(family, coveringSign, field, digits); }
          catch (e) { assert(e instanceof RangeError); invalid.push(digits.map(String)); }
        }
      }
      keys.set(key, pools.length);
      pools.push({ increasing: slots.map(s => s.increasing), quadratic: slots.map(s => s.quadratic ?? null),
        capacities: c.capacities.map(capacity), multiplicity: polynomial(c.multiplicity), points, invalid });
    }
    profileIndices.push(index);
    poolIndices.push(keys.get(key));
  }
  // Check higher return periods directly without building a high-rank catalog.
  const supplies = [];
  for (const degree of [2, 4, 6, 8, 9]) for (const sign of [1, -1]) for (const exchanged of [false, true]) {
    for (const coords of marked([{ degree, sign, exchanged }])) {
      const counts = api.counts(api.orbitCounts(coords, coveringSign, residue));
      supplies.push(capacity(counts.capacities[0]));
    }
  }
  branches.push({ residue, field: String(field), vector, coveringSign, minus, two,
    profileIndices, poolIndices, pools, supplies });
}
writeFileSync('tests/Chevie.Tests/Fixtures/spin-orbits.json',
  JSON.stringify([{ revision, rank, labels, branches }]) + '\n');
