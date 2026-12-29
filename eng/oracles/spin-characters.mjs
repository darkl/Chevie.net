// Ordered Spin spectra and finite image selectors (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/spin-characters.mjs /path/to/built/TsChevie [pinned-source-bundle]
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
const base = 'unipotent/class-functions/';
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', base + name + '.js')));
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('irreducible/spin-catalog/rows/SpinCharacterCatalog'),
  ...await dist('irreducible/spin-catalog/rows/Selection'),
  ...await dist('irreducible/spin-catalog/OrbitStarts'),
  ...await dist('selection/spin/Catalog'),
  ...await dist('selection/Exact')
};
const coefficients = x => polynomial(api.polynomial(x));
const exact = x => ({ order: x.order, coefficients: x.coefficients.map(String) });

function point(sources, index, q) {
  const f = sources[0];
  const digits = api.orbitTuples(f, f.coveringSign, BigInt(q)).next().value?.residues;
  if (!digits) return;
  const source = sources.findIndex(s => api.satisfies(s.eligibility, digits));
  const chosen = sources[source];
  const selected = chosen.specialize(q, digits, chosen.source.orderedCocycle);
  const { centre, rows } = selected;
  const { member, parameter: p, degree } = rows[index];
  return {
    digits: digits.map(String), source, member, degree: String(degree),
    volumes: centre.volumes?.map(exact), projective: centre.projectiveOmega,
    kernels: centre.halfSpin, actions: centre.volumeActions,
    character: p.character?.map(String), phases: (p.blocks ?? p.factors)?.map(b => String(b.phase))
  };
}

// Match by the native stream position, including empty small-field profiles.
function page(kind, dimension, q, witt, offset, limit, quotient) {
  const form = witt === 1 ? 'split' : 'nonsplit';
  const group = { kind, dimension, form, qMod8: q % 8, ...(quotient !== undefined && { quotient }) };
  const catalog = api.spinCharacterCatalog(dimension, group.qMod8, form);
  const { items, nextOffset } = api.spin(group).characters({ offset, limit });
  const packets = quotient !== undefined || kind === 'pomega'
    ? api.quotientSources(catalog, quotient ?? 'projectiveOmega')
    : Array.from(catalog.families(kind), f => [f]);
  const families = [];
  let position = 0;
  outer: for (const sources of packets) {
    const f = sources[0];
    for (let index = 0; index < f.rowCount; index++) {
      if (position++ < offset) continue;
      const item = items[families.length];
      if (!item) break outer;
      assert.equal(item.marks[0].member, index);
      assert.equal(item.series, f.source.kind);
      families.push({
        id: item.id, label: item.label, index, sign: f.coveringSign,
        marks: f.coordinates.map(c => c.quadratic ?? null),
        inputs: item.inputs.map(x => x.name),
        degree: polynomial(item.degree), multiplicity: polynomial(item.multiplicity),
        tests: item.domain.sources.map(s => ({ volume: s.volume, test: s.eligibility === true ? undefined : s.eligibility })),
        cocycle: f.source.orderedCocycle,
        weights: f.source.weights?.map(w => ({
          coordinate: w.coordinate, slope: coefficients(w.slope), offset: coefficients(w.offset)
        })),
        point: point(sources, index, q)
      });
    }
  }
  assert.equal(families.length, items.length);
  return { kind, dimension, q, witt, quotient, offset, nextOffset, families };
}

const data = [
  page('spin', 3, 7, 1, 0, 10),
  page('spin', 4, 5, -1, 16, 5),
  page('omega', 5, 11, 1, 40, 7),
  page('spin', 6, 3, -1, 262, 6),
  page('pomega', 6, 9, 1, 29, 6),
  page('half-spin-image', 8, 3, 1, 1816, 4, 0),
  page('half-spin-image', 8, 9, 1, 1509, 5, 1)
];
writeFileSync('tests/Chevie.Tests/Fixtures/spin-characters.json', JSON.stringify([{ revision, data }]) + '\n');
