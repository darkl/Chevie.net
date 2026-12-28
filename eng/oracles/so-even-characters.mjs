// Even SO dual labels and normalized Fourier/Jordan terms (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(),
  'f0307aafd07d9ff70b222ccb907dde8567c356fb');
const a = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const moduleAt = name => import(pathToFileURL(resolve(cwd, 'dist/unipotent/class-functions/' + name + '.js')));
const { orthogonalCoreExpansion } = await moduleAt('irreducible/orthogonal/OrthogonalCoreExpansion');
const { orthogonalPairedExpansion } = await moduleAt('irreducible/orthogonal/OrthogonalPairedExpansion');
const { evenCharacterExpansions } = await moduleAt('irreducible/even-symplectic/EvenCharacterExpansion');
const { orthogonalCharacterDomain } = await moduleAt('irreducible/orthogonal/OrthogonalCharacterDomain');
const { orthogonalInductionSign, reverseUnitaryFrame } = await moduleAt('irreducible/orthogonal/OrthogonalCharacterTori');
const coefficients = p => Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
function polynomial(p) {
  const result = [];
  for (const { twicePower, coefficient } of p.terms) {
    assert.equal(twicePower % 2, 0); assert.equal(coefficient.order, 1);
    while (result.length < twicePower / 2) result.push('0');
    result.push(coefficient.coefficients[0]);
  }
  return result;
}
function native(d) {
  const factors = d.slots.map((s, i) => ({ ...s, character: 'k' + (i + 1) }));
  const residual = d.positive ?? d.negative;
  return { factors, ...(residual && { residual }),
    ...(d.positive && d.negative && { negative: d.negative }),
    ...(d.orientation && { orientation: d.orientation }),
    ...(d.constituent && { constituent: d.constituent }), spinorTwist: d.spinorTwist };
}
function expand(domain, row) {
  const core = row.negative ? orthogonalPairedExpansion(domain, row, 100000)
    : orthogonalCoreExpansion(domain, row, 100000);
  const free = evenCharacterExpansions(row.factors, 100000);
  const sign = orthogonalInductionSign(domain, row.factors, row.residual, row.negative);
  return core.flatMap(c => free.map(f => ({
    coefficient: String(c.coefficient.mul(f.coefficient).mul(sign)),
    height: c.height ?? 0, defects: c.defects ?? [],
    reverse: (c.reverseOrthogonalFrame === true) !== reverseUnitaryFrame(row.factors, f.cycles),
    cycles: [...c.cycles, ...f.cycles],
  })));
}
const catalogs = [], seeds = [];
for (const rank of [2, 3, 4]) for (const witt of [1, -1]) {
  const form = witt === 1 ? 'split' : 'nonsplit';
  const G = a.rootdatum(witt === 1 ? 'so' : 'so-', 2 * rank);
  const domain = orthogonalCharacterDomain(G, { kind: 'even-orthogonal' });
  const picker = a.ordinaryCharacterSelector({ kind: 'orthogonal', group: 'SO', dimension: 2 * rank,
    form, characteristic: 0, qMod4: 1 });
  const all = picker.characters({ limit: 10000 }).items;
  const entries = all.map((r, index) => {
    const d = r.domain;
    const row = native(d);
    const expanded = rank < 4 || !d.slots.length || index % 29 === 0 ? expand(domain, row) : undefined;
    if (rank === 2 && !d.slots.length && d.positive?.rank === 1 && d.negative?.rank === 1) {
      const f = a.orthogonalCharacterExpression(G, row, { kind: 'even-orthogonal',
        stratum: 'semisimple-cycles', cycles: [], plusOne: { rank: 2, form, unipotentLabel: '2,2(11)' } });
      const terms = f.terms.map(t => ({ coefficient: coefficients(t.coefficient), minusOne: !!t.quadraticMinusOne }));
      const values = [3, 5, 9].map(q => ({ fieldSize: q,
        value: f.specialize({ fieldSize: q, eigenvalues: {}, character: [] }).value.toJSON() }));
      seeds.push({ dimension: 2 * rank, witt, index, terms, values });
    }
    return { index, label: r.label, slots: d.slots, positive: d.positive, negative: d.negative,
      symbols: r.marks[0], spinor: d.spinorTwist, orientation: d.orientation, constituent: d.constituent,
      degree: polynomial(r.degree), multiplicity: polynomial(r.multiplicity),
      capacities: r.capacities.map(c => [c.degree, c.sign, c.required, polynomial(c.available)]),
      counts: [3, 5, 9].map(q => String(polynomial(r.multiplicity).reduce((v, x, i) =>
        v.add(new a.Rational(...x.split('/').map(BigInt)).mul(BigInt(q) ** BigInt(i))), new a.Rational(0)).toBigInt())),
      expansion: expanded };
  });
  catalogs.push({ dimension: 2 * rank, witt, entries });
  console.log('SO', 2 * rank, witt, entries.length, 'dual families,', entries.filter(e => e.expansion).length, 'expansions');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-characters.json', import.meta.url),
  '[\n' + catalogs.map(c => JSON.stringify(c).replaceAll('{"index":', '\n{"index":')).join(',\n') + '\n]\n');
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-character-seeds.json', import.meta.url),
  JSON.stringify(seeds, null, 2) + '\n');
