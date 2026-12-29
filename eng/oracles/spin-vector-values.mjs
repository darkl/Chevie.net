// Ordered vector restrictions and affine phases (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/spin-vector-values.mjs /path/to/built/TsChevie [pinned-source-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';

const revision = 'f8c346a041444ea5b225691394159fd2fdf32876';
const cwd = resolve(process.argv[2]);
const ref = process.argv[3] ? revision : 'HEAD';
assert.equal(execFileSync('git', ['rev-parse', '--verify', ref + '^{commit}'], { cwd, encoding: 'utf8' }).trim(), revision);
const base = 'unipotent/class-functions/';
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', base + name + '.js')));
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('irreducible/spin-catalog/rows/SpinCharacterCatalog'),
  ...await dist('irreducible/spin-catalog/rows/Selection'),
  ...await dist('irreducible/spin-catalog/rows/ImageValues'),
  ...await dist('irreducible/spin-catalog/classes/SpinClassCatalog'),
  ...await dist('irreducible/spin-catalog/OrbitStarts'),
  ...await dist('selection/spin/Catalog'),
  ...await dist('selection/spin/Comparisons'),
  ...await dist('selection/Exact')
};

const coefficients = x => polynomial(api.polynomial(x));

function* individual(families) {
  for (const family of families) yield [family];
}

function group(kind, dimension, q, witt, pairs, quotient) {
  const form = witt === 1 ? 'split' : 'nonsplit', qMod8 = q % 8;
  const selector = api.spin({ kind, dimension, qMod8, form, ...(quotient != null && { quotient }) });
  const target = quotient != null ? { quotient } : kind === 'pomega' ? 'projectiveOmega' : kind;
  const cat = api.spinCharacterCatalog(dimension, qMod8, form);
  const packets = quotient != null || kind === 'pomega'
    ? api.quotientSources(cat, quotient ?? 'projectiveOmega')
    : individual(cat.families(target));
  const rows = [], columns = [];
  const lastRow = Math.max(...pairs.map(([i]) => i)), lastClass = Math.max(...pairs.map(([, j]) => j));
  for (const [family] of packets) {
    for (let m = 0; m < family.rowCount; m++) rows.push([family, m]);
    if (rows.length > lastRow) break;
  }
  for (const column of api.spinClassCatalog(dimension, qMod8, form).families(target)) {
    columns.push(column);
    if (columns.length > lastClass) break;
  }
  const values = pairs.map(([i, j, minusOne]) => {
    const [f, member] = rows[i], c = columns[j];
    assert.equal(f.source.kind, 'vector');
    const row = selector.characters({ offset: i, limit: 1 }).items[0];
    const col = selector.classes({ offset: j, limit: 1 }).items[0];
    const input = { characterId: row.id, classId: col.id, ...(minusOne && { columns: { minusOne } }) };
    const e = selector.expression(input, { limit: 1000 });
    assert.equal(e.value.kind, 'generic');
    assert.equal(e.value.terms.nextOffset, null);
    const point = { ...c.projection, spinor: c.marks.spinor, lift: c.marks.lift };
    if (dimension % 2) point.column = { ...api.connected(c.projection.primary, qMod8).column, ...input.columns };
    const formula = api.restrictionFormula(f, [member], point);
    assert.equal(formula.summands.length, 1);
    const source = formula.summands[0].terms.map(t => ({
      coefficient: coefficients(t.coefficient), arguments: t.theta.argument, minus: !!t.quadraticMinusOne,
      powers: (t.orthogonalPhase ?? []).map(p => ({ argument: p.argument, exponent: coefficients(p.exponent) }))
    }));
    const terms = e.value.terms.items.map(t => ({
      coefficient: polynomial(t.coefficient),
      powers: t.phase.powers.map(p => ({ ...p, exponent: polynomial(p.exponent) }))
    }));
    const result = { i, j, ...input, degree: polynomial(e.degree), connected: point.column, source, terms };
    const digits = family => api.orbitTuples(family, 1, BigInt(q)).next().value?.residues;
    const k = digits(f), x = digits(c);
    if (k && x) {
      const lift = c.specialize(q, x);
      const poly = api.polynomial(api.imagePolynomial(formula, BigInt(q), k, lift.eigenvalues)).terms;
      const marked = { fieldSize: q, character: k.map(String), classCoordinates: x.map(String) };
      const value = selector.specialize(input, marked);
      assert.ok(value.b.coefficients.every(z => z === '0'));
      result.point = { ...marked, lift: lift.point.lift, poly, value: value.a };
    }
    return result;
  });
  return { kind, dimension, q, witt, quotient, values };
}

const data = [
  group('spin', 3, 9, 1, [[2, 0], [3, 6], [3, 7], [2, 6], [2, 2], [4, 14]]),
  group('spin', 4, 3, 1, [[50, 184], [50, 192], [51, 184], [51, 192], [46, 184], [46, 188]]),
  group('omega', 4, 5, -1, [[0, 0], [1, 1], [6, 10], [9, 17], [13, 20]]),
  group('omega', 5, 3, 1, [[44, 70], [44, 70, '2,11'], [44, 67]]),
  group('spin', 5, 7, 1, [[36, 113], [36, 115], [40, 113], [44, 95]]),
  group('pomega', 6, 3, -1, [[166, 159], [166, 160], [167, 159], [167, 160], [169, 168], [170, 168], [11, 11]]),
  group('spin', 6, 9, 1, [[13, 80], [13, 82], [16, 124], [26, 126], [27, 128], [27, 130], [153, 80], [170, 656], [51, 298]]),
  group('spin', 4, 7, 1, [[14, 144], [14, 146], [30, 108], [31, 110]]),
  group('pomega', 3, 5, 1, [[4, 2]]),
  group('omega', 7, 5, 1, [[22, 17], [104, 178], [201, 272]]),
  group('spin', 6, 7, -1, [[73, 386]]),
  group('half-spin-image', 8, 3, 1, [[1413, 2308], [1413, 2310], [1383, 2810]], 0),
  group('half-spin-image', 8, 3, 1, [[1414, 2308], [1384, 2810]], 1)
];
writeFileSync('tests/Chevie.Tests/Fixtures/spin-vector-values.json', JSON.stringify([{ revision, data }]) + '\n');
