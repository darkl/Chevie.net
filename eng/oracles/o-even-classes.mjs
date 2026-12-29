// Odd-field O±(2n,q) selector fixtures from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/o-even-classes.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';

const revision = '74606d63e64ec9fba7da38d7e88b0ff3bd4156cd';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const api = await import(pathToFileURL(resolve(process.argv[3] ?? cwd + '/dist/index.js')));
const catalogs = [], marks = [], primary = [], orders = [];
function intern(table) {
  const indices = new Map();
  return data => {
    const key = JSON.stringify(data);
    if (!indices.has(key)) indices.set(key, table.push(data) - 1);
    return indices.get(key);
  };
}
const mark = intern(marks), supply = intern(primary), order = intern(orders);
const coefficients = p => Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));

for (const rank of [2, 3, 4]) for (const witt of [1, -1]) {
  // The multiplier map is onto. Use only the order of GO here.
  const datum = api.rootdatum(witt === 1 ? 'so' : 'so-', 2 * rank);
  const groupOrder = new api.GOClassCatalog(datum, 'GO').groupOrder.divExact(api.q.sub(1));
  for (const residue of [1, 3]) {
    const group = { kind: 'orthogonal', group: 'O', dimension: 2 * rank,
      form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: residue };
    const catalog = api.ordinaryCharacterSelector(group);
    const page = catalog.classes({ limit: 10000 });
    assert.equal(page.nextOffset, null);
    const fields = (residue === 1 ? [5n, 9n, 3n ** 100n] : [3n, 7n, 3n ** 101n]).map(String);
    const prefix = page.items[0].id.split('/class/')[0];
    const entries = page.items.map(c => {
      assert.ok(c.id.startsWith(prefix + '/class/'));
      const { component, plusOne, minusOne, orientation, representatives, fused, slots, tracePairs } = c.domain;
      const inputs = c.inputs.map(({ name, element }) => ({ name, degree: element.field.degree }));
      assert.deepEqual(tracePairs, inputs.map(({ name, degree }) => {
        const value = { kind: 'eigenvalue', name, degree };
        return [value, { kind: 'power', value, exponent: -1 }];
      }));
      const centralizer = polynomial(c.centralizerOrder);
      // The component index can give a rational class-size polynomial.
      const divisor = new api.LaurentPolynomial(centralizer.map(BigInt));
      const index = divisor.coefficient(divisor.degree);
      const size = new api.RationalLaurentPolynomial(groupOrder.mul(index).divExact(divisor), index);
      return { suffix: c.id.slice(prefix.length), label: c.label,
        mark: mark({ component, plusOne, minusOne, orientation, representatives, fused: !!fused }),
        primary: supply({ slots, inputs, multiplicity: polynomial(c.multiplicity),
          capacities: c.capacities.map(p => ({ ...p, available: polynomial(p.available) })),
          counts: fields.map(q => catalog.multiplicity(c.id, q)) }),
        order: order({ centralizer, size: coefficients(size) }) };
    });
    console.log(rank, witt, residue, entries.length);
    catalogs.push({ rank, witt, residue, fields, prefix, groupOrder: coefficients(groupOrder), entries });
  }
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/o-even-classes.json', import.meta.url),
  JSON.stringify([{ revision, catalogs, marks, primary, orders }])
    .replaceAll('{"suffix":', '\n{"suffix":').replaceAll('{"component":', '\n{"component":')
    .replaceAll('{"slots":', '\n{"slots":').replaceAll('{"centralizer":', '\n{"centralizer":') + '\n');
