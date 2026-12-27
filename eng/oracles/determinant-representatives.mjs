import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const cwd = resolve(process.argv[2]);
const revision = 'd0a523d82136a27f9014f6aaf1b7adbd89ab2dbf';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector, ordinaryTypeABranches, intermediateTypeACatalog } =
  await import(pathToFileURL(resolve(cwd, 'dist/index.js')));

// The intermediate catalog enumerates special and adjoint groups directly.
// For the projective images retain the special rows of extension zero and
// take the least special class in each central orbit, in numeric start order.
function sample(kind, dimension, q, options = {}) {
  const form = options.form ?? (kind.endsWith('u') ? 'unitary' : 'linear');
  const step = form === 'unitary' ? -1 : 1;
  const image = ['psl', 'psu'].includes(kind);
  const kernelOrder = options.kernelOrder ?? (['pgl', 'pgu'].includes(kind) ? dimension : 1);
  const request = { kind, dimension, ...options };
  const at = intermediateTypeACatalog(dimension, form, { ...options, kernelOrder }).at(q);
  const { fieldIndex, determinantIndex } = at.branch;
  const { group } = ordinaryTypeABranches(request).find(b => b.field.index === fieldIndex);
  const selector = ordinaryCharacterSelector(group);
  const rows = [], columns = [];
  const strings = a => a.map(String);
  function minimal(c) {
    for (let i = 1; i < determinantIndex; i++) {
      const primary = c.family.expanded;
      const exponents = primary.map(({ degree }, j) => {
        const m = BigInt(q) ** BigInt(degree) - BigInt(step ** degree);
        return c.exponents[j] + BigInt(i * step ** (degree - 1)) * m / BigInt(determinantIndex);
      });
      const { starts } = at.reduceClass({ primary, exponents, scalar: c.scalar });
      const pos = starts.findIndex((x, j) => x !== c.starts[j]);
      if (pos >= 0 && starts[pos] < c.starts[pos]) return false;
    }
    return true;
  }
  for (const r of at.rows()) {
    if (image && r.extension !== 0) continue;
    rows.push({ key: r.key, starts: strings(r.starts), exponents: strings(r.exponents),
      weight: strings(r.torusWeight), scalarWeight: String(r.scalarWeight), extension: r.extension,
      degree: String(r.degree) });
  }
  for (const c of at.classes()) {
    if (image && !minimal(c)) continue;
    const h = image ? BigInt(c.family.profile.order) : 1n;
    const d = image ? BigInt(determinantIndex) : 1n;
    columns.push({ key: c.key, starts: strings(c.starts), exponents: strings(c.exponents),
      scalar: String(c.scalar), torus: strings(c.torus),
      centralizer: String(c.centralizerOrder * h / d), size: String(c.classSize / h) });
  }
  for (const [items, page] of [[rows, selector.characters], [columns, selector.classes]]) {
    const families = page({ limit: 500 });
    assert.equal(families.nextOffset, null);
    assert.equal(items.length, new Set(items.map(x => x.key)).size);
    assert.equal(items.length, families.items.reduce((n, f) => n + Number(selector.multiplicity(f.id, q)), 0));
  }
  console.log(kind, dimension, q, rows.length, columns.length);
  return { request, q, rows, columns };
}

const cases = [
  ...['sl', 'psl', 'pgl'].map(kind => sample(kind, 3, 4)),
  ...['su', 'psu', 'pgu'].map(kind => sample(kind, 3, 2)),
  sample('psl', 3, 7), sample('psu', 3, 5),
  ...['linear', 'unitary'].flatMap(form => [
    sample('type-a', 4, 3, { form, kernelOrder: 2 }),
    sample('type-a', 2, 3, { form, kernelOrder: 2, kernelCoordinates: [1, 1], frobenius: [[0, 1], [1, 0]] }),
  ]),
  sample('type-a', 2, 2, { form: 'unitary', kernelOrder: 2, kernelCoordinates: [1, 0], frobenius: [[0, -1], [1, 0]] }),
  sample('type-a', 1, 5, { form: 'unitary', kernelOrder: 1, frobenius: [[1, 0], [0, -1]] }),
  sample('type-a', 1, 3, { form: 'linear', kernelOrder: 1, frobenius: [[1, 3], [0, -1]] }),
];
const file = new URL('../../tests/Chevie.Tests/Fixtures/determinant-representatives.json', import.meta.url);
writeFileSync(file, '[\n' + cases.map(({ rows, columns, ...info }) =>
  JSON.stringify(info).slice(0, -1) + ',"rows":[\n' + rows.map(r => JSON.stringify(r)).join(',\n')
  + '\n],"columns":[\n' + columns.map(c => JSON.stringify(c)).join(',\n') + '\n]}').join(',\n') + '\n]\n');
