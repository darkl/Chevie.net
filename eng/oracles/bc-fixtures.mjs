// Shared exact fixture encoding for types B and C. See PROVENANCE.md.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';

// Sparse ascending terms in v for odd-characteristic Sp Green entries and q otherwise.
export function terms(p, step) {
  assert(p.valuation >= 0);
  const result = [];
  for (let e = 0; e <= p.degree * step; e++) {
    const value = String(p.coefficient(e / step));
    if (value !== '0') result.push([e, value]);
  }
  return result;
}

export function fromOracle(poly, stride) {
  return poly.map(([e, a, b]) => {
    assert.equal(b, '0');
    assert.equal(e % stride, 0);
    return [e / stride, a];
  });
}

export function save(file, data) {
  const target = new URL('../../tests/Chevie.Tests/Fixtures/' + file, import.meta.url);
  const encoded = data.map(({ values, ...axes }) =>
    JSON.stringify(axes).slice(0, -1) + ',"values":[\n' + values.map(row => JSON.stringify(row)).join(',\n') + '\n]}');
  writeFileSync(target, '[\n' + encoded.join(',\n') + '\n]\n');
}
