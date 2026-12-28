// Formal marked points and exact message decoding for PGSp fixtures (MIT, PROVENANCE.md).
import assert from 'node:assert/strict';

export function polynomial({ terms }) {
  const out = ['0'];
  for (const { twicePower, coefficient } of terms) {
    assert.equal(twicePower % 2, 0); assert.equal(coefficient.order, 1);
    assert.equal(coefficient.coefficients.length, 1);
    while (out.length <= twicePower / 2) out.push('0');
    out[twicePower / 2] = coefficient.coefficients[0];
  }
  return out;
}
export function terms(value) {
  assert.equal(value.kind, 'generic');
  return { nextOffset: value.terms.nextOffset, items: value.terms.items.map(t => ({
    coefficient: polynomial(t.coefficient), arguments: t.phase.arguments,
    powers: t.phase.powers.map(p => ({ argument: p.argument, exponent: polynomial(p.exponent) })),
    multiplier: { ...t.phase.multiplier, constant: polynomial(t.phase.multiplier.constant) }
  })) };
}
// Search small formal exponent labels; no finite-field coordinates or logarithms are computed.
export function marked(a, column, row, q, { fixedMultiplier = false } = {}) {
  const R = (n, d = 1n) => new a.Rational(BigInt(n), BigInt(d));
  const parse = x => new a.Rational(...x.split('/').map(BigInt));
  const mod = x => R((x.numerator % x.denominator + x.denominator) % x.denominator, x.denominator);
  const used = new Set(), digits = [];
  for (const s of row.domain.slots) {
    const m = BigInt(q) ** BigInt(s.degree) - BigInt(s.sign);
    let found;
    for (let k = 1n; k < m; k++) {
      if ((k % 2n === 0n) !== (s.quadratic === 1)) continue;
      const orbit = new Set();
      for (let j = 0; j < s.degree; j++) {
        const x = mod(R(k * BigInt(q) ** BigInt(j), m));
        orbit.add(String(x)); orbit.add(String(mod(x.neg())));
      }
      if (orbit.size === 2 * s.degree && [...orbit].every(x => !used.has(x))) {
        found = k; for (const x of orbit) used.add(x); break;
      }
    }
    if (found === undefined) return;
    digits.push(String(found));
  }
  const mu = column.domain.multiplierSquareClass === 'square' ? R(0) : R(1, q - 1);
  const values = fixedMultiplier ? {} : { mu: String(mu) }, occupied = new Map();
  if (!fixedMultiplier && column.domain.selfDual.length) values.rho = String(mu.div(2));
  for (const block of column.domain.selfDual) {
    const first = mu.div(2).add(block.root === 'minus' ? R(1, 2) : 0);
    occupied.set(String(mod(first)), block.unipotentLabel);
    if (block.root === 'exchanged') occupied.set(String(mod(first.add(R(1, 2)))), block.unipotentLabel);
  }
  const slots = column.domain.slots, points = new Map();
  function visit(index) {
    if (index === slots.length) {
      let fixed = column.domain.selfDualFixed;
      for (const [x, partition] of points)
        if (points.get(String(mod(parse(x).add(R(1, 2))))) !== partition) fixed = false;
      // Rooted rational invariance is already the catalog's joint selfDualFixed flag.
      return fixed === (column.domain.scalarOrder === 2);
    }
    const s = slots[index], base = BigInt(q) ** BigInt(s.degree);
    const maximum = s.sign === 1 ? Number(base - 1n) : Number(base + 1n);
    const limit = Math.min(maximum, q * q + 10);
    for (let k = 0; k < limit; k++) {
      const first = s.sign === 1 ? R(k, base - 1n) : mu.add(k).div(base + 1n);
      const orbit = [];
      for (let j = 0; j < s.degree; j++) {
        const x = mod(first.mul(BigInt(q) ** BigInt(j)));
        orbit.push(String(x), String(mod(mu.sub(x))));
      }
      if (new Set(orbit).size !== 2 * s.degree || orbit.some(x => points.has(x) || occupied.has(x))) continue;
      for (const x of orbit) points.set(x, s.partition.join(','));
      values['x' + (index + 1)] = String(mod(first));
      if (visit(index + 1)) return true;
      for (const x of orbit) points.delete(x);
    }
    return false;
  }
  if (!visit(0)) return;
  return { fieldSize: String(q), character: digits, eigenvalues: values };
}
