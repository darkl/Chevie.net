// Exact vector and finite-image term decoding (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { power } from './sp-character-data.mjs';

export function polynomial(p) {
  const result = [];
  for (const t of p.terms) {
    assert.equal(t.twicePower % 2, 0); assert.equal(t.coefficient.order, 1);
    while (result.length < t.twicePower / 2) result.push('0');
    result.push(t.coefficient.coefficients[0]);
  }
  return result;
}
function formalPower(node) {
  if (node.kind === 'frobenius' && node.value.kind === 'norm')
    return { ...power(node.value), frobenius: node.power };
  if (node.kind === 'power' && node.value.kind === 'frobenius' && node.value.value.kind === 'norm')
    return { ...formalPower(node.value), exponent: node.exponent };
  return power(node);
}
export function terms(value) {
  assert.equal(value.kind, 'generic');
  return { nextOffset: value.terms.nextOffset, items: value.terms.items.map(t => ({
    coefficient: polynomial(t.coefficient),
    arguments: t.phase.arguments.map(x => (x.kind === 'product' ? x.factors : [x]).map(formalPower)),
    powers: t.phase.powers.map(p => ({ orbit: p.argument.name, exponent: polynomial(p.exponent) })),
  })) };
}
