// Encode the signed determinant arguments of GU and PGU in reference order.
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';

// Preserve the reference tree, including inverses inside a restricted norm.
export function powers(argument) {
  if (argument.kind === 'constant') {
    assert.equal(argument.value, 1);
    return [];
  }
  const factors = argument.kind === 'product' ? argument.factors : [argument];
  return factors.map(node => {
    const exponent = node.kind === 'power' ? node.exponent : 1;
    if (node.kind === 'power') node = node.value;
    const frobeniusPower = node.kind === 'frobenius' ? node.power : 0;
    if (node.kind === 'frobenius') node = node.value;
    const fieldDegree = node.kind === 'norm' ? node.fromDegree : node.degree;
    const normDegree = node.kind === 'norm' ? node.toDegree : node.degree;
    let inverseConjugatePower = 0;
    if (node.kind === 'norm') {
      node = node.value;
      if (node.kind === 'power') {
        assert.equal(node.exponent, -1);
        assert.equal(node.value.kind, 'frobenius');
        inverseConjugatePower = node.value.power;
        assert.equal(inverseConjugatePower % 2, 1);
        node = node.value.value;
      }
    }
    assert.equal(node.kind, 'eigenvalue');
    assert.equal(node.degree, fieldDegree);
    return { orbit: node.name, fieldDegree, normDegree, inverseConjugatePower, frobeniusPower, exponent };
  });
}

export function unitaryTerms(expression) {
  return expression.terms.map(t => ({
    coefficient: coefficients(t.coefficient), arguments: t.theta.argument.map(powers),
  }));
}
