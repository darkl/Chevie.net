// Encode exact GL and PGL reference polynomials and ordered norm arguments.
import assert from 'node:assert/strict';

export function coefficients(p) {
  if (p.isZero) return [];
  assert(p.valuation >= 0);
  return Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
}

// Keep the API's factor order. A missing norm is the identity on the source field.
function powers(argument) {
  const factors = argument.kind === 'product' ? argument.factors : [argument];
  return factors.map(node => {
    const exponent = node.kind === 'power' ? node.exponent : 1;
    if (node.kind === 'power') node = node.value;
    const frobeniusPower = node.kind === 'frobenius' ? node.power : 0;
    if (node.kind === 'frobenius') node = node.value;
    const normDegree = node.kind === 'norm' ? node.toDegree : node.degree;
    if (node.kind === 'norm') {
      assert.equal(node.fromDegree, node.value.degree);
      node = node.value;
    }
    assert.equal(node.kind, 'eigenvalue');
    return { orbit: node.name, orbitDegree: node.degree, normDegree, frobeniusPower, exponent };
  });
}

export function characterTerms(expression) {
  return expression.terms.map(t => ({
    coefficient: coefficients(t.coefficient), arguments: t.theta.argument.map(powers),
  }));
}
