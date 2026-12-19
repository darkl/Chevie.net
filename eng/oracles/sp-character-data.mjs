import assert from 'node:assert/strict';

// Keep a reciprocal inside a norm distinct from a negative outer exponent.
export function power(node) {
  const result = { exponent: 1 };
  if (node.kind === 'power') {
    result.exponent = node.exponent;
    node = node.value;
  }
  if (node.kind === 'norm') {
    result.from = node.fromDegree;
    result.to = node.toDegree;
    node = node.value;
    if (node.kind === 'power') {
      assert.equal(node.exponent, -1);
      result.inverted = true;
      node = node.value;
    }
  }
  if (node.kind === 'constant') return { ...result, root: node.value, fieldDegree: 1 };
  if (node.kind === 'frobenius') {
    result.frobenius = node.power;
    node = node.value;
  }
  assert.equal(node.kind, 'eigenvalue');
  return { ...result, orbit: node.name, fieldDegree: node.degree };
}
