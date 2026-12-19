import assert from 'node:assert/strict';
import { generate, oracle } from './type-a-green.mjs';

const oracles = ['type-a', 'type-a-higher'].flatMap(name => {
  const { source, cases } = oracle(name);
  assert.equal(source.revision, '00aacd4d90da277a3ea1567802c254d94c052cc9');
  return cases.filter(c => c.family === 'gl' && c.fieldSize === 'symbolic');
});

function fromOracle(terms) {
  const result = Array((terms.at(-1)?.[0] ?? -1) + 1).fill('0');
  for (const [degree, a, b] of terms) {
    assert.equal(b, '0');
    result[degree] = a;
  }
  return result;
}

generate('gl', 'gl-green.json', ({ n, rowPartitions, columnPartitions, values, classSizes }) => {
  if (n >= 2 && n <= 9) {
    const oracle = oracles.find(c => c.dimension === n);
    assert.deepEqual(rowPartitions, oracle.torusPartitions);
    assert.deepEqual(columnPartitions, oracle.classPartitions);
    assert.deepEqual(values, oracle.green.map(row => row.map(fromOracle)));
    assert.deepEqual(classSizes, oracle.classSizes.map(fromOracle));
  }
});
