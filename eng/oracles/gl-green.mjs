import assert from 'node:assert/strict';
import { generate } from './type-a-green.mjs';
import { oracle, unipotentValues } from './ts-reference.mjs';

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

function checkSplitTable(rowKey, valueKey) {
  return ({ n, rowPartitions, columnPartitions, values, classSizes }) => {
    if (n < 2 || n > 9) return;
    const reference = oracles.find(c => c.dimension === n);
    assert.deepEqual(rowPartitions, reference[rowKey]);
    assert.deepEqual(columnPartitions, reference.classPartitions);
    assert.deepEqual(values, reference[valueKey].map(row => row.map(fromOracle)));
    assert.deepEqual(classSizes, reference.classSizes.map(fromOracle));
  };
}

generate('gl', 'gl-green.json', checkSplitTable('torusPartitions', 'green'));
generate('gl', 'gl-unipotent.json', checkSplitTable('characterPartitions', 'unipotent'), unipotentValues);
