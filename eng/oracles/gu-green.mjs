import assert from 'node:assert/strict';
import { generate, oracle } from './type-a-green.mjs';

const { source, cases } = oracle('unitary-values');
assert.equal(source.revision, 'a0a6890387c924be4e12cf6857c9ede87456be10');
const unitary = cases.filter(c => c.family === 'u');
assert.equal(unitary.length, 20);

// Chevie.jl uses v = sqrt(q) and a cyclotomic basis. GU entries have only
// even powers of v and integral coefficients in the first basis coordinate.
function fromOracle(terms) {
  const result = [];
  for (const [power, [coefficient, ...rest]] of terms) {
    assert(power >= 0 && power % 2 === 0);
    assert(rest.every(c => c === '0'));
    assert.match(coefficient, /^-?\d+$/);
    while (result.length < power / 2) result.push('0');
    assert.equal(result.length, power / 2);
    result.push(coefficient);
  }
  return result;
}

generate('u', 'gu-green.json', table => {
  for (const c of unitary.filter(c => c.dimension === table.n)) {
    assert.deepEqual(table.rowNames, c.greenRowNames);
    assert.deepEqual(table.columnNames, c.columnNames);
    assert.deepEqual(table.rowPartitions, c.greenPartitions);
    assert.deepEqual(table.columnPartitions, c.geometricClasses.map(cl => cl.partition));
    assert.deepEqual(table.classSizes, c.classSizes.map(fromOracle));
    assert.deepEqual(table.values, c.green.map(row => row.map(fromOracle)));
  }
});
