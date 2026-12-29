// Exact O(q)/{±I} selector fixtures from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/po-image.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import { generateImage } from './isometry-image-data.mjs';

const revision = 'c2b5e0797f0fb11f37b659d092ad4627fbb89b21';
const output = new URL('../../tests/Chevie.Tests/Fixtures/po-image.json', import.meta.url);
await generateImage(revision, 'O', output, ({rank, rows, columns, add, viable}) => {
  // Exercise both components for every rank-two row. Higher ranks sample
  // signed extensions, inductions, determinant parities and ordered symbols.
  const seen = new Set();
  for (const [i, {domain: d}] of rows.entries()) {
    const shape = [d.extension, d.constituent, d.spinorTwist, d.slots[0]?.sign, d.slots[0]?.quadratic].join('/');
    if (rank > 2 && seen.has(shape) && d.positive?.rank !== 4) continue;
    seen.add(shape);
    for (const component of [1, -1]) {
      const available = columns.map((_, j) => j).filter(j =>
        columns[j].domain.component === component && viable(i, j));
      if (available.length) add(i, available[(3 * i + 1) % available.length]);
      add(i, columns.findIndex(({domain: c}) => c.component === component &&
        c.slots.length === d.slots.length &&
        d.slots.every((s, k) => s.degree === c.slots[k].degree && s.sign === c.slots[k].sign)));
    }
    if (d.positive?.rank === 4) {
      for (const [j, {domain: c}] of columns.entries())
        if (c.plusOne?.rank === 2 && c.minusOne?.rank === 2 &&
            [c.plusOne, c.minusOne].every(b => ['2,2(11)', '2,2(2)'].includes(b.label))) add(i, j);
    }
  }
  // Retain both signs on the same reversing lift and both scalar orders.
  for (const [j, {domain: c}] of columns.entries()) {
    if (rank > 2 && c.scalarOrder === 1 && !c.fused) continue;
    for (const sign of [1, -1]) add(rows.findIndex(({domain: d}) =>
      d.extension === sign && !d.slots.length && d.positive?.rank === rank), j);
  }
});
