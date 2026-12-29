// Exact SO(q)/{±I} selector fixtures from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/pso-image.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import { generateImage } from './isometry-image-data.mjs';

const revision = '757b97acffbc8475539b0c9904ef0e317461a08c';
const output = new URL('../../tests/Chevie.Tests/Fixtures/pso-image.json', import.meta.url);
await generateImage(revision, 'SO', output, ({rank, rows, columns, add, viable}) => {
  // Cover all rank-two rows, and each kind of ordered mark in higher rank.
  const seen = new Set();
  for (const [i, row] of rows.entries()) {
    const d = row.domain;
    const shape = [d.orientation, d.constituent, d.spinorTwist, d.slots[0]?.sign, d.slots[0]?.quadratic].join('/');
    if (rank > 2 && seen.has(shape) && d.positive?.rank !== 4) continue;
    seen.add(shape);
    const compatible = columns.map((_, j) => j).filter(j => viable(i, j));
    add(i, compatible.length ? compatible[(5 * i + 3) % compatible.length] : i % columns.length);
    add(i, columns.findIndex(c => c.domain.slots.length === d.slots.length &&
      d.slots.every((s, k) => s.degree === c.domain.slots[k].degree && s.sign === c.domain.slots[k].sign)));
    if (d.constituent || d.positive?.rank === 4) {
      for (const [j, c] of columns.entries()) {
        const p = c.domain;
        if (p.plusOne?.rank === 2 && p.slots.length === d.slots.length &&
            ['2,2(11)', '2,2(2)'].includes(p.plusOne.label) &&
            (!p.minusOne || p.minusOne.rank === 2 && p.minusOne.label === '2,2(2)')) add(i, j);
      }
    }
  }
  for (const [j, c] of columns.entries()) if (c.domain.fused)
    add(rows.findIndex(r => r.domain.positive?.rank === rank), j);
});
