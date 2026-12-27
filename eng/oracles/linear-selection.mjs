// Capture the public TsChevie selector's family order and symbolic terms (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { powers } from './gu-character-data.mjs';

const cwd = resolve(process.argv[2]);
const revision = 'b4758da8c762c2bf8af754dcc20051fb264cf060';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector } = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));

// GL and GU have integral powers of q and rational coefficients in every selector polynomial.
function polynomial(p) {
  const result = [];
  for (const { twicePower, coefficient } of p.terms) {
    assert.equal(coefficient.order, 1);
    assert.equal(twicePower % 2, 0);
    assert(twicePower / 2 >= result.length);
    while (result.length < twicePower / 2) result.push('0');
    result.push(coefficient.coefficients[0]);
  }
  return result;
}

const fixtures = [];
for (const kind of ['gl', 'gu']) {
  for (const [dimension, pairs] of [
    [1, [[0, 0]]],
    [2, [[0, 0], [0, 3], [3, 3], [3, 1]]],
    [4, [[3, 10], [10, 3], [19, 21], [20, 18], [15, 10], [7, 7]]],
  ]) {
    const picker = ordinaryCharacterSelector({ kind, dimension });
    const rows = picker.characters(), columns = picker.classes();
    assert.equal(rows.nextOffset, null);
    assert.equal(columns.nextOffset, null);
    const families = rows.items.map((r, i) => {
      const c = columns.items[i];
      assert.deepEqual(r.domain, c.domain);
      assert.equal(r.label, c.label);
      assert.deepEqual(r.capacities, c.capacities);
      assert.deepEqual(r.multiplicity, c.multiplicity);
      return {
        characterId: r.id, classId: c.id, label: r.label,
        degree: polynomial(r.degree), centralizer: polynomial(c.centralizerOrder),
        multiplicity: polynomial(r.multiplicity),
        capacities: r.capacities.map(({ degree, required, available }) =>
          ({ degree, required, available: polynomial(available) })),
        slots: r.domain.slots.map((s, j) => {
          const x = c.inputs[j], k = r.inputs[j];
          return { ...s, character: k.name, modulus: polynomial(k.modulus),
            orbit: x.name, fieldDegree: x.element.field.degree,
            normToDegree: x.element.constraints[0]?.toDegree ?? null };
        }),
      };
    });
    const examples = pairs.map(([row, column]) => {
      const { value } = picker.expression({
        characterId: families[row].characterId, classId: families[column].classId,
      });
      assert.equal(value.kind, 'generic');
      assert.equal(value.terms.nextOffset, null);
      const terms = value.terms.items.map(({ coefficient, phase }) => {
        assert.equal(phase.kind, 'eigenvalues');
        assert.deepEqual(phase.powers, []);
        return { coefficient: polynomial(coefficient), arguments: phase.arguments.map(powers) };
      });
      return { row, column, terms };
    });
    fixtures.push({ kind, dimension, families, examples });
  }
}
const file = new URL('../../tests/Chevie.Tests/Fixtures/linear-selection.json', import.meta.url);
writeFileSync(file, '[\n' + fixtures.map(f =>
  '{"kind":"' + f.kind + '","dimension":' + f.dimension + ',"families":[\n' +
  f.families.map(x => JSON.stringify(x)).join(',\n') + '\n],"examples":[\n' +
  f.examples.map(x => JSON.stringify(x)).join(',\n') + '\n]}').join(',\n') + '\n]\n');
