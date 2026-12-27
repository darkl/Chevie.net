// Exact determinant projectors and marked phase specializations from TsChevie.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { powers } from './gu-character-data.mjs';

const cwd = resolve(process.argv[2]);
const revision = '95dd2601088979c4521cb63c4d5c9a54b5f5b671';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector, intermediateTypeACatalog, Rational } =
  await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const { polynomial } = await import(pathToFileURL(resolve(cwd, 'dist/unipotent/class-functions/selection/Exact.js')));
const examples = [];
const slot = (partition, degree = 1, residue = 0) => ({ degree, partition: [partition], residue });
const profile = (order, ...parts) => ({ order, primary: parts.map(p => typeof p === 'number' ? slot(p) : p) });
const point = (fieldSize, character, classCoordinates, central) => ({ fieldSize, character, classCoordinates, central });
const fraction = x => new Rational(...x.split('/').map(BigInt));

function catalog(group) {
  const { kind, dimension, fieldIndex } = group;
  const form = group.form ?? (kind.endsWith('u') ? 'unitary' : 'linear');
  const image = kind === 'psl' || kind === 'psu';
  const picker = ordinaryCharacterSelector(group);
  const kernelOrder = group.kernelOrder ?? (['pgl', 'pgu'].includes(kind) ? dimension : 1);
  const branch = intermediateTypeACatalog(dimension, form, {
    kernelOrder, kernelCoordinates: group.kernelCoordinates?.map(BigInt), frobenius: group.frobenius,
  }).branch(fieldIndex);
  const rows = picker.characters({ limit: 1200 }).items;
  const columns = picker.classes({ limit: 1200 }).items;
  function select(items, { order, primary }, matches) {
    const selected = items.filter(({ domain, marks }) => domain.order === order &&
      domain.slots.length === primary.length && domain.slots.every((s, i) =>
        s.degree === primary[i].degree && s.residue === primary[i].residue &&
        s.partition.join() === primary[i].partition.join()) && matches(marks[0]));
    assert.equal(selected.length, 1, JSON.stringify({ group, order, primary }));
    return selected[0].id;
  }

  return (row, column, points, { index = 0, obstruction = 0, labelPower = 0,
    originPower = 0, additiveCharacterSquareClass = 1 } = {}) => {
    const matchRow = m => m.index === index;
    const matchClass = m => m.obstruction === obstruction && m.labelPower === labelPower;
    const characterId = select(rows, row, matchRow);
    const classId = select(columns, column, matchClass);
    const marks = { originPower, additiveCharacterSquareClass };
    const pair = { characterId, classId, determinant: marks };
    const { value, determinant, degree } = picker.expression(pair, { limit: 10000 });
    const native = [...branch.rowFamilies(row)].find(matchRow).expression(
      [...branch.classFamilies(column)].find(matchClass), marks);
    const cases = (value.kind === 'generic' ? [value] : value.branches).map(({ condition, terms }) => {
      assert.equal(terms.nextOffset, null);
      return { condition, terms: terms.items.map(({ coefficient, phase }) => ({
        coefficient: coefficient.terms, order: phase.order, coordinates: phase.coordinates,
        arguments: phase.arguments.map(powers),
      })) };
    });
    const values = points.map(p => {
      const { fieldSize, character, classCoordinates, central } = p;
      const resolved = native.polynomialValue(fieldSize,
        { starts: character, extension: image ? 0 : central?.extension, torusWeight: central?.weight },
        { starts: classCoordinates, torus: central?.torus?.map(fraction) });
      return { ...p, polynomial: polynomial(resolved).terms, value: picker.specialize(pair, p) };
    });
    examples.push({ group, characterId, classId, degree: degree.terms,
      origin: determinant.originPower, ...marks, scalarModulus: determinant.scalarModulus.terms,
      scalarCoefficients: determinant.scalarCoefficients, scalarDiscrepancy: determinant.scalarDiscrepancy.terms,
      classCoefficients: determinant.primaries.map(p => p.partition.reduce((a, b) => a + b, 0)),
      cases, values });
  };
}

const quadratic = profile(2, 1), regular = profile(1, 2);
for (const [kind, fieldIndex, x, y] of [['sl', 2, 0, 12], ['psu', 4, 2, 14]]) {
  const add = catalog({ kind, dimension: 2, fieldIndex });
  const points = [point(3, [x], [0]), point(27, [y], [0])];
  add(quadratic, regular, points);
  add(quadratic, regular, points, { additiveCharacterSquareClass: -1 });
  add(quadratic, regular, points, { index: 1, labelPower: 1, originPower: -1 });
}
catalog({ kind: 'sl', dimension: 2, fieldIndex: 4 })(quadratic, regular,
  [point(5, [2], [0]), point(9, [4], [0]), point(25, [12], [0]), point(81, [40], [0])]);

for (const [form, special, image, adjoint, step] of [
  ['linear', 'sl', 'psl', 'pgl', 1], ['unitary', 'su', 'psu', 'pgu', -1],
]) {
  for (const kind of [special, image]) {
    const add = catalog({ kind, dimension: 3, fieldIndex: 3 });
    const points = [point(3 + step, [0], [0])];
    add(profile(3, 1), profile(1, 3), points);
    add(profile(3, 1), profile(1, 3), points, { index: 2, labelPower: 1 });
    if (kind === special) add(profile(3, slot(1, 1, 1)), profile(1, 3), [point(3 + step, [1], [0])]);
  }
  const adj = catalog({ kind: adjoint, dimension: 2, fieldIndex: step === 1 ? 2 : 4 });
  if (step === -1) adj(regular, profile(2, slot(1, 1, 1)), [point(3, [0], [3])], { obstruction: 1 });
  else adj(regular, profile(1, slot(1, 2)), [point(3, [0], [1])], { obstruction: 1 });
  const cyclic = catalog({ kind: special, dimension: 4, fieldIndex: 4 });
  cyclic(profile(4, 1), profile(1, 4), [point(4 + step, [0], [0])]);
  cyclic(profile(4, 1), profile(1, 4), [point(4 + step, [0], [0])], { index: 1 });
  cyclic(profile(1, slot(1, 4)), profile(1, slot(1, 4)), [point(4 + step, [1], [4])]);
  cyclic(profile(1, 1, slot(1, 3)), profile(1, slot(1, 2), slot(1, 2)),
    [step === 1 ? point(5, [0, 1], [1, 3]) : point(11, [0, 9], [1, 11])]);
  cyclic(profile(1, 1, slot(1, 3)), profile(1, 1, slot(1, 3)), [point(4 + step, [0, 1], [0, 4])]);

  const quotient = catalog({ kind: 'type-a', dimension: 4, form, kernelOrder: 2, fieldIndex: 4 });
  quotient(profile(4, 1), profile(1, 4), [point(4 + step, [0], [0])], { index: 1 });
  quotient(profile(4, 1), profile(1, 4), [point(4 + step, [0], [0])], { originPower: -1 });
  quotient(profile(1, 1, 3), profile(1, 1, 3),
    [point(4 + step, [0, 2], [0, 2], { extension: 1 })], { obstruction: 1 });
  quotient(profile(2, slot(2, 1, 1)), profile(1, 4), [point(4 + step, [1], [0])]);

  const nonlifting = catalog({ kind: 'type-a', dimension: 6, form, kernelOrder: 2, fieldIndex: 6 });
  nonlifting(profile(3, 1, 1), profile(1, 3, 3),
    [point(18 + step, [3, 15], [0, 1])], { obstruction: 1 });

  const central = catalog({ kind: 'type-a', dimension: 1, form, kernelOrder: 1, fieldIndex: 2, frobenius: [[-1]] });
  central(profile(1, 1), profile(1, 1), [point(3, [0], [0], { weight: [1], torus: ['1/4'] })]);
}
const gl = catalog({ kind: 'type-a', dimension: 2, form: 'linear', kernelOrder: 2, fieldIndex: 2,
  kernelCoordinates: ['1'], frobenius: [[1]] });
gl(regular, profile(1, slot(1, 2)), [point(3, [1], [1], { torus: ['3/4'] })], { obstruction: 1 });
const file = new URL('../../tests/Chevie.Tests/Fixtures/determinant-expressions.json', import.meta.url);
writeFileSync(file, '[\n' + examples.map(x => JSON.stringify(x)).join(',\n') + '\n]\n');
console.log(examples.length, 'expressions,', examples.reduce((n, x) => n + x.values.length, 0), 'points');
