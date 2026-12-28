// Even SO class labels and determinant-one transport (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { power } from './sp-character-data.mjs';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(),
  'f0307aafd07d9ff70b222ccb907dde8567c356fb');
const a = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const { multiply, integerInverse } = await import(pathToFileURL(resolve(cwd, 'dist/algebra/Matrix.js')));
const { torusImageCycles } = await import(pathToFileURL(resolve(cwd,
  'dist/unipotent/class-functions/symbolic/signed-cycles/SignedCycleMatching.js')));
const { evenOrthogonalFrame } = await import(pathToFileURL(resolve(cwd,
  'dist/unipotent/class-functions/symbolic/signed-cycles/SignedCycleFrame.js')));
const polynomial = p => Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
function marks(primary, q) {
  const result = {}, used = new Set();
  for (const [i, p] of primary.entries()) {
    const m = BigInt(q) ** BigInt(p.degree) - BigInt(p.sign);
    let found = false;
    for (let k = 1n; k < m; k++) {
      let v = k;
      const orbit = new Set();
      for (let j = 0; j < p.degree; j++) {
        orbit.add(String(new a.Rational(v, m)));
        orbit.add(String(new a.Rational((m - v) % m, m)));
        v = v * BigInt(q) % m;
      }
      if (orbit.size !== 2 * p.degree || [...orbit].some(x => used.has(x))) continue;
      for (const x of orbit) used.add(x);
      result['x' + (i + 1)] = String(new a.Rational(k, m));
      found = true; break;
    }
    if (!found) return;
  }
  return result;
}
const catalogs = [];
for (const rank of [2, 3, 4]) for (const witt of [1, -1]) {
  const G = a.rootdatum(witt === 1 ? 'so' : 'so-', 2 * rank);
  const rootOrder = evenOrthogonalFrame(witt === 1 ? G : G.W).rootOrder;
  const c = a.evenOrthogonalClassTypes(G, { scope: 'all' });
  const all = [...c.classTypes];
  const entries = all.map(info => ({
    name: info.name, orthogonalName: info.orthogonalName, profile: info.profile,
    labels: info.connectedLabels, component: String(info.componentGroupOrder),
    stabilizer: String(info.componentStabilizerOrder), semisimple: info.isSemisimple,
    multiplicity: polynomial(info.classMultiplicity), connected: polynomial(info.connectedOrderPolynomial),
    centralizer: polynomial(info.centralizerOrderPolynomial),
    counts: [3, 5, 9].map(q => String(info.classMultiplicity.evaluate(q).toBigInt())),
  }));
  const cases = [];
  for (const [index, info] of all.entries()) {
    // All low-rank profiles. In D4 retain the intrinsically marked fixed pairs and a sparse mixed sample.
    if (rank === 4 && index % 29 && !info.plusOne?.partition.every(n => n % 2 === 0) &&
      !info.minusOne?.partition.every(n => n % 2 === 0)) continue;
    for (const t of a.twistings(G, [])) {
      const nativeWord = t.twistWord;
      // Bind the caller's native roots to the D fork before storing C# words.
      const word = nativeWord.map(i => rootOrder.indexOf(i));
      assert.ok(word.every(i => i >= 0));
      const f = c.expression(nativeWord, info.profile);
      const matrix = multiply(multiply(f.weightFrame, f.torus.F), integerInverse(f.weightFrame));
      const image = matrix.map(row => { const i = row.findIndex(x => x !== 0); return (i + 1) * row[i]; });
      const cycles = torusImageCycles(image);
      const terms = f.terms.map(term => ({
        coefficient: polynomial(term.coefficient),
        arguments: term.theta.argument.map(power),
      }));
      const values = [];
      for (const q of rank === 4 ? [3] : [3, 5]) {
        const eigenvalues = marks(info.profile.primary, q);
        if (!eigenvalues) continue;
        const character = cycles.map((_, i) => i + 1);
        const value = f.specialize({ fieldSize: q, eigenvalues: Object.fromEntries(Object.entries(eigenvalues).map(([k, v]) => [k, new a.Rational(...v.split("/").map(BigInt))])), character });
        values.push({ fieldSize: q, eigenvalues, character, value: value.value.toJSON() });
      }
      cases.push({ index, word, nativeWord, image, cycles, terms, values });
    }
  }
  catalogs.push({ dimension: 2 * rank, witt, entries, cases });
  console.log('SO', 2 * rank, witt, entries.length, 'classes,', cases.length, 'torus sums');
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-even-orientation.json', import.meta.url),
  '[\n' + catalogs.map(c => JSON.stringify(c).replaceAll('{"name":', '\n{"name":').replaceAll('{"index":', '\n{"index":')).join(',\n') + '\n]\n');
