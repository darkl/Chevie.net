// Generate from the built public TsChevie API. See PROVENANCE.md for licenses.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = resolve(process.argv[2]);
const revision = 'b571793bf14802032bca49727c4fa7492c8331e7';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
export const { greenTable, unipotentValues, rootdatum, unipotentClasses } = await import(pathToFileURL(resolve(root, 'dist/index.js')));

export function oracle(name) {
  return JSON.parse(readFileSync(resolve(root, 'test/fixtures/oracles', name + '.json'), 'utf8'));
}
