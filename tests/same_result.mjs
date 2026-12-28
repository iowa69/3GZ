#!/usr/bin/env node
// same_result.mjs - runs the engine on the example and on the small files with reads, and compares the result
// checksums with tests/expected.json. The same numbers must come out on every computer.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
const at = path => fileURLToPath(new URL('../' + path, import.meta.url));
const expected = JSON.parse(readFileSync(at('tests/expected.json'), 'utf8')), t = name => at('tests/browser/' + name);
const cases = {
  reads: [t('a.fna'), t('b.fna'), '--reads-a', t('a.fastq.gz'), '--reads-b', t('b.fastq.gz')],
  example: ['Bsubtilis_168', 'Bsubtilis_168_second_assembly', 'Bsubtilis_natto_BEST195'].map(n => at(`examples/${n}.fna.gz`)),
};
let failed = 0;
for (const [name, files] of Object.entries(cases)) {
  const digest = /digest (\w+)/.exec(execFileSync(process.execPath, [at('cli.mjs'), ...files], { encoding: 'utf8' }))[1], good = digest === expected[name];
  if (!good) failed++;
  console.log(`${good ? 'PASS' : 'FAIL'}  ${name}: ${digest}${good ? '' : `, expected ${expected[name]}`}  (${process.platform} ${process.arch}, Node.js ${process.version})`);
}
process.exit(failed ? 1 : 0);
