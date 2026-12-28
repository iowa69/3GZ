#!/usr/bin/env node
// cli.mjs - 3GZ without a browser. For tests and for large jobs. See docs/CONTRACT.md.
import { openSync, readSync, statSync, writeFileSync, existsSync } from 'node:fs';
import { basename, dirname, resolve } from 'node:path';
import { engineCode } from './sources.mjs';

const names = ['compareGenomes', 'InputError', 'variantsTsv', 'blocksTsv', 'segmentsTsv'];
const engine = new Function(`'use strict';\n${engineCode()}\nreturn { ${names.join(', ')} };`)();

function save(path, text) {
  try { writeFileSync(path, text); }
  catch (error) { throw new engine.InputError(`${path}: this file cannot be written (${{ EACCES: 'no permission', EPERM: 'no permission', EROFS: 'the disk is read-only', EISDIR: 'it is a folder', ENOSPC: 'the disk is full' }[error.code] || error.code}).`); }
}

function fileSource(path) {
  if (!existsSync(path) || !statSync(path).isFile()) throw new engine.InputError(`${basename(String(path))}: this file does not exist.`);
  const handle = openSync(path, 'r'), size = statSync(path).size;
  return { name: basename(path), size, read: async (from, to) => { const b = Buffer.alloc(to - from); return new Uint8Array(b.buffer, b.byteOffset, readSync(handle, b, 0, to - from, from)); } };
}

try {
  const fasta = [], reads = { a: [], b: [], c: [] }, out = {}, args = process.argv.slice(2);
  while (args.length) {
    const arg = args.shift(), m = /^--(reads-([abc])|json|tsv|html|quiet)$/.exec(arg);
    if (m && arg !== '--quiet' && (!args.length || args[0].startsWith('--'))) throw new engine.InputError(`${arg}: a file name must follow this option.`);
    if (m && m[2]) reads[m[2]].push(args.shift()); else if (arg === '--quiet') out.quiet = true; else if (m) out[m[1]] = args.shift();
    else if (arg.startsWith('--')) throw new engine.InputError(`${arg}: this option does not exist.`);
    else fasta.push(arg);
  }
  if (fasta.length < 2 && Object.values(reads).some(r => r.length)) throw new engine.InputError('Reads (FASTQ) alone are not enough. Please give two assembled genomes (FASTA) first. Reads are optional extra evidence.');
  for (const [i, letter] of [...'abc'].entries()) {
    if (reads[letter].length && i >= fasta.length) throw new engine.InputError(`--reads-${letter}: there is no genome ${letter.toUpperCase()}. You gave ${fasta.length} assemblies.`);
    if (new Set(reads[letter].map(path => resolve(path))).size < reads[letter].length) throw new engine.InputError(`--reads-${letter}: the same reads file is given twice. This would double the depth.`);
  }
  for (const path of [out.json, out.html, out.tsv]) if (path && !existsSync(dirname(path))) throw new engine.InputError(`${dirname(path)}: this output folder does not exist.`);
  const inputs = fasta.map((path, i) => ({ fasta: fileSource(path), reads: (reads['abc'[i]] || []).map(fileSource) }));
  const { results, detail } = await engine.compareGenomes(inputs);
  for (const w of results.warnings) process.stderr.write(`WARNING ${w.text}\n`);
  if (out.json) save(out.json, JSON.stringify(results, null, 1));
  if (out.tsv) for (const [kind, make] of [['variants', engine.variantsTsv], ['blocks', engine.blocksTsv], ['segments', engine.segmentsTsv]]) {
    // Genomes that are too different get no SNP list, in the same way as in the report.
    const parts = Object.entries(detail.pairs).map(([name, p]) => make(name, kind === 'variants' && results.pairs[name].mode === 'proteins' ? { ...p, variants: [] } : p, ...[...name].map(l => detail.genomes['ABC'.indexOf(l)])));
    save(`${out.tsv}.${kind}.tsv`, parts[0] + parts.slice(1).map(t => t.slice(t.indexOf('\n') + 1)).join(''));
  }
  if (out.html) { const { makeReport } = await import('./build.mjs'); save(out.html, makeReport(results, detail)); }
  if (!out.quiet) for (const p of Object.values(results.pairs))
    console.log(`${p.first}${p.second} ${p.mode}: ANI ${p.ani === null ? 'not reported' : p.ani.toFixed(4)}, aligned ${(100 * p.afA).toFixed(2)}% / ${(100 * p.afB).toFixed(2)}%, SNPs ${p.snps ?? '-'}, insertions ${p.ins ?? '-'}, deletions ${p.del ?? '-'}, AAI ${p.aai === null ? '-' : p.aai.toFixed(2)}`);
  if (!out.quiet) console.log(`digest ${results.digest}`);
} catch (error) {
  if (!(error instanceof engine.InputError)) throw error;
  process.stderr.write(`ERROR ${error.message}\n`);
  process.exitCode = 2;
}
