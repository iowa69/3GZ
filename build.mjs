#!/usr/bin/env node
// build.mjs - joins the source files into dist/3GZ.html. Nothing is minified or changed, so the
// shipped file can be read, and anyone can build it again and compare the SHA-256.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { pathToFileURL } from 'node:url';
import { engineCode, read } from './sources.mjs';

const REPORT = ['guide', 'explain', 'charts', 'pack', 'report', 'document'];
const reportCode = () => REPORT.map(name => `// ===== src/${name}.js =====\n${read(name + '.js')}`).join('\n').replace('/*ICON_LINKS*/', iconLinks);
const base64 = path => readFileSync(new URL(path, import.meta.url)).toString('base64');
const font = (family, weight, file) => `@font-face { font-family: '${family}'; font-weight: ${weight}; src: url(data:font/woff2;base64,${base64('src/fonts/' + file)}) format('woff2'); }\n`;
// The font licence asks that its text travels with the fonts, so it is inside every report too.
const iconLinks = () => `<link rel="icon" type="image/png" href="data:image/png;base64,${base64('src/icon.png')}"><link rel="icon" type="image/svg+xml" href="data:image/svg+xml;base64,${base64('src/icon.svg')}">`;
const css = () => `/*\n${read('fonts/OFL.txt').replace(/\*\//g, '* /')}\n*/\n` + font('Atkinson Hyperlegible Next', 400, 'a-400-normal.woff2') + font('Atkinson Hyperlegible Next', 700, 'a-700-normal.woff2') + font('Atkinson Hyperlegible Mono', 500, 'm-400.woff2') + read('report.css');

export const version = () => /VERSION = '([^']+)'/.exec(read('config.js'))[1];

export function makeReport(results, detail) {
  const code = engineCode() + '\n' + reportCode();
  return new Function(`${code}\nreturn reportDocument;`)()({ css: css(), engine: engineCode(), report: reportCode() }, results, detail);
}

export function makeApp() {
  const sourceSha = createHash('sha256').update(engineCode() + reportCode() + read('app.js') + read('app.html') + read('app.css') + read('report.css')).digest('hex');
  const card = l => `<div class="card" data-card="${l}"><h2><b class="badge g${l}">${l}</b> Genome ${l}${l === 'C' ? ' (optional)' : ''}</h2>
      <label>Choose assembly (FASTA)<input type="file" data-kind="fasta"></label><p id="fasta-${l}"></p>
      <label>Add reads (FASTQ)<input type="file" data-kind="reads" multiple></label><p id="reads-${l}"></p><button data-clear>Clear</button></div>`;
  const examples = ['Bsubtilis_168.fna.gz', 'Bsubtilis_168_second_assembly.fna.gz', 'Bsubtilis_natto_BEST195.fna.gz']
    .map(name => `<script type="text/plain" data-example="${name}">${base64('examples/' + name)}</script>`).join('\n');
  const parts = { '<!--ICON-->': iconLinks(), '/*REPORT_CSS*/': css(), '/*APP_CSS*/': read('app.css'), '<!--CARDS-->': [...'ABC'].map(card).join('\n    '), '<!--EXAMPLES-->': examples,
    '/*SOURCE_SHA*/': sourceSha.slice(0, 16), '/*ENGINE*/': engineCode(), '/*REPORT*/': reportCode(), '/*APP*/': read('app.js') };
  let html = read('app.html').split('/*VERSION*/').join(version());
  for (const [mark, content] of Object.entries(parts)) {
    if (html.split(mark).length !== 2) throw new Error(`The mark ${mark} must occur exactly once in app.html`);
    html = html.replace(mark, () => content);
  }
  return html;
}

if (import.meta.url === pathToFileURL(process.argv[1]).href) {
  mkdirSync(new URL('./dist/', import.meta.url), { recursive: true });
  const html = makeApp();
  writeFileSync(new URL('./dist/3GZ.html', import.meta.url), html);
  console.log(`dist/3GZ.html  ${(html.length / 1e6).toFixed(2)} MB  sha256 ${createHash('sha256').update(html).digest('hex')}`);
}
