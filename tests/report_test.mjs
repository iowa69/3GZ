#!/usr/bin/env node
// report_test.mjs - opens reports of 3GZ in a real browser, like a student does, and checks what the student sees.
//
//   node tests/report_test.mjs chrome|edge|firefox|safari [EXPECTED=REPORT.html ...] [--engine path/to/3GZ]
//                              [--expected other.json] [--driver path/to/driver] [--server]
//
// EXPECTED is a name in tests/expected.json: "example", "reads" or "mixed". The report must show that checksum, and the
// lists that it saves must be the tables of C++, byte by byte.
// --engine: this test also makes small genomes with changes that it knows, lets 3GZ compare them, and looks for these
// changes in the reports: an inversion that is not in the middle, an assembly gap, three genomes with 5, 3 and 2 SNPs of
// their own, and a genome with itself.
// It needs Node.js 20 or newer and the driver of the browser (chromedriver, msedgedriver, geckodriver, safaridriver).
// It talks to the driver with the WebDriver protocol. It needs no other package.
// Safari does not open files from the disk while a test controls it ("outside the sandbox"). So Safari gets the report
// from a small server on this computer, and this test cannot say if Safari opens it from the disk.
// --server does the same for the other browsers. A Firefox from a snap package needs it for reports in /tmp.
// Exit code 0: all passed. 1: something failed. 3: the browser did not start, so nothing was tested.
import { spawn, spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { createServer } from 'node:http';
import { existsSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const [browser, ...rest] = process.argv.slice(2), HERE = dirname(fileURLToPath(import.meta.url));
const option = name => { const at = rest.indexOf(name); return at < 0 ? undefined : rest.splice(at, 2)[1]; };
const serverAt = rest.indexOf('--server'), served = browser === 'safari' || serverAt >= 0;
if (serverAt >= 0) rest.splice(serverAt, 1);
const chosenDriver = option('--driver'), engine = option('--engine'), expectedFile = option('--expected');
const expected = JSON.parse(readFileSync(expectedFile ?? join(HERE, 'expected.json'), 'utf8'));
const reports = rest.map(word => ({ name: word.slice(0, word.indexOf('=')), file: resolve(word.slice(word.indexOf('=') + 1)) }));
const program = { chrome: 'chromedriver', edge: 'msedgedriver', firefox: 'geckodriver', safari: 'safaridriver' }[browser];
if (!program || !(reports.length || engine) || !reports.every(r => expected[r.name] && existsSync(r.file)) || (engine && !existsSync(engine))) {
  console.error('Use: node tests/report_test.mjs chrome|edge|firefox|safari example=REPORT.html ... [--engine path/to/3GZ]');
  process.exit(1);
}
for (const r of reports) { r.digest = expected[r.name].digest; r.sums = expected[r.name].files; }

let session = '', failed = 0;
const check = (name, good, info = '') => { if (!good) failed++; console.log(`${good ? 'PASS' : 'FAIL'}  ${name}${good ? '' : `   ${JSON.stringify(info)?.slice(0, 1500)}`}`); };

// ----- the small functions of the report, without a browser -----

function testFunctions() {
  const settings = JSON.stringify({ settings: [], limits: [], sources: [] }), read = file => readFileSync(join(HERE, '..', 'report', file), 'utf8');
  const { CODE, AMINO, aminoName, ln, exp } = new Function('document', `${read('base.js')}\n${read('stats.js')}\nreturn { CODE, AMINO, aminoName, ln, exp };`)({ getElementById: () => ({ textContent: settings }) });
  // The genetic code 11 as NCBI prints it: the bases stand in the order T, C, A, G. The names come from IUPAC
  const NCBI = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  const NAMES = { A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly', H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser', T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'stop' };
  const wrong = [];
  [...NCBI].forEach((aa, i) => {
    const codon = [i >> 4, i >> 2 & 3, i & 3].map(n => 'TCAG'[n]).join(''), [x, y, z] = [...codon].map(c => 'ACGT'.indexOf(c)), got = CODE[x << 4 | y << 2 | z];
    if (got !== aa || aminoName(AMINO.indexOf(got)) !== NAMES[aa]) wrong.push([codon, got, aminoName(AMINO.indexOf(got)), NAMES[aa]]);
  });
  check('functions: all 64 codons give the amino acid of the genetic code 11 of NCBI', !wrong.length, wrong);
  check('functions: the numbers of the amino acids have the order of the engine', AMINO === 'ARNDCQEGHILKMFPSTWYV*X' && aminoName(-1) === '-', AMINO);
  const off = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300), values = Array.from({ length: 1000 }, (_, i) => i / 999);
  const lnWorst = Math.max(...values.map(t => { const x = 10 ** (-12 + 24 * t); return off(ln(x), Math.log(x)); })), [expNear, expFar] = [5, 600].map(end => Math.max(...values.map(t => off(exp(end * (2 * t - 1)), Math.exp(end * (2 * t - 1))))));
  // exp squares its result back, so the error grows with the exponent
  check('functions: 1,000 values of the logarithm and of the exponential function agree with Math', lnWorst < 1e-14 && expNear < 1e-14 && expFar < 1e-11, [lnWorst, expNear, expFar]);
}

// ----- small genomes with known changes -----

function plantReports(folder) {
  let seed = 20261228;                                     // always the same "random" letters, on every computer
  const random = n => { seed = seed + 0x6D2B79F5 | 0; let t = Math.imul(seed ^ seed >>> 15, 1 | seed); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) % n; };
  const genome = n => Array.from({ length: n }, () => 'ACGT'[random(4)]), other = c => 'ACGT'['ACGT'.indexOf(c) + 1 + random(3) & 3], pair = { A: 'T', C: 'G', G: 'C', T: 'A' };
  const write = (name, letters) => { const file = join(folder, `${name}.fna`); writeFileSync(file, `>${name} planted\n${letters.join('').replace(/.{1,80}/g, '$&\n')}`); return file; };
  const run = (name, files, planted) => {
    const out = join(folder, name), done = spawnSync(resolve(engine), [...files, '--html', `${out}.html`, '--json', `${out}.json`, '--tsv', out], { encoding: 'utf8' });
    if (done.status !== 0) throw new Error(`3GZ gives the exit code ${done.status} for "${name}": ${done.stderr || done.error}`);
    const texts = Object.fromEntries(['variants', 'blocks', 'segments'].map(kind => [kind, readFileSync(`${out}.${kind}.tsv`, 'utf8')]));
    reports.push({ name, file: `${out}.html`, digest: JSON.parse(readFileSync(`${out}.json`, 'utf8')).digest, texts, ...planted });
  };
  run('same', [join(HERE, 'browser', 'a.fna'), join(HERE, 'browser', 'a.fna')], {});

  // One pair: SNPs, and bases 10,001 to 22,000 turned round. This is not in the middle, so a position on the turned strand is a wrong one
  const a = genome(60000), b = [...a], [from, to] = [10001, 22000], snps = [5001, 12345, 18000, 40000].map(at => { const alt = other(a[at - 1]); b[at - 1] = alt; return { at, ref: a[at - 1], alt, inB: at >= from && at <= to ? from + to - at : at, strand: at >= from && at <= to ? '-' : '+' }; });
  b.splice(from - 1, to - from + 1, ...b.slice(from - 1, to).reverse().map(c => pair[c]));
  run('inversion', [write('inversion_a', a), write('inversion_b', b)], { snps, turned: [from, to] });

  // One pair: a SNP, 90 extra bases in B, and an assembly gap: 300 unknown letters in B in the place of 120 bases. The gap is not a difference
  const c = [...a]; c[5000] = other(a[5000]); c.splice(40000, 0, ...genome(90)); c.splice(20000, 120, ...'N'.repeat(300));
  run('gap', [write('gap_a', a), write('gap_b', c)], { gap: true });

  // Three genomes: 5 SNPs only in A, 3 only in B, 2 only in C
  const base = genome(40000), odd = { A: [3000, 9000, 15000, 21000, 27000], B: [5000, 17000, 33000], C: [12000, 30000] };
  run('private', Object.entries(odd).map(([l, places]) => { const g = [...base]; for (const p of places) g[p - 1] = other(g[p - 1]); return write(`private_${l}`, g); }), { odd });
}

// ----- the browser -----

const driverFolder = process.env[{ chrome: 'CHROMEWEBDRIVER', edge: 'EDGEWEBDRIVER', firefox: 'GECKOWEBDRIVER' }[browser]];
const inFolder = driverFolder && [join(driverFolder, program), join(driverFolder, program + '.exe')].find(existsSync);
const driver = chosenDriver || inFolder || program, port = 9500 + Math.floor(Math.random() * 400);
const child = spawn(driver, browser === 'safari' ? ['-p', String(port)] : [`--port=${port}`], { stdio: ['ignore', 'ignore', 'inherit'] });
child.on('error', e => { console.error(`FAIL  ${driver} did not start: ${e.message}`); process.exit(1); });

const pause = ms => new Promise(ok => setTimeout(ok, ms));
async function call(method, path, body, seconds = 90) {
  const answer = await fetch(`http://localhost:${port}${path}`, { method, headers: { 'content-type': 'application/json' }, body: body ? JSON.stringify(body) : undefined, signal: AbortSignal.timeout(seconds * 1000) });
  const { value } = await answer.json();
  if (!answer.ok) throw new Error(`${value.error}: ${value.message}`);
  return value;
}
const js = (code, ...args) => call('POST', `${session}/execute/sync`, { script: code, args });
async function until(code, seconds, what) {
  for (const end = Date.now() + seconds * 1000; Date.now() < end; await pause(250)) if (await js(code)) return;
  throw new Error(`${what}: nothing happened in ${seconds} seconds. Page: ${await js('return document.body.innerText.slice(0, 600)')}`);
}
async function click(css) {                                // a real click: it fails if something covers the button
  await js('document.querySelector(arguments[0]).scrollIntoView({ block: "center" })', css);
  const element = Object.values(await call('POST', `${session}/element`, { using: 'css selector', value: css }))[0];
  await call('POST', `${session}/element/${element}/click`, {});
}

let work = '';                                             // our own folder: planted genomes and the profile of the browser
function clean() { try { if (work) rmSync(work, { recursive: true, force: true, maxRetries: 10, retryDelay: 200 }); } catch (error) { console.log(`      ${work} is still there: ${error.message}`); } }

async function start() {
  const chromium = { args: ['--headless=new', '--no-sandbox'] };
  const options = { chrome: { 'goog:chromeOptions': chromium }, edge: { 'ms:edgeOptions': chromium }, safari: {}, firefox: { 'moz:firefoxOptions': { args: ['-headless'] } } }[browser];
  const browserName = { edge: 'MicrosoftEdge', safari: 'Safari' }[browser] || browser;
  for (let i = 1; i <= 4; i++) {                           // the first start of a browser on a new machine can be very slow
    chromium.args[2] = `--user-data-dir=${join(work, `profile${i}`)}`;
    try { return await call('POST', '/session', { capabilities: { alwaysMatch: { browserName, ...options } } }); }
    catch (error) { console.log(`      start ${i} did not work: ${error.message.slice(0, 160)}`); await pause(5000); }
  }
  return null;
}

let server;
async function addressOf(file) {
  if (!served) return pathToFileURL(file).href;
  server ??= await new Promise(ok => { const s = createServer((ask, answer) => { answer.setHeader('content-type', 'text/html; charset=utf-8'); answer.end(readFileSync(reports[Number(ask.url.slice(1))]?.file ?? reports[0].file)); }); s.listen(0, '127.0.0.1', () => ok(s)); });
  return `http://127.0.0.1:${server.address().port}/${reports.findIndex(r => r.file === file)}`;
}

async function testReport(report) {
  const { name, file, digest } = report;
  await call('POST', `${session}/url`, { url: await addressOf(file) });
  // the report draws one part after the other, and marks the parts that still wait
  const drawn = "return !!document.querySelector('#report h1') && !document.querySelector('#report [data-wait]')";
  await until(drawn, 60, `${name}: the report opens`);
  const page = await js(`const report = document.getElementById('report'), text = report.innerText;
    return { place: location.protocol, title: document.title, text, about: document.getElementById('about').innerText,
      graphs: document.querySelectorAll('#report svg, #report canvas').length, tables: document.querySelectorAll('#report table').length,
      loaded: performance.getEntriesByType('resource').map(r => r.name.slice(0, 80)).filter(n => !/^(data|blob):/.test(n)) }`);
  if (served) console.log(`NOTE  ${name}: from a local address, not from the disk`);
  check(`${name}: opens${served ? '' : ' from the disk'}`, page.place === (served ? 'http:' : 'file:') && page.title.startsWith('3GZ report: '), [page.place, page.title]);
  check(`${name}: shows the expected checksum`, page.about.includes(digest), page.about.match(/[0-9a-f]{64}/));
  const broken = text => text.match(/3GZ could not draw.{0,200}|.{0,40}(\b(undefined|NaN|null|Infinity)\b|\[object ).{0,40}/);
  check(`${name}: every part is drawn, no broken text`, !broken(page.text), broken(page.text));
  check(`${name}: has graphs and tables`, page.graphs >= 5 && page.tables >= 3, [page.graphs, page.tables]);
  check(`${name}: loads nothing from outside`, page.loaded.length === 0, page.loaded);

  // the conclusion and the first rows of the table are visible on a small laptop, without scrolling
  await call('POST', `${session}/window/rect`, { width: 1366, height: 768 });
  const inner = await js('return [innerWidth, innerHeight]');
  await call('POST', `${session}/window/rect`, { width: 1366 + 1366 - inner[0], height: 768 + 768 - inner[1] });
  await pause(500);
  const warnings = await js("return JSON.parse(document.getElementById('data-results').textContent).warnings.length");
  const first = await js(`scrollTo(0, 0); const low = css => document.querySelector(css)?.getBoundingClientRect().bottom ?? 99999;
    return { size: [innerWidth, innerHeight], headline: low('#answer h1'), sentences: low('#answer .facts'), row: low('#tab-key tbody tr') }`);
  if (first.size[1] > 780 || first.size[1] < 740 || warnings) console.log(`NOTE  ${name}: the first screen is not tested (window ${first.size.join(' x ')}, ${warnings} warnings above the conclusion)`);
  else check(`${name}: conclusion and start of the table are visible at 1366 x 768`, first.headline < first.size[1] && first.sentences < first.size[1] && first.row <= first.size[1], first);

  // the first explanation with a real click, then all of them, and the tables "The exact numbers"
  await click('#report .ask');
  const panel = "const b = document.querySelector('#report .ask'), p = document.getElementById(b.getAttribute('aria-controls'));";
  check(`${name}: "Explain this" opens`, await js(`${panel} return !p.hidden && p.offsetHeight > 0 && p.innerText.trim().length > 100 && b.getAttribute('aria-expanded') === 'true'`));
  await click('#report .ask');
  check(`${name}: "Explain this" closes again`, await js(`${panel} return p.hidden`));
  const bad = await js(`const wrong = [];
    for (const b of document.querySelectorAll('#report .ask')) {
      const p = document.getElementById(b.getAttribute('aria-controls'));
      if (!p) { wrong.push(['this button opens nothing', b.closest('figure, section').id]); continue; }
      if (p.hidden) b.click();
      const text = p.innerText.trim();
      if (p.hidden || text.length < (p.classList.contains('explain') ? 100 : 20) || /\\b(undefined|NaN|null|Infinity)\\b|\\[object /.test(text)) wrong.push([b.getAttribute('aria-controls'), text.slice(0, 80)]);
    }
    return wrong;`);
  check(`${name}: all explanations and all tables of numbers open`, bad.length === 0, bad);

  // all genomes are together on one page: no buttons to choose a pair, and the parts stand in the order of the design
  const order = await js(`const R = JSON.parse(document.getElementById('data-results').textContent), three = R.genomes.length === 3, reads = R.genomes.some(g => g.reads);
    return { three, buttons: document.querySelectorAll('[data-pair]').length, is: [...document.querySelectorAll('.page section[id]')].map(s => s.id),
      want: ['answer', 'all-results', 'chain', 'unsure', 'size', 'kmers', 'synteny', 'landscape', 'events', 'letters', 'proteins', ...(reads ? ['reads'] : []), ...(three ? ['three'] : []), 'why', 'about'],
      links: [...document.querySelectorAll('.rail a[href^="#"]')].map(a => a.getAttribute('href').slice(1)), columns: document.querySelectorAll('#tab-key thead th').length - 1, genomes: R.genomes.length, pairs: Object.keys(R.pairs).length,
      conclusion: R.conclusion ?? null, h1: document.querySelector('#answer h1').textContent, sentences: [...document.querySelectorAll('#answer .facts li')].map(x => x.textContent),
      steps: [...document.querySelectorAll('.step')].map(x => x.closest('section').id) }`);
  check(`${name}: the parts have the right order, and no buttons choose a pair`, !order.buttons && order.is.join() === order.want.join() && order.links.join() === order.want.join(), [order.buttons, order.is, order.links]);
  check(`${name}: the first table has a column for each genome and each pair`, order.columns === order.genomes + order.pairs, [order.columns, order.genomes, order.pairs]);
  const plain = t => t.replace(/\s+/g, ' ').trim(), said = order.conclusion;
  check(`${name}: the page shows the conclusion of the engine, letter by letter`, !!said?.headline && plain(order.h1) === plain(said.headline) && said.sentences.map(plain).join('|') === order.sentences.map(plain).join('|'), [order.h1, said?.headline]);
  check(`${name}: each level begins with its step of the chain`, !!said && said.chain.filter(q => q.id !== 'answer').every(q => order.steps.includes(q.id)), order.steps);

  // a link to a graph in a closed box opens the box; then open all boxes at the same time
  await js(`window.problems = []; addEventListener('error', e => problems.push(String(e.message))); addEventListener('unhandledrejection', e => problems.push(String(e.reason)))`);
  const jump = await js(`const a = [...document.querySelectorAll('#report .see[href^="#"], #report a[href^="#"]')].find(a => !document.getElementById(a.getAttribute('href').slice(1))); if (!a) return ''; a.click(); return a.getAttribute('href').slice(1)`);
  if (jump) { await until(`return !!document.getElementById(${JSON.stringify(jump)})?.offsetHeight`, 10, `${name}: a link opens the box of ${jump}`); check(`${name}: a link opens the closed box with its graph`, true); }
  const boxes = await js("return document.querySelectorAll('details.extra').length");
  check(`${name}: the other graphs wait in closed boxes`, boxes >= 5, boxes);
  await click('[data-every]');
  await until("return [...document.querySelectorAll('details.extra')].every(d => d.open && d.innerText.trim().length > 40)", 60, `${name}: all boxes open`);
  await pause(300);
  const all = await js(`const report = document.getElementById('report'), ids = [...document.querySelectorAll('[id]')].map(e => e.id).filter(id => !/^p[ABC]$/.test(id));
    return { text: report.innerText, problems, graphs: report.querySelectorAll('svg, canvas').length, empty: [...report.querySelectorAll('figure')].filter(f => !f.querySelector('svg, canvas, .none, .letters')).map(f => f.id),
      dead: [...new Set([...document.querySelectorAll('a[href^="#"]')].map(a => a.getAttribute('href').slice(1)))].filter(id => !document.getElementById(id)), twice: ids.filter((id, i) => ids.indexOf(id) !== i) }`);
  check(`${name}: every graph and table in the boxes is drawn, no broken text`, !broken(all.text) && !all.problems.length && !all.empty.length && all.graphs > page.graphs, [broken(all.text), all.problems, all.empty, all.graphs]);
  check(`${name}: every link has a target, and no name is used twice`, !all.dead.length && !all.twice.length, [all.dead, all.twice]);

  const lists = await testLists(report);
  await testZoom(report, lists.variants);

  // every button "Save": the text is a table, and every row has the same number of columns. A list without entries has only the names of the columns
  const saved = await js(`const files = [], make = URL.createObjectURL, press = HTMLAnchorElement.prototype.click;
    URL.createObjectURL = blob => { files.push(blob); return 'blob:none'; }; HTMLAnchorElement.prototype.click = function () { if (!this.download) press.call(this); };
    for (const b of document.querySelectorAll('#report .save')) b.click();
    URL.createObjectURL = make; HTMLAnchorElement.prototype.click = press;
    window.savedTexts = null; Promise.all(files.map(f => f.text())).then(t => { window.savedTexts = t; });
    return [files.length, document.querySelectorAll('#report .save').length]`);
  await until('return !!window.savedTexts', 30, `${name}: the tables are saved`);
  const tables = await js(`return savedTexts.map((t, i) => { const rows = t.replace(/\\n$/, '').split('\\n').filter(r => !r.startsWith('#')), n = rows[0].split('\\t').length; return [i, rows.length, n, rows.filter(r => r.split('\\t').length !== n).length, /<[a-z/]|\\bundefined\\b|\\bNaN\\b/.test(t)]; }).filter(q => q[2] < 2 || q[3] || q[4])`);
  check(`${name}: all ${saved[1]} buttons "Save" give a correct table`, saved[0] === saved[1] && saved[0] > 5 && !tables.length, [saved, tables]);

  // the page forbids every connection
  const rule = await js("return document.querySelector('meta[http-equiv=\"Content-Security-Policy\"]')?.content ?? ''");
  check(`${name}: the page forbids every connection`, rule.includes("default-src 'none'") && !/\*|https?:|connect-src/.test(rule), rule);

  // a wide and a narrow window: nothing sticks out to the right
  for (const width of [1280, 600]) {
    await call('POST', `${session}/window/rect`, { width, height: 850 });
    await pause(500);
    const [content, window] = await js('return [document.documentElement.scrollWidth, document.documentElement.clientWidth]');
    check(`${name}: fits into a window of ${width} pixels`, content <= window + 1, [content, window]);
  }
}

// ----- the lists that the report saves, and the positions that it shows -----

const same = (a, b) => a === b, digits = text => Number((/([\d,]+)$/.exec(text) ?? [, 'x'])[1].replaceAll(',', ''));
// The first line that is different, for a clear message
const firstDifference = (got, want) => { const g = got.split('\n'), w = want.split('\n'), i = g.findIndex((l, n) => l !== w[n]); return [`line ${i + 1}`, g[i]?.slice(0, 300), w[i]?.slice(0, 300)]; };

async function testLists({ name, sums, texts, snps, turned, odd, gap }) {
  const saved = await js(`const files = [], make = URL.createObjectURL, press = HTMLAnchorElement.prototype.click;
    URL.createObjectURL = blob => { files.push(blob); return 'blob:none'; }; HTMLAnchorElement.prototype.click = function () { if (!this.download) press.call(this); };
    const keys = []; for (const b of document.querySelectorAll('[data-download]')) { const key = b.dataset.download + ' ' + b.dataset.k; if (!keys.includes(key)) { keys.push(key); b.click(); } }
    const lists = files.length;
    for (const b of document.querySelectorAll('[data-fasta]')) b.click();
    URL.createObjectURL = make; HTMLAnchorElement.prototype.click = press;
    window.savedLists = null; Promise.all(files.map(f => f.text())).then(t => { window.savedLists = [keys.map((k, i) => [k, t[i]]), t.slice(lists).map(x => [x.length, /^>[^\\n]+\\n[A-Z*\\n]+/.test(x) && !/\\n[^>\\nA-Z*]/.test(x)])]; });
    return [keys.length, lists]`);
  await until('return !!window.savedLists', 60, `${name}: the lists are saved`);
  const [files, fasta] = await js('const t = window.savedLists; window.savedLists = null; return t'), R = await js("const R = JSON.parse(document.getElementById('data-results').textContent); return { pairs: R.pairs, three: R.three }"), rows = {};
  check(`${name}: every button of a list saves one file`, same(...saved), saved);
  for (const kind of ['variants', 'blocks', 'segments']) {
    // one file for each pair: together they are the table that C++ writes
    const parts = files.filter(([key]) => key.startsWith(kind)).map(([, text]) => text), all = parts.length ? parts[0] + parts.slice(1).map(t => t.slice(t.indexOf('\n') + 1)).join('') : '';
    rows[kind] = all.split('\n').slice(1).filter(Boolean).map(line => { const cells = line.split('\t'), head = all.slice(0, all.indexOf('\n')).split('\t'); return Object.fromEntries(head.map((h, i) => [h, cells[i]])); });
    if (!parts.length) { const count = Object.values(R.pairs).reduce((n, p) => n + (kind === 'variants' && p.mode !== 'proteins' ? p.snps + p.ins + p.del : 0), 0) + (texts ? texts[kind].split('\n').length - 2 : 0); check(`${name}: no button for the ${kind}, because there are none`, count === 0, count); continue; }
    const good = texts ? all === texts[kind] : createHash('sha256').update(all).digest('hex') === sums[`r.${kind}.tsv`];
    check(`${name}: the saved ${kind} are the table of C++, byte by byte (${rows[kind].length} rows)`, good, texts ? firstDifference(all, texts[kind]) : 'another checksum than in the file of expected values');
  }
  check(`${name}: all sequences are saved as FASTA (${fasta.length} files)`, fasta.length > 0 && fasta.every(([n, good]) => good || n === 0), fasta);

  // the tables on the page show the same positions, letters and strands as the files
  const table = id => js(`return [...document.querySelectorAll('#${id} tbody tr')].map(r => [r.closest('.panel')?.id.slice(-2) ?? 'AB', ...[...r.cells].map(c => c.textContent.trim())])`);
  const TYPE = { SNP: 'SNP', insertion: 'INS', deletion: 'DEL' }, fits = (shown, letters) => (/\.\.\. \(/.test(shown) ? letters.startsWith(shown.split('...')[0]) && letters.length === Number(shown.match(/\(([\d,]+)\)/)[1].replaceAll(',', '')) : shown === letters);
  const calls = await table('tab-calls'), lost = calls.filter(([k, a, type, ref, alt, b]) => !rows.variants.some(v => v.pair === k && Number(v.a_pos) === digits(a) && v.type === TYPE[type] && Number(v.b_pos) === digits(b) && fits(ref, v.ref) && fits(alt, v.alt)));
  check(`${name}: the ${calls.length} differences on the page are rows of the saved file`, !lost.length && (calls.length > 0 || !rows.variants.length), lost.slice(0, 3));
  const blocks = await table('tab-blocks'), gone = blocks.filter(([k, a, b, length, strand, wrong]) => !rows.blocks.some(x => x.pair === k && Number(x.a_start) === digits(a) && Number(x.b_start) === digits(b) && Number(x.a_end) - Number(x.a_start) + 1 === digits(length) && x.strand === strand && (Number(x.mismatches) === digits(wrong) || !/\d/.test(wrong))));
  check(`${name}: the ${blocks.length} blocks on the page are rows of the saved file`, !gone.length && blocks.length > 0, gone.slice(0, 3));

  // how many SNPs belong to one genome alone: the graph, its title and the first table say the same as C++
  if (R.three && await js("return !!document.getElementById('fig-private')")) {
    const said = await js("return [document.getElementById('fig-private').textContent, [...document.querySelectorAll('#tab-key tr')].map(r => r.textContent).find(t => t.includes('Only this genome differs')) ?? '', document.getElementById('fig-odd')?.textContent ?? '']"), want = ['A', 'B', 'C'].map(l => R.three[`odd${l}`]), n = v => v.toLocaleString('en-US');
    const sentence = l => { const m = new RegExp(`Only genome ${l} differs: (none|[\\d,]+ SNPs?)`).exec(said[0]); return m ? (m[1] === 'none' ? 0 : Number(m[1].replace(/\D/g, ''))) : null; };
    check(`${name}: "Only genome X differs" has the numbers of C++ (${want.map(n).join(', ')})`, ['A', 'B', 'C'].every((l, i) => sentence(l) === want[i]) && said[1].endsWith(want.map(n).join('')), [['A', 'B', 'C'].map(sentence), said[1]]);
    if (odd) check(`${name}: these are the planted SNPs`, ['A', 'B', 'C'].every(l => sentence(l) === odd[l].length), [['A', 'B', 'C'].map(sentence), odd]);
  }
  if (snps) check(`${name}: the planted SNPs have the right letters, positions and strands`, snps.length === rows.variants.filter(v => v.type === 'SNP').length && snps.every(s => rows.variants.some(v => Number(v.a_pos) === s.at && v.ref === s.ref && v.alt === s.alt && Number(v.b_pos) === s.inB && v.strand === s.strand)), [snps, rows.variants]);
  if (turned) { const x = rows.blocks.filter(q => q.strand === '-'), near = (p, q) => Math.abs(Number(p) - q) <= 5; check(`${name}: the inversion has the planted place in both genomes`, x.length === 1 && x[0].inverted === 'yes' && near(x[0].a_start, turned[0]) && near(x[0].a_end, turned[1]) && near(x[0].b_start, turned[0]) && near(x[0].b_end, turned[1]), x); }
  if (gap) {
    const row = (id, words) => js(`return [...document.querySelectorAll('#${id} tr')].map(r => r.textContent).find(t => t.includes(arguments[0])) ?? ''`, words);
    const said = [await row('tab-key', 'Pieces of 50 bases or more'), await row('tab-key', 'Insertions'), await row('tab-key', 'Assembly gaps'), await row('tab-size', 'Assembly gaps'), await js("return document.querySelector('#zoom-filter option').textContent")], zones = rows.variants.filter(v => v.zone === 'assembly_gap');
    check(`${name}: the unknown letters are named, and not counted as a difference`, zones.length === 1 && zones[0].length === '180' && /moved1$/.test(said[0]) && /genome1 \(90 bases\)$/.test(said[1]) && /1 \(180 bases of B\)$/.test(said[2]) && /0 \(0 letters\)1 \(300 letters\)$/.test(said[3]) && said[4] === 'all differences (2)', [zones, said]);
  }
  return rows;
}

// ----- level 4: the flight, the chain of six boxes, all choices of the list, the keys -----

const KEY = { Enter: '\uE007', Left: '\uE012', Up: '\uE013', Right: '\uE014', Down: '\uE015', Home: '\uE011' };
const press = key => call('POST', `${session}/actions`, { actions: [{ type: 'key', id: 'keys', actions: [{ type: 'keyDown', value: KEY[key] ?? key }, { type: 'keyUp', value: KEY[key] ?? key }] }] });
let played = false;

async function testZoom({ name }, variants) {
  const state = () => js(`const f = document.getElementById('fig-zoom'), li = [...f.querySelectorAll('.way li')]; return { label: f.querySelector('#zoom-count')?.textContent ?? '', height: Number(f.querySelector('#height').value), words: f.querySelector('#height').getAttribute('aria-valuetext'), now: li.filter(x => x.getAttribute('aria-current')).map(x => x.dataset.station).join(), boxes: li.map(x => x.querySelector('.answer-of').innerText.trim()), names: li.map(x => x.dataset.station) }`);
  if (!await js("return !!document.querySelector('#fig-zoom canvas')")) { check(`${name}: level 4 says why it has no moving view`, await js("return document.getElementById('fig-zoom').innerText.length > 40")); return; }
  // wait until the view stands still
  const still = async () => { let last = ''; for (let i = 0; i < 80; i++) { const now = JSON.stringify(await state()); if (now === last) return JSON.parse(now); last = now; await pause(220); } throw new Error(`${name}: the view does not stand still`); };
  const options = await js("return [...document.querySelectorAll('#zoom-filter option')].map(o => [o.value, o.textContent, o.disabled])"), jumps = await js("return document.hidden || matchMedia('(prefers-reduced-motion: reduce)').matches");
  const n = text => Number((/\(([\d,]+)\)$/.exec(text) ?? [, '-1'])[1].replaceAll(',', ''));
  // the page writes in the boxes what a reader must know, for every genome
  const good = s => s.boxes.length === 6 && s.boxes.every(t => t.length > 5 && !/\b(undefined|NaN|null)\b|\[object /.test(t)) && s.names.join() === 'what,who,where,so,sure,why' && s.names.includes(s.now);
  if (options.length) {
    check(`${name}: the list has all differences, and no choice has more`, n(options[0][1]) > 0 && options.every(o => n(o[1]) >= 0 && n(o[1]) <= n(options[0][1])), options);
    // one flight with real clicks: from the whole genome down to the next difference, and not in one jump. A large piece needs a wide view
    const before = await still();
    await click('#fig-zoom [data-fly="0"]'); await pause(300);
    const high = await still();
    await js("window.path = []; (function look() { path.push(Number(document.getElementById('height').value)); if (path.length < 2000) requestAnimationFrame(look); })()");
    await click('#fig-zoom [data-step="1"]');
    await pause(300);
    const after = await still(), path = await js('const p = window.path; p.length = 2000; return p.filter(v => v !== undefined && v !== null)');
    check(`${name}: "Fly to the next difference" flies to another place`, after.label !== before.label && good(after) && after.now === 'what' && high.height === 1000 && after.height < (/^SNP /.test(after.label) ? 400 : 1000) && (jumps || new Set(path).size > 8), [before.label, after.label, after.now, high.height, after.height, new Set(path).size]);
    await click('#fig-zoom [data-step="-1"]');
    check(`${name}: "Previous" flies back`, (await still()).label === before.label, before.label);

    // every choice of the list: the number is right, and the place belongs to the choice
    const wrong = [];
    for (const [value, words, off] of options) {
      if (off) { if (n(words) !== 0) wrong.push([value, words, 'closed']); continue; }
      await js("const s = document.getElementById('zoom-filter'); s.value = arguments[0]; s.dispatchEvent(new Event('change', { bubbles: true })); document.querySelector('#fig-zoom [data-step=\"1\"]').click()", value);
      const s = await state(), m = /^(.+) at ([^ ]+) of genome ([ABC])\. Number ([\d,]+) of ([\d,]+) \((.+)\)\./.exec(s.label);
      const fits = m && digits(m[5]) === n(words) && words.startsWith(m[6]) && good(s) && (value !== 'snp' || m[1] === 'SNP') && (value !== 'indel' || /^Indel of ([1-9]|[1-4]\d) bases?$/.test(m[1])) && (value !== 'large' || digits(/([\d,]+) bases$/.exec(m[1])?.[1] ?? 'x') >= 50) && (!/^[ABC]$/.test(value) || s.boxes[1].startsWith(`Only ${value}`));
      if (!fits) wrong.push([value, words, s.label, s.boxes]);
      // the position of a SNP is a row of the saved file
      else if (value === 'snp' && !variants.some(v => v.type === 'SNP' && ((v.pair[0] === m[3] && Number(v.a_pos) === digits(m[2])) || (v.pair[1] === m[3] && Number(v.b_pos) === digits(m[2]))))) wrong.push([s.label, 'is not in the saved file']);
    }
    check(`${name}: all ${options.length} choices of the list find their places`, !wrong.length, wrong);
    await js("const s = document.getElementById('zoom-filter'); s.value = 'all'; s.dispatchEvent(new Event('change', { bubbles: true }))");
    await still();
  }
  // each box of the chain has its own view
  const seen = [];
  for (const id of ['what', 'who', 'where', 'so', 'sure', 'why']) { await click(`#fig-zoom .way li[data-station="${id}"] button`); await pause(150); const s = await still(); seen.push(s.now === id && good(s) ? s.height : `${id}: ${s.now}`); }
  check(`${name}: each of the six boxes shows its view and has an answer`, seen.every(Number.isFinite) && new Set(seen).size >= 3 && seen[5] > seen[0], seen);

  // the keys
  await js("const c = document.querySelector('#fig-zoom canvas'); c.scrollIntoView({ block: 'center' }); c.focus()");
  const picture = () => js("const c = document.querySelector('#fig-zoom canvas'); let d; try { d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data; } catch (e) { return `${e.name}: ${e.message}`; } let h = 0; for (let i = 0; i < d.length; i += 41) h = Math.imul(h, 31) + d[i] | 0; return h");
  const step = async key => { await press(key); await pause(150); return still(); };
  const top = await step('Home'), down = await step('Down');
  // chromedriver makes another sign of "+" with some keyboards, so the page makes this key itself
  await js("document.querySelector('#fig-zoom canvas').dispatchEvent(new KeyboardEvent('keydown', { key: '+', bubbles: true, cancelable: true }))"); await pause(150);
  const plus = await still(), here = await picture(); await step('Right'); const right = await picture(); await step('Left');
  const up = await step('Up');
  check(`${name}: the keys Home, down, plus and up change the height`, top.height === 1000 && top.words === 'The whole genome' && down.height < top.height && plus.height < down.height && up.height > plus.height, [top, down, plus, up].map(s => s.height));
  if (typeof here === 'string') console.log(`SKIP  ${name}: the keys left and right move the view. This browser cannot read its own picture here (${here})`);
  else check(`${name}: the keys left and right move the view`, right !== here, [here, right]);
  if (options.length) { const s = await step('Enter'); check(`${name}: the key Enter flies to a difference`, s.now === 'what' && / Number [\d,]+ of /.test(s.label) && s.height < up.height, s.label); }

  // "Go to position" finds the base, and a wrong input gets an answer
  const go = async text => { await js("document.getElementById('goto').value = arguments[0]", text); await click('#fig-zoom [data-goto]'); await pause(150); return [await still(), await js("return document.getElementById('goto-note').textContent")]; };
  const [placed, quiet] = await go('1,234'), [, note] = await go('abc');
  check(`${name}: "Go to position" goes there, and explains a wrong input`, / at ([^ ]+:)?1,234 of genome [ABC]\.|^Position ([^ ]+:)?1,234 of genome/.test(placed.label) && !quiet && note.length > 20, [placed.label, quiet, note]);

  // the film from the whole genome to the last box: once is enough
  if (options.length && !played) {
    played = true;
    await click('#fig-zoom [data-fly="play"]');
    const word = () => js("return document.querySelector('#fig-zoom [data-fly=\"play\"]').textContent");
    const running = await word();
    await until("return document.querySelector('#fig-zoom .way li[aria-current]')?.dataset.station === 'who'", 40, `${name}: "Play the whole way" comes to the second box`);
    await click('#fig-zoom [data-fly="play"]');
    check(`${name}: "Play the whole way" goes from box to box, and stops`, running === 'Stop' && await word() === 'Play the whole way', running);
  }
}

// The browser must close before its folder can go
async function end() { if (session) await call('DELETE', session, undefined, 20).catch(() => {}); clearTimeout(limit); child.kill(); server?.close(); clean(); }
const limit = setTimeout(async () => { console.log('FAIL  the test did not finish in 20 minutes'); await end(); process.exit(1); }, 1200000);
for (const signal of ['SIGINT', 'SIGTERM']) process.on(signal, async () => { await end(); process.exit(1); });      // Ctrl+C
let started = false;
try {
  testFunctions();
  work = mkdtempSync(join(tmpdir(), '3gz_report_'));
  if (engine) plantReports(work);
  for (let i = 0; ; i++) { await pause(500); try { await call('GET', '/status', undefined, 10); break; } catch (e) { if (i > 40) throw new Error(`the driver does not answer: ${e.message}`); } }
  const made = await start();
  if (made) {
    started = true;
    session = `/session/${made.sessionId}`;
    await call('POST', `${session}/timeouts`, { script: 60000, pageLoad: 60000 });
    console.log(`${made.capabilities.browserName} ${made.capabilities.browserVersion} on ${made.capabilities.platformName}`);
    for (const report of reports) await testReport(report);
  }
} catch (error) { failed++; console.log(`FAIL  ${error.message}${error.cause ? ` (${error.cause.message})` : ''}`); }
finally { await end(); }
if (!started && !failed) { console.log(`NOT TESTED  ${browser} did not start on this computer (4 times)`); process.exit(3); }
console.log(failed ? `${failed} FAILED` : 'All passed.');
process.exit(failed ? 1 : 0);
