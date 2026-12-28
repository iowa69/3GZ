#!/usr/bin/env node
// report_test.mjs - opens reports of 3GZ in a real browser, like a student does, and checks what the student sees.
//
//   node tests/report_test.mjs chrome|edge|firefox|safari EXPECTED=REPORT.html ... [--driver path/to/driver] [--server]
//
// EXPECTED is a name in tests/expected.json: "example", "reads" or "mixed". The report must show that checksum.
// It needs Node.js 20 or newer and the driver of the browser (chromedriver, msedgedriver, geckodriver, safaridriver).
// It talks to the driver with the WebDriver protocol. It needs no other package.
// Safari does not open files from the disk while a test controls it ("outside the sandbox"). So Safari gets the report
// from a small server on this computer, and this test cannot say if Safari opens it from the disk.
// --server does the same for the other browsers. A Firefox from a snap package needs it for reports in /tmp.
// Exit code 0: all passed. 1: something failed. 3: the browser did not start, so nothing was tested.
import { spawn } from 'node:child_process';
import { createServer } from 'node:http';
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const [browser, ...rest] = process.argv.slice(2), HERE = dirname(fileURLToPath(import.meta.url));
const serverAt = rest.indexOf('--server'), served = browser === 'safari' || serverAt >= 0;
if (serverAt >= 0) rest.splice(serverAt, 1);
const driverAt = rest.indexOf('--driver'), chosenDriver = driverAt < 0 ? undefined : rest.splice(driverAt, 2)[1];
const reports = rest.map(word => ({ expected: word.slice(0, word.indexOf('=')), file: resolve(word.slice(word.indexOf('=') + 1)) }));
const expected = JSON.parse(readFileSync(join(HERE, 'expected.json'), 'utf8'));
const program = { chrome: 'chromedriver', edge: 'msedgedriver', firefox: 'geckodriver', safari: 'safaridriver' }[browser];
if (!program || !reports.length || !reports.every(r => expected[r.expected] && existsSync(r.file))) {
  console.error('Use: node tests/report_test.mjs chrome|edge|firefox|safari example=REPORT.html ...');
  process.exit(1);
}

const folder = process.env[{ chrome: 'CHROMEWEBDRIVER', edge: 'EDGEWEBDRIVER', firefox: 'GECKOWEBDRIVER' }[browser]];
const inFolder = folder && [join(folder, program), join(folder, program + '.exe')].find(existsSync);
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
let session = '', failed = 0;
const js = (code, ...args) => call('POST', `${session}/execute/sync`, { script: code, args });
const check = (name, good, info = '') => { if (!good) failed++; console.log(`${good ? 'PASS' : 'FAIL'}  ${name}${good ? '' : `   ${JSON.stringify(info)}`}`); };
async function until(code, seconds, what) {
  for (const end = Date.now() + seconds * 1000; Date.now() < end; await pause(250)) if (await js(code)) return;
  throw new Error(`${what}: nothing happened in ${seconds} seconds. Page: ${await js('return document.body.innerText.slice(0, 600)')}`);
}
async function click(css) {                                // a real click: it fails if something covers the button
  await js('document.querySelector(arguments[0]).scrollIntoView({ block: "center" })', css);
  const element = Object.values(await call('POST', `${session}/element`, { using: 'css selector', value: css }))[0];
  await call('POST', `${session}/element/${element}/click`, {});
}

async function start() {
  const chromium = { args: ['--headless=new', '--no-sandbox'] };
  const options = { chrome: { 'goog:chromeOptions': chromium }, edge: { 'ms:edgeOptions': chromium }, safari: {}, firefox: { 'moz:firefoxOptions': { args: ['-headless'] } } }[browser];
  const browserName = { edge: 'MicrosoftEdge', safari: 'Safari' }[browser] || browser;
  for (let i = 1; i <= 4; i++) {                           // the first start of a browser on a new machine can be very slow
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

async function testReport({ expected: name, file }) {
  const digest = expected[name].digest;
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

  // the zoom: "Next difference" changes the place (if there is a difference)
  if (await js("return !!document.querySelector('#fig-zoom [data-step=\"1\"], #fig-zoom [data-next]')")) {
    const was = await js("return document.querySelector('#fig-zoom').innerText");
    await js("document.querySelector('#fig-zoom [data-step=\"1\"], #fig-zoom [data-next]').click()");
    check(`${name}: "Next difference" shows another place`, await js("return document.querySelector('#fig-zoom').innerText") !== was);
  }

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

const limit = setTimeout(() => { console.log('FAIL  the test did not finish in 12 minutes'); child.kill(); process.exit(1); }, 720000);
let started = false;
try {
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
finally {
  if (session) await call('DELETE', session).catch(() => {});
  clearTimeout(limit); child.kill(); server?.close();
}
if (!started && !failed) { console.log(`NOT TESTED  ${browser} did not start on this computer (4 times)`); process.exit(3); }
console.log(failed ? `${failed} FAILED` : 'All passed.');
process.exit(failed ? 1 : 0);
