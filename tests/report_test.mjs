#!/usr/bin/env node
// report_test.mjs - opens reports of 3GZ in a real browser, like a student does, and checks what the student sees.
//
//   node tests/report_test.mjs chrome|edge|firefox|safari EXPECTED=REPORT.html ... [--driver path/to/driver]
//
// EXPECTED is a name in tests/expected.json: "example", "reads" or "mixed". The report must show that checksum.
// It needs Node.js 20 or newer and the driver of the browser (chromedriver, msedgedriver, geckodriver, safaridriver).
// It talks to the driver with the WebDriver protocol. It needs no other package.
// Safari does not open files from the disk while a test controls it ("outside the sandbox"). So Safari gets the report
// from a small server on this computer, and this test cannot say if Safari opens it from the disk.
// Exit code 0: all passed. 1: something failed. 3: the browser did not start, so nothing was tested.
import { spawn } from 'node:child_process';
import { createServer } from 'node:http';
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const [browser, ...rest] = process.argv.slice(2), HERE = dirname(fileURLToPath(import.meta.url));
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
  if (browser !== 'safari') return pathToFileURL(file).href;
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
  if (browser === 'safari') console.log(`NOTE  ${name}: from a local address, not from the disk`);
  check(`${name}: opens${browser === 'safari' ? '' : ' from the disk'}`, page.place === (browser === 'safari' ? 'http:' : 'file:') && page.title.startsWith('3GZ report: '), [page.place, page.title]);
  check(`${name}: shows the expected checksum`, page.about.includes(digest), page.about.match(/[0-9a-f]{64}/));
  const broken = text => text.match(/3GZ could not draw.{0,200}|.{0,40}(\b(undefined|NaN|null|Infinity)\b|\[object ).{0,40}/);
  check(`${name}: every part is drawn, no broken text`, !broken(page.text), broken(page.text));
  check(`${name}: has graphs and tables`, page.graphs >= 5 && page.tables >= 3, [page.graphs, page.tables]);
  check(`${name}: loads nothing from outside`, page.loaded.length === 0, page.loaded);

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

  // three genomes: every other pair draws the whole page again
  for (const pair of (await js("return [...document.querySelectorAll('#report .pairs [data-pair]')].map(b => b.dataset.pair)")).slice(1)) {
    await click(`#report .pairs [data-pair="${pair}"]`);
    await until(drawn, 60, `${name}: pair ${pair}`);
    const text = await js("return document.getElementById('report').innerText");
    const title = await js("return document.querySelector('#report h1').innerText");
    check(`${name}: pair ${pair} is drawn, no broken text`, title.includes(`Genomes ${pair[0]} and ${pair[1]}`) && !broken(text), [title, broken(text)]);
  }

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
