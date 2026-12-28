#!/usr/bin/env node
// browser_test.mjs - opens 3GZ.html in a real browser, like a student does, and checks what happens.
//
//   node tests/browser_test.mjs chrome|edge|firefox|safari path/to/3GZ.html [--driver path/to/driver]
//
// It needs Node.js 20 or newer and the driver of the browser (chromedriver, msedgedriver, geckodriver, safaridriver).
// It talks to the driver with the WebDriver protocol. It needs no other package.
import { spawn } from 'node:child_process';
import { readFileSync, writeFileSync, existsSync, mkdtempSync, readdirSync } from 'node:fs';
import { tmpdir, homedir } from 'node:os';
import { join, resolve, dirname } from 'node:path';
import { pathToFileURL, fileURLToPath } from 'node:url';
import { createHash } from 'node:crypto';

const [browser, page, ...rest] = process.argv.slice(2), HERE = dirname(fileURLToPath(import.meta.url));
const option = name => { const i = rest.indexOf('--' + name); return i < 0 ? undefined : rest[i + 1]; };
const expected = JSON.parse(readFileSync(join(HERE, 'expected.json'), 'utf8'));
const folder = process.env[{ chrome: 'CHROMEWEBDRIVER', edge: 'EDGEWEBDRIVER', firefox: 'GECKOWEBDRIVER' }[browser]];
const program = { chrome: 'chromedriver', edge: 'msedgedriver', firefox: 'geckodriver', safari: 'safaridriver' }[browser];
if (!program || !page || !existsSync(page)) { console.error('Use: node tests/browser_test.mjs chrome|edge|firefox|safari path/to/3GZ.html'); process.exit(2); }
const inFolder = folder && [join(folder, program), join(folder, program + '.exe')].find(existsSync);
const driver = option('driver') || inFolder || program, port = 9500 + Math.floor(Math.random() * 400);
const child = spawn(driver, browser === 'safari' ? ['-p', String(port)] : [`--port=${port}`], { stdio: ['ignore', 'ignore', 'inherit'] });
child.on('error', e => { console.error(`FAIL  ${driver} did not start: ${e.message}`); process.exit(1); });

const pause = ms => new Promise(ok => setTimeout(ok, ms));
async function call(method, path, body) {
  const answer = await fetch(`http://localhost:${port}${path}`, { method, headers: { 'content-type': 'application/json' }, body: body ? JSON.stringify(body) : undefined, signal: AbortSignal.timeout(120000) });
  const { value } = await answer.json();
  if (!answer.ok) throw new Error(`${value.error}: ${value.message}`);
  return value;
}
let session = '', failed = 0;
const js = (code, ...args) => call('POST', `${session}/execute/sync`, { script: code, args });
const open = url => call('POST', `${session}/url`, { url });
const find = async css => Object.values(await call('POST', `${session}/element`, { using: 'css selector', value: css }))[0];
const click = async css => call('POST', `${session}/element/${await find(css)}/click`, {});
const choose = async (css, ...files) => call('POST', `${session}/element/${await find(css)}/value`, { text: files.map(f => resolve(f)).join('\n') });
const check = (name, good, info = '') => { if (!good) failed++; console.log(`${good ? 'PASS' : 'FAIL'}  ${name}${good ? '' : `   ${JSON.stringify(info)}`}`); };
async function until(code, seconds, what) {
  for (const end = Date.now() + seconds * 1000; Date.now() < end; await pause(250)) { const v = await js(code); if (v) return v; }
  throw new Error(`${what}: nothing happened in ${seconds} seconds. Page: ${await js('return document.body.innerText.slice(0, 600)')}`);
}
const MESSAGE = "const m = document.getElementById('message'); return m && !m.hidden && m.innerText";
const downloads = mkdtempSync(join(tmpdir(), '3GZ test '));   // the browser saves the report here
const REPORT = "return !!document.querySelector('#report h1') && document.getElementById('progress').hidden";
const digest = () => js("return (document.querySelector('#about code') || {}).textContent");
const clean = async name => { const bad = (await js("return document.getElementById('report').innerText")).match(/.{0,40}\b(undefined|NaN|null|Infinity)\b.{0,40}/); check(`${name}: no broken text`, !bad, bad); };

async function tests() {
  const chromium = { args: ['--headless=new', '--no-sandbox'], prefs: { 'download.default_directory': downloads, 'download.prompt_for_download': false } };
  const options = { chrome: { 'goog:chromeOptions': chromium }, edge: { 'ms:edgeOptions': chromium }, safari: {},
    firefox: { 'moz:firefoxOptions': { args: ['-headless'], prefs: { 'browser.download.folderList': 2, 'browser.download.dir': downloads } } } }[browser];
  let made;
  for (let i = 1; !made; i++) {                            // the first start of a browser on a new machine can be very slow
    try { made = await call('POST', '/session', { capabilities: { alwaysMatch: { browserName: { edge: 'MicrosoftEdge', safari: 'Safari' }[browser] || browser, ...options } } }); }
    catch (error) { if (i === 4) throw error; console.log(`      start ${i} did not work: ${error.message.slice(0, 160)}`); await pause(5000); }
  }
  session = `/session/${made.sessionId}`;
  await call('POST', `${session}/timeouts`, { script: 60000, pageLoad: 60000 });
  await call('POST', `${session}/window/rect`, { width: 1280, height: 800 }).catch(() => {});
  console.log(`${made.capabilities.browserName} ${made.capabilities.browserVersion} on ${made.capabilities.platformName}, ${await js('return navigator.userAgent')}`);
  const address = pathToFileURL(resolve(page)).href, file = name => join(HERE, 'browser', name);

  await open(address);
  check('the program opens from the disk', await js("return location.protocol === 'file:' && document.title === '3GZ - Trio Genome Zoom' && !document.getElementById('too-old') && document.getElementById('run').disabled"), await js('return [location.href, document.title]'));

  // 1. a wrong file gets a clear message
  await choose('[data-card="A"] [data-kind="fasta"]', file('a.fastq.gz'));
  await choose('[data-card="B"] [data-kind="fasta"]', file('b.fna'));
  await click('#run');
  const text = await until(MESSAGE, 30, 'wrong file');
  check('reads instead of an assembly: a clear message', /sequencing reads \(FASTQ\), not an assembly/.test(text), text);

  // 2. two genomes with reads, chosen from the disk
  await choose('[data-card="A"] [data-kind="fasta"]', file('a.fna'));
  await choose('[data-card="A"] [data-kind="reads"]', file('a.fastq.gz'));
  await choose('[data-card="B"] [data-kind="reads"]', file('b.fastq.gz'));
  await click('#run');
  await until(REPORT, 60, 'two genomes with reads');
  check('two genomes with reads: the expected checksum', await digest() === expected.reads, await digest());
  await clean('two genomes with reads');

  // 3. the saved report works alone
  await js("window.saved = []; const make = URL.createObjectURL; URL.createObjectURL = blob => { window.saved.push(blob); return make.call(URL, blob); };");
  await click('[data-savereport]');
  check('the page says that the report is saved', /Report saved as 3GZ-report_\d{4}-\d\d-\d\d_a_vs_b\.html/.test(await js("return document.querySelector('.saved').textContent")), await js("return document.querySelector('.saved').textContent"));
  const html = await call('POST', `${session}/execute/async`, { script: 'const done = arguments[0]; window.saved[0].text().then(done);', args: [] });
  let copy = '';
  for (let i = 0; i < 60 && !copy; i++) {                  // Safari always uses the Downloads folder of the user
    await pause(500);
    const from = browser === 'safari' ? join(homedir(), 'Downloads') : downloads;
    let names = []; try { names = readdirSync(from); } catch { /* the system does not let this script look there */ }
    const name = names.find(n => /^3GZ-report_.*_a_vs_b\.html$/.test(n));
    if (name && readFileSync(join(from, name), 'utf8') === html) copy = join(from, name);
  }
  if (browser === 'safari' && !copy) {                     // then we cannot test the download itself, and we say so
    console.log('NOTE  Safari: we did not find the saved file in the Downloads folder. We test its content only.');
    copy = join(downloads, 'saved report.html'); writeFileSync(copy, html);
  } else check('the saved file is on the disk, complete', !!copy);
  await open(pathToFileURL(copy).href);
  await until("return !!document.querySelector('#report h1')", 30, 'saved report');
  check('the saved report opens alone, with the same checksum', await digest() === expected.reads, await digest());
  await click('.ask');
  check('"Explain this" opens', await js("return !document.querySelector('.explain').hidden"));

  // 4. stop, then the example with three genomes
  await open(address);
  await click('#example');
  await until("return document.getElementById('step').textContent.startsWith('Step 2')", 60, 'first steps of the example');
  await click('#stop');
  check('Stop ends the comparison', /was stopped/.test(await until(MESSAGE, 10, 'stop')) && await js("return document.getElementById('progress').hidden"));
  const started = Date.now();
  await click('#example');
  let steps = '';
  await until("const s = document.getElementById('step').textContent; window.last = /^Step/.test(s) ? s : window.last; return !!document.querySelector('#report h1') && document.getElementById('progress').hidden", 400, 'the example');
  steps = await js("return document.getElementById('step').textContent");
  console.log(`      the example took ${Math.round((Date.now() - started) / 1000)} s`);
  check('the example: the expected checksum', await digest() === expected.example, await digest());
  const count = /^Step (\d+) of (\d+)\. Building/.exec(steps);
  check('the steps end at the last number', count && count[1] === count[2], steps);
  await clean('the example');
}

console.log(`${page}  sha256 ${createHash('sha256').update(readFileSync(page)).digest('hex')}`);
const limit = setTimeout(() => { console.log('FAIL  the test did not finish in 12 minutes'); child.kill(); process.exit(1); }, 720000);
try {
  for (let i = 0; ; i++) { await pause(500); try { await call('GET', '/status'); break; } catch (e) { if (i > 40) throw new Error(`the driver does not answer: ${e.message}`); } }
  await tests();
} catch (error) { failed++; console.log(`FAIL  ${error.message}${error.cause ? ` (${error.cause.message})` : ''}`); }
finally {
  if (session) await call('DELETE', session).catch(() => {});
  clearTimeout(limit); child.kill();
}
console.log(failed ? `${failed} FAILED` : 'All passed.');
process.exit(failed ? 1 : 0);
