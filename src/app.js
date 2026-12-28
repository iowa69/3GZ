// app.js - the start page: choose files, run the engine in a background worker, show or save the report.

const $ = id => document.getElementById(id);
const emptyCard = () => ({ fasta: null, reads: [] });
const chosen = { A: emptyCard(), B: emptyCard(), C: emptyCard() };
const partOf = id => document.getElementById(id).textContent;
let running = null;                                        // the comparison that runs now: { stop }. Only one at a time.
let unsaved = false;                                       // is there a report that is not saved yet?

// The worker asks the page for pieces of the files. (Safari does not let a worker read them itself.)
const WORKER_CODE = `
const waiting = new Map(); let ticket = 0;
const remote = ({ id, name, size }) => ({ name, size, read: (from, to) => new Promise((ok, no) => { waiting.set(++ticket, [ok, no]); postMessage({ kind: 'read', ticket, id, from, to }); }) });
onmessage = async ({ data }) => {
  if (data.kind === 'bytes') { const [ok, no] = waiting.get(data.ticket); waiting.delete(data.ticket); data.error ? no(new InputError(data.error)) : ok(new Uint8Array(data.bytes)); return; }
  try {
    const inputs = data.inputs.map(g => ({ fasta: remote(g.fasta), reads: g.reads.map(remote) }));
    const { results, detail } = await compareGenomes(inputs, text => postMessage({ kind: 'progress', text }));
    for (const p of Object.values(detail.pairs)) delete p.alignedA;
    postMessage({ kind: 'done', results, detail });
  } catch (error) { postMessage({ kind: 'failed', expected: error instanceof InputError, text: String(error && error.message), stack: String(error && error.stack) }); }
};`;

const NO_MEMORY = 'This computer does not have enough free memory for these genomes. Close other tabs and programs, and try again. Your files are not damaged.';
const isMemoryError = text => /allocation|out of memory|invalid (typed )?array length|array size/i.test(text);

// Returns { finished: a promise of the results, stop: ends the run }.
function startEngine(genomes, progress) {
  const files = [], register = file => { files.push(file); return { id: files.length - 1, name: file.name, size: file.size }; };
  const address = URL.createObjectURL(new Blob([partOf('engine-code') + WORKER_CODE], { type: 'text/javascript' }));
  let worker, stop;
  const finished = new Promise((resolve, reject) => {
    const end = () => { if (worker) worker.terminate(); URL.revokeObjectURL(address); };
    const refuse = (text, stack) => { end(); const error = isMemoryError(text) ? new InputError(NO_MEMORY) : new Error(text); error.detail = stack; reject(error); };
    stop = () => { end(); reject(new InputError('The comparison was stopped.')); };
    worker = new Worker(address);
    worker.onerror = e => { e.preventDefault(); refuse(e.message || 'The background worker did not start.'); };
    worker.onmessageerror = () => refuse('Array buffer allocation failed: the results did not reach the page.');
    worker.onmessage = async ({ data }) => {
      if (data.kind === 'progress') progress(data.text);
      else if (data.kind === 'read') {
        try { const bytes = await files[data.id].slice(data.from, data.to).arrayBuffer(); worker.postMessage({ kind: 'bytes', ticket: data.ticket, bytes }, [bytes]); }
        catch (error) { worker.postMessage({ kind: 'bytes', ticket: data.ticket, error: `${files[data.id].name}: the browser cannot read this file. Was it moved or changed?` }); }
      } else if (data.kind === 'done') { end(); resolve(data); }
      else if (data.expected) { end(); reject(new InputError(data.text)); }
      else refuse(data.text, data.stack);
    };
    worker.postMessage({ kind: 'start', inputs: genomes.map(g => ({ fasta: register(g.fasta), reads: g.reads.map(register) })) });
  });
  return { finished, stop };
}

// The saved report is one HTML file with the same code, the results and the sequences inside.
function buildReportFile(results, detail) {
  return reportDocument({ css: partOf('report-css'), engine: partOf('engine-code'), report: partOf('report-code') }, results, detail);
}
// 3GZ-report_2026-12-28_name_vs_name.html. Each genome name is cut at a word.
function reportName(results) {
  const cut = file => { const t = file.replace(/(\.(fna|fa|fasta|fas|txt))?(\.gz)?$/i, '').replace(/[^\w.-]+/g, '_'); return t.length <= 20 ? t : t.slice(0, 21).replace(/[_.-][^_.-]*$/, '').slice(0, 20); };
  return `${PROGRAM}-report_${results.made.slice(0, 10)}_${results.genomes.map(g => cut(g.file) || g.label).join('_vs_')}.html`;
}
function saveReport(results, detail) {
  const link = document.createElement('a'), name = reportName(results);
  link.href = URL.createObjectURL(new Blob([buildReportFile(results, detail)], { type: 'text/html' }));
  link.download = name;
  document.body.append(link); link.click(); link.remove();
  setTimeout(() => URL.revokeObjectURL(link.href), 60000);
  unsaved = false;
  return `Report saved as ${name}. Look in your Downloads folder. This file is complete: it opens without 3GZ and without the FASTA files.`;
}

// What the user should do next. "problem" stays on the page until it is solved.
function nextStep() {
  for (const label of 'ABC') if (chosen[label].reads.length && !chosen[label].fasta)
    return { problem: `Genome ${label} has reads (FASTQ) but no assembly (FASTA). Reads alone are not enough. Please add the assembled genome, or clear genome ${label}.` };
  const { A, B, C } = chosen;
  if (C.fasta && !(A.fasta && B.fasta)) return { problem: 'Please fill genome A and genome B first. Genome C is optional.' };
  if (!A.fasta && !B.fasta) return { hint: 'Choose genome A and genome B to start. You can also drop the files on the cards.' };
  if (!A.fasta || !B.fasta) return { hint: `Now choose genome ${A.fasta ? 'B' : 'A'}.` };
  const used = [...'ABC'].filter(l => chosen[l].fasta);
  for (const x of used) for (const y of used) if (x < y && sameFile(chosen[x].fasta, chosen[y].fasta))
    return { ready: true, hint: `Genome ${x} and genome ${y} are the same file (${chosen[x].fasta.name}). Did you choose it twice?` };
  const bases = used.reduce((sum, l) => sum + chosen[l].fasta.size * (/\.gz$/i.test(chosen[l].fasta.name) ? 3.5 : 1), 0);
  if (bases > 2e7) return { ready: true, hint: 'Ready. These genomes are large. 3GZ may need several minutes and up to 4 GB of free memory.' };
  return { ready: true, hint: C.fasta ? 'Ready.' : 'Ready. Genome C is optional.' };
}
const sameFile = (x, y) => x.name === y.name && x.size === y.size && x.lastModified === y.lastModified;

function showFiles() {
  for (const label of 'ABC') {
    const c = chosen[label], card = document.querySelector(`[data-card="${label}"]`);
    $(`fasta-${label}`).textContent = c.fasta ? `${c.fasta.name} (${c.fasta.size < 1e6 ? Math.ceil(c.fasta.size / 1000) + ' kB' : (c.fasta.size / 1e6).toFixed(1) + ' MB'})` : 'No file yet';
    $(`reads-${label}`).textContent = c.reads.length ? c.reads.map(f => f.name).join(', ') : 'No reads (optional)';
    card.classList.toggle('ready', !!c.fasta);
    card.querySelector('[data-clear]').hidden = !c.fasta && !c.reads.length;
    card.querySelectorAll('input, button').forEach(control => { control.disabled = !!running; });
  }
  const next = nextStep();
  $('actions').hidden = !!running; $('progress').hidden = !running;
  $('run').disabled = !next.ready;
  $('hint').textContent = running ? '' : next.hint || '';
  if (next.problem && !running) fail(next.problem);
}
const looksLikeReads = file => /\.(fastq|fq)(\.gz)?$/i.test(file.name);
function addFiles(label, files, kind) {
  if (running) return;                                     // the files of a running comparison do not change
  fail('');
  let placed = false, note = '';
  for (const file of files) {
    if (kind === 'reads' || (kind === 'any' && looksLikeReads(file))) {
      if (chosen[label].reads.some(f => sameFile(f, file))) note = `${file.name} is already in the list of genome ${label}. We did not add it again.`;
      else chosen[label].reads.push(file);
    } else {                                               // several assemblies at once: the others go to the next free cards
      const free = kind === 'any' && placed ? [...'ABC'].find(l => !chosen[l].fasta) : label;
      if (free) chosen[free].fasta = file; else note = `3GZ compares two or three assemblies, and no more. All three cards are full, so we did not add ${file.name}.`;
      placed = true;
    }
  }
  showFiles();
  if (note) fail(note);
}

// The message box. details: text for the professor, if the mistake is ours.
function fail(text, details = '') {
  $('message').hidden = !text; $('message-text').textContent = text;
  $('details').hidden = !details; $('details').value = details;
  for (const label of 'ABC') document.querySelector(`[data-card="${label}"]`).classList.toggle('wrong', !!text && !!chosen[label].fasta && text.startsWith(chosen[label].fasta.name + ':'));
}

async function run(genomes) {
  if (running) return;
  const started = Date.now(), total = stepCount(genomes);
  let step = 0, last = '', lastTime = started;
  const progress = text => {
    const title = text.split(':')[0];
    if (title !== last) { step++; last = title; }
    lastTime = Date.now();
    $('step').textContent = `Step ${step} of ${total}. ${text}`; $('done').max = total; $('done').value = step - 1;
  };
  const clock = setInterval(() => {
    $('seconds').textContent = Math.round((Date.now() - started) / 1000) + ' s';
    $('wait').textContent = Date.now() - lastTime > 90000 ? 'This step takes longer than usual. Large or distant genomes need more time. You can wait, or stop.' : 'Keep this tab open.';
  }, 500);
  fail(''); $('seconds').textContent = '0 s'; $('step').textContent = 'Starting'; $('done').value = 0;
  try {
    running = startEngine(genomes, progress);
    showFiles();
    $('progress').scrollIntoView({ block: 'nearest' });
    const { results, detail } = await running.finished;
    progress('Building the report');
    await new Promise(ok => setTimeout(ok, 30));           // let the browser show this step first
    const now = new Date(), two = n => String(n).padStart(2, '0');
    results.made = `${now.getFullYear()}-${two(now.getMonth() + 1)}-${two(now.getDate())} ${two(now.getHours())}:${two(now.getMinutes())}`;
    $('report').hidden = false;
    renderReport($('report'), results, detail, { onSave: () => saveReport(results, detail) });
    $('start').hidden = true; unsaved = true;
    window.scrollTo(0, 0);
    document.title = `${PROGRAM} report`;
  } catch (error) {
    $('report').hidden = true; $('report').textContent = '';
    if (error instanceof InputError) fail(error.message);
    else if (isMemoryError(String(error.message))) fail(NO_MEMORY);
    else {
      fail('3GZ stopped because of an error inside 3GZ. This is our mistake, not yours. Your files are not damaged. Please copy the text below and send it to your professor.',
        [`3GZ ${VERSION}, step ${step} of ${total}: ${last}`, `Browser: ${navigator.userAgent}`, ...genomes.map((g, i) => `Genome ${'ABC'[i]}: ${[g.fasta, ...g.reads].map(f => `${f.name} (${f.size} bytes)`).join(', ')}`), `Error: ${error.message}`, error.detail || error.stack || ''].join('\n'));
      console.error(error);
    }
  } finally { clearInterval(clock); running = null; refresh(); }
}
// After a run: show the buttons again, but keep the message of the run on the page.
function refresh() { const text = $('message-text').textContent, details = $('details').value; showFiles(); if (text) fail(text, details); }

function startPage() {
  for (const card of document.querySelectorAll('[data-card]')) {
    const label = card.dataset.card;
    card.querySelectorAll('input').forEach(input => { input.onchange = () => { addFiles(label, input.files, input.dataset.kind); input.value = ''; }; });
    card.ondragover = e => { e.preventDefault(); if (!running) card.classList.add('over'); };
    card.ondragleave = () => card.classList.remove('over');
    card.ondrop = e => { e.preventDefault(); card.classList.remove('over'); addFiles(label, e.dataTransfer.files, 'any'); };
    card.querySelector('[data-clear]').onclick = () => { chosen[label] = emptyCard(); fail(''); showFiles(); };
  }
  // A file dropped next to a card must not replace this page in the browser.
  window.addEventListener('dragover', e => e.preventDefault());
  window.addEventListener('drop', e => { if (!e.target.closest || !e.target.closest('[data-card]')) { e.preventDefault(); if (!$('start').hidden && !running) fail('Please drop the file on one of the three genome cards.'); } });
  // The browser asks before it closes or reloads a page with a running comparison or an unsaved report.
  window.addEventListener('beforeunload', e => { if (running || unsaved) { e.preventDefault(); e.returnValue = ''; } });
  $('run').onclick = () => run([...'ABC'].map(l => chosen[l]).filter(g => g.fasta).map(g => ({ fasta: g.fasta, reads: [...g.reads] })));
  $('stop').onclick = () => { if (running) running.stop(); };
  $('details').onclick = () => $('details').select();
  $('example').onclick = () => run([...document.querySelectorAll('script[data-example]')].map(s => ({ fasta: new File([fromBase64(s.textContent.trim())], s.dataset.example), reads: [] })));
  showFiles();
}

// Old browsers: if a part of the code did not load, the message "too-old" stays on the page.
if (typeof compareGenomes === 'function' && typeof renderReport === 'function' && typeof Worker === 'function' && typeof File === 'function' && typeof Blob.prototype.arrayBuffer === 'function') {
  $('too-old').remove();
  startPage();
}
