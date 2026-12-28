// report.js - the page: navigation, drawing part by part, buttons, links, hover text and keyboard.
// The content is in the other files: core.js (shared context R) and one file for each part.

function renderReport(root, results, detail) {
  const R = createContext(results, detail), PAGE = pageParts(R), made = new Map();
  const part = id => { if (!made.has(id)) made.set(id, PARTS[id](R)); return made.get(id); };
  let allOpen = false;                                    // the reader wants every explanation open
  const calm = () => (matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth');
  const problem = error => `<div class="locked"><b>3GZ could not draw this part.</b> This is an error in 3GZ, not in your files. Please tell us this message: ${esc(error.message)}</div>`;

  root.innerHTML = `<nav class="rail" aria-label="Parts of the report"><p class="brand"><b>3GZ</b>Trio Genome Zoom<span class="sign">${AUTHOR.replace(', ', '<br>')}</span></p><ol>${PAGE.map(([id, name, r]) => `<li><a href="#${id}"><span class="dot" style="--w:${r}px;width:${r}px;height:${r}px"></span>${name}</a></li>`).join('')}</ol>
      <p class="legend"><span class="key"><i style="background:${COLOR.same}"></i>same</span><span class="key"><i style="background:${COLOR.diff}"></i>different</span></p></nav>
    <div class="page">${PAGE.map(([id]) => `<section id="${id}" data-wait></section>`).join('')}<footer class="sign">3GZ - Trio Genome Zoom. ${AUTHOR}</footer></div><div class="tip" role="status" hidden></div>`;
  const links = new Map([...root.querySelectorAll('.rail a')].map(a => [a.getAttribute('href').slice(1), a]));
  const spy = typeof IntersectionObserver === 'undefined' ? null : new IntersectionObserver(entries => { for (const e of entries) if (e.isIntersecting) { links.forEach(a => a.removeAttribute('aria-current')); links.get(e.target.id)?.setAttribute('aria-current', 'true'); } }, { rootMargin: '-20% 0px -70% 0px' });

  // ----- drawing. Part by part, so the browser never stops for long. While a part waits, it has the mark "data-wait" -----
  // New graphs get the keyboard, and their explanation is open if the reader wants all of them open.
  function ready(box) {
    box.querySelectorAll('svg:not([aria-hidden])').forEach(s => { if (s.querySelector('[data-tip]')) s.setAttribute('tabindex', '0'); });
    if (allOpen) box.querySelectorAll('.ask.explain[aria-expanded="false"]').forEach(b => b.click());
  }
  function put(id) {
    let html;
    try { html = part(id).draw(); } catch (error) {        // say it in the page, and still give the error to the browser
      html = `<section id="${id}">${problem(error)}</section>`;
      setTimeout(() => { throw error; }, 0);
    }
    const old = document.getElementById(id), above = old.getBoundingClientRect().bottom <= 0;
    old.outerHTML = html;
    const now = document.getElementById(id);
    ready(now);
    try { part(id).after?.(now); } catch (error) { setTimeout(() => { throw error; }, 0); }
    if (spy) spy.observe(now);
    if (above) window.scrollBy({ top: now.offsetHeight, behavior: 'instant' });   // the text that the reader sees now must not move
  }
  const steps = PAGE.flatMap(([id]) => [...(id === 'events' ? R.labels.map(l => () => R.search(l)) : []), () => put(id)]);
  (function next() {
    const step = steps.shift();
    if (step) { setTimeout(next, 0); step(); return; }     // the next step is planned first, so an error in one part cannot stop the others
    if (location.hash.length > 1 && !window.scrollY) reveal(decodeURIComponent(location.hash.slice(1)));
  })();
  // "More graphs and tables": drawn when the reader opens it for the first time
  function fill(box) {
    if (box.dataset.done || !box.dataset.more) return;
    box.dataset.done = '1';
    const inner = box.querySelector('div');
    for (const [ids, make] of R.later.get(box.dataset.more)) {
      let html;
      try { html = make(); } catch (error) { html = `<div id="${ids.split(' ')[0]}">${problem(error)}</div>`; setTimeout(() => { throw error; }, 0); }
      inner.insertAdjacentHTML('beforeend', html);
    }
    ready(inner);
  }
  root.addEventListener('toggle', event => { if (event.target.matches?.('details.extra') && event.target.open) fill(event.target); }, true);
  // Goes to a graph or a table, also if it is in a closed box
  function reveal(id) {
    if (!document.getElementById(id)) for (const [name, items] of R.later) if (items.some(q => q[0].split(' ').includes(id))) { const box = root.querySelector(`[data-more="${name}"]`); if (box) { fill(box); box.open = true; } }
    const target = document.getElementById(id);
    if (!target) return false;
    for (let box = target.closest('details'); box; box = box.parentElement.closest('details')) box.open = true;
    target.scrollIntoView({ behavior: calm() });
    return true;
  }
  window.addEventListener('hashchange', () => reveal(decodeURIComponent(location.hash.slice(1))));

  // ----- files -----
  function saveFile(name, content) {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([content], { type: 'text/tab-separated-values' }));
    link.download = `${PROGRAM}_${name}.tsv`; document.body.append(link); link.click(); link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 60000);
  }
  // Tables as TSV: plain numbers, without the commas that make them easy to read
  const plain = t => String(t).trim().replace(/\s+/g, ' ').replace(/(\d),(?=\d{3}(?!\d))/g, '$1');
  const cellText = c => { const copy = c.cloneNode(true); copy.querySelectorAll('br').forEach(b => b.replaceWith(' ')); copy.querySelectorAll('.note-of').forEach(q => q.replaceWith(` (${q.textContent})`)); return plain(copy.textContent); };
  const tableText = t => { const rows = [...t.rows].map(r => [...r.cells].map(cellText)), wide = Math.max(...rows.map(r => r.length)); return rows.map(r => r.concat(Array(wide - r.length).fill(''))); };   // the name of a group fills only the first column
  function saveTable(button) {
    const name = button.dataset.table, all = button.hasAttribute('data-full') ? R.full.get(name) : null, tables = [...button.parentElement.querySelectorAll('table')];
    const rows = all ? [all.head, ...all.rows()].map(r => r.map(c => plain(String(c).replace(/<br>/g, ' ').replace(/<\/?[a-z][^>]*>/g, '')))) : tables.length === 1 ? tableText(tables[0])
      : tables.flatMap((t, i) => tableText(t).slice(i ? 1 : 0).map((r, j) => [i || j ? t.closest('[data-part]')?.dataset.part ?? '' : 'Genomes', ...r]));   // several tables in one box: a first column says which genomes
    saveFile(`${R.labels.join('')}_${name}`, rows.map(r => r.join('\t')).join('\n') + '\n');
  }

  // ----- clicks -----
  const openPlace = go => { const [k, p] = go.split(':'); if (!R.openPlace || !R.isOpen(k)) return; R.openPlace(k, Number(p)); };
  const toZoom = () => document.getElementById('fig-zoom')?.scrollIntoView({ behavior: calm() });
  root.onclick = event => {
    const t = event.target, button = t.closest('button'), link = t.closest('a[href^="#"]');
    if (link) { const id = decodeURIComponent(link.getAttribute('href').slice(1)); if (reveal(id)) { event.preventDefault(); history.pushState(null, '', '#' + encodeURIComponent(id)); } return; }
    if (button?.classList.contains('ask')) { const box = document.getElementById(button.getAttribute('aria-controls')), open = box.hidden; box.hidden = !open; button.setAttribute('aria-expanded', open); button.textContent = open ? button.dataset.close : button.dataset.name; return; }
    if (button?.hasAttribute('data-all')) { allOpen = !allOpen; button.textContent = allOpen ? 'Close all explanations' : 'Open all explanations'; root.querySelectorAll('.ask.explain').forEach(b => { if ((b.getAttribute('aria-expanded') === 'true') !== allOpen) b.click(); }); return; }
    if (button?.hasAttribute('data-every')) {
      const boxes = [...root.querySelectorAll('details.extra')], open = boxes.some(b => !b.open);
      button.textContent = open ? 'Close all graphs and tables' : 'Open all graphs and tables';
      (function next() { const box = boxes.shift(); if (!box) return; setTimeout(next, 0); if (open) fill(box); box.open = open; })(); return;
    }
    if (button?.hasAttribute('data-goto')) { R.typedPlace(); return; }
    if (button?.dataset.step) { R.nextPlace(Number(button.dataset.step)); return; }
    if (button?.dataset.table) { saveTable(button); return; }
    if (button?.dataset.download) { const k = button.dataset.k, make = { variants: variantsTsv, blocks: blocksTsv, segments: segmentsTsv }[button.dataset.download]; saveFile(`${k}_${button.dataset.download}`, make(k, R.D(k), R.seqOf(k[0]), R.seqOf(k[1]), R.orfsOf(k[0]))); return; }
    const go = t.closest('[data-go]');
    if (go) { openPlace(go.dataset.go); if (!go.closest('#zoomer')) toZoom(); return; }
    const graph = t.closest('svg[data-click]');
    if (graph && R.openPlace) {
      const box = graph.getBoundingClientRect(), q = graph.dataset, x = graph.viewBox.baseVal.width * (event.clientX - box.left) / box.width - Number(q.x0), l = q.click[0], p = Number(q.first || 1) + Math.floor(x * Number(q.per));
      if (x < 0 || p > R.span(l)) return;
      R.openPlace(q.click, p); if (!graph.closest('#zoomer')) toZoom();
    }
  };

  // ----- hover text. With the keyboard: Tab to a graph, then the arrow keys go from mark to mark -----
  let marked = null;
  function showTip(target, x, y) {
    const tip = root.querySelector('.tip');
    if (marked) marked.classList.remove('marked');
    marked = null; tip.hidden = !target;
    if (!target) return;
    tip.textContent = target.dataset.tip;
    tip.style.left = Math.max(4, Math.min(window.innerWidth - tip.offsetWidth - 12, x + 16)) + 'px';
    tip.style.top = Math.max(4, Math.min(window.innerHeight - tip.offsetHeight - 8, y + 18)) + 'px';
  }
  root.onmousemove = event => showTip(event.target.closest?.('[data-tip]'), event.clientX, event.clientY);
  root.addEventListener('focusout', () => showTip(null));
  root.onkeydown = event => {
    const graph = event.target.closest?.('svg[tabindex]'), step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
    if (graph && step) {
      const marks = [...graph.querySelectorAll('[data-tip]')], at = marks.indexOf(marked), next = marks[at < 0 ? (step > 0 ? 0 : marks.length - 1) : Math.max(0, Math.min(marks.length - 1, at + step))];
      if (!next) return;
      event.preventDefault();
      const box = next.getBoundingClientRect();
      showTip(next, box.left + box.width / 2, Math.min(box.bottom, window.innerHeight - 60));
      marked = next; next.classList.add('marked'); return;
    }
    if (event.key === 'Escape') { showTip(null); return; }
    if (event.key !== 'Enter') return;
    if (graph && marked?.dataset.go) { openPlace(marked.dataset.go); toZoom(); return; }
    if (event.target.id === 'goto') { R.typedPlace(); return; }
    if (event.target.matches('tr[data-go]')) event.target.click();
  };
}
