// zoom.js - level 4: from the whole genome down to one base, with all genomes in rows.
//
// The open place is the only state of this part: a genome (ref) and a base of it (focus). Other parts open a place with
// R.openPlace("AB", position): the position is always a base of the first genome of the pair.
PARTS.landscape = R => {
  const { G, labels, three, pairNames, openPairs, genome, seqOf, orfsOf, P, D, isOpen, badge, pairBadges, who, once, spread, gaps, genesIn, geneNames, windowPlace, topWindows, snpRate, rateText,
    span, xOf, where, cell, strandSign, across, goTo, goMark, placeTicks, effectWords, zoneWords, amino, cite, farWords, density, track, rateTip, highest, poissonRows,
    figure, noGraph, panel, none, together, pairTables, wideTable, explain, method, section } = R;
  const REGION = 40000, LETTERS = 64;
  let ref = 'A', focus = 1, step = -1;                     // step = the place in the list of differences, -1 if the reader chose another place
  const others = () => labels.filter(l => l !== ref), pairOf = l => (ref < l ? ref + l : l + ref), at = (k, v) => (k[0] === ref ? v.a : v.b);

  // Every place of genome l where another genome differs, in order. One entry can hold a difference of two pairs.
  const differences = l => once('differences ' + l, () => {
    const all = [];
    for (const k of openPairs) if (k[0] === l) for (const v of D(k).variants) all.push({ p: v.a, sort: v.type * 1e9 + v.length, seen: [[k, v]] });
    all.sort((x, y) => x.p - y.p || x.sort - y.sort);
    return all.filter((q, i) => { const last = all[i - 1]; if (!last || last.p !== q.p || last.sort !== q.sort || last.seen[0][0] === q.seen[0][0]) return true; last.seen.push(...q.seen); return false; });
  });
  const isFew = k => P(k).snps <= 200;
  const highestOf = list => Math.max(1, ...list.filter(k => !isFew(k)).map(k => highest(density(k).rate)));

  // ----- the three views -----
  function wholeView() {
    const shown = openPairs.filter(k => k[0] === ref), high = highestOf(shown);
    let s = '', y = 0;
    for (const k of shown) {
      const { rate, part, bars } = density(k), base = y + 92, w = 1000 / bars;
      s += text(0, y + 14, `${k[0]} and ${k[1]}: ${many(P(k).snps, 'SNP')}${isFew(k) && P(k).snps ? '. Each line is one SNP.' : ''}`, 'start', 'axis');
      s += isFew(k) ? D(k).variants.filter(v => v.type === SNP).map(v => line(xOf(ref, v.a, 1000), y + 24, xOf(ref, v.a, 1000), base, COLOR.diff, 2)).join('') : track(ref, rate, { top: y + 24, base, high }).s;
      part.forEach((v, i) => { s += rect(i * w, base + 4, w, 14, COLOR.same); if (v < 0.995) s += rect(i * w, base + 4, w, 14 * (1 - v), COLOR[ref]); });
      const tip = rateTip(ref, rate, ' SNPs per 1,000 aligned bases');
      for (let i = 0; i < bars; i++) s += rect(i * w, y + 20, w, 98, 'transparent', tip(i));
      y += 122;
    }
    s += placeTicks(ref, y + 14) + `<rect class="lens" data-lens="${ref}" data-x0="0" data-per="${span(ref) / 1000}" data-size="${REGION}" y="18" height="${y - 20}" x="0" width="9"/>`;
    return `<p class="viewname">The whole genome ${ref}: SNPs per 1,000 aligned bases${shown.length > 1 ? ', with the same scale for all pairs' : ''}. Below the bars: grey = aligned, colour of ${ref} = not aligned.</p>` + svg(1000, y + 20, `SNP density along genome ${ref}`, s, `data-click="${ref}" data-x0="0" data-per="${span(ref) / 1000}"`);
  }
  const funnel = (x1, x2) => `<svg class="funnel" viewBox="0 0 1000 20" preserveAspectRatio="none" aria-hidden="true"><polygon points="${x1},0 ${x2},0 1000,20 0,20"/></svg>`;
  function regionBounds() {
    const g = seqOf(ref), c = g.contigs[contigAt(g, focus)], size = Math.min(REGION, c.length), from = Math.max(c.start, Math.min(c.start + c.length - size, focus - (size >> 1)));
    return [from, from + size];
  }
  function regionView() {
    const [from, to] = regionBounds(), W = 1000, x = v => W * (Math.max(from, Math.min(to, v)) - from) / (to - from);
    let s = '', y = 0;
    for (const l of others()) {
      const k = pairOf(l), first = k[0] === ref;
      let snps = 0, indels = 0, marks = '';
      if (isOpen(k)) for (const v of D(k).variants) {
        const p = at(k, v);
        if (p < from || p >= to) continue;
        const extra = v.type === INS ? k[1] : k[0];          // the genome that has the extra bases
        if (v.type === SNP) { snps++; marks += rect(x(p) - 0.6, y + 34, 1.3, 26, COLOR.diff); }
        else { indels++; const q = x(p), up = extra !== ref; if (!up && v.length > 200) marks += rect(q, y + 62, x(p + v.length) - q, 18, COLOR[ref]); marks += `<path d="M${q - 5} ${up ? y + 33 : y + 22}h10l-5 ${up ? -11 : 11}z" fill="${COLOR[extra]}"/>`; }
      }
      s += text(0, y + 14, isOpen(k) ? `${ref} and ${l}: ${many(snps, 'SNP')}, ${many(indels, 'indel')}` : `${ref} and ${l}: too different to align`, 'start', 'axis') + rect(0, y + 62, W, 18, isOpen(k) ? COLOR[ref] : '#fff', '', isOpen(k) ? '' : `stroke="${COLOR.soft}"`);
      if (isOpen(k)) for (const v of D(k).blocks) { const start = first ? v.a : v.forwardB, end = start + (first ? v.lengthA : v.lengthB); if (start < to && end > from) s += rect(x(start), y + 62, x(end) - x(start), 18, COLOR.same); }
      s += marks; y += 90;
    }
    for (const i of genesIn(ref, from, to)) {
      const o = orfsOf(ref)[i], x1 = x(o.start), x2 = x(o.end), top = o.strand ? y + 28 : y + 6, tip = Math.min(8, (x2 - x1) / 2);
      s += `<path d="${o.strand ? `M${x2} ${top}V${top + 18}H${x1 + tip}L${x1} ${top + 9}L${x1 + tip} ${top}Z` : `M${x1} ${top}V${top + 18}H${x2 - tip}L${x2} ${top + 9}L${x2 - tip} ${top}Z`}" fill="#EDF0F5" stroke="${COLOR.soft}" data-tip="Predicted protein ${i + 1} of ${ref}, ${num((o.end - o.start) / 3 - 1)} amino acids, strand ${strandSign(o.strand)}"/>`;
    }
    s += text(0, y + 68, where(ref, from), 'start', 'tick') + text(W, y + 68, where(ref, to - 1), 'end', 'tick') + `<rect class="lens" x="${Math.max(0, x(focus) - 4)}" y="18" width="8" height="${y + 30}"/>`;
    return `<p class="viewname">${num(to - from)} bases of genome ${ref}: SNPs (lines), indels (triangles) and predicted proteins (arrows).</p>` + svg(W, y + 76, 'One region of the genome', s, `data-click="${ref}" data-x0="0" data-per="${(to - from) / 1000}" data-first="${from}"`);
  }
  // The columns of the alignment around the place: { p, codes: { A, B, C } }. -1 = no base here (gap), null = not aligned here.
  function columns() {
    const g = seqOf(ref), c = g.contigs[contigAt(g, focus)], list = others().filter(l => isOpen(pairOf(l)));
    const base = (l, q) => { const code = seqOf(l).seq[q.p]; return q.strand && code < 4 ? 3 - code : code; };
    const find = p => Object.fromEntries(list.map(l => [l, across(pairOf(l), ref, p)]));
    const column = (p, near) => ({ p, codes: { [ref]: g.seq[p], ...Object.fromEntries(list.map(l => [l, !near[l] ? null : near[l].p === null ? -1 : base(l, near[l])])) } });
    // the bases that only other genomes have, between the base p (near) and the next base (then)
    const between = (near, then) => {
      const extra = list.map(l => { const u = near[l], v = then[l]; if (!u || !v || u.p === null || v.p === null || u.block !== v.block) return []; const way = u.strand ? -1 : 1, n = Math.abs(v.p - u.p) - 1; return Array.from({ length: Math.min(n, LETTERS) }, (_, i) => base(l, { p: u.p + way * (i + 1), strand: u.strand })); });
      return Array.from({ length: Math.max(0, ...extra.map(q => q.length)) }, (_, i) => ({ p: -1, codes: { [ref]: -1, ...Object.fromEntries(list.map((l, j) => [l, i < extra[j].length ? extra[j][i] : near[l] ? -1 : null])) } }));
    };
    const here = find(focus), left = [], right = [column(focus, here)];
    for (let p = focus - 1, then = here; p >= c.start && left.length < LETTERS / 2; p--) { const near = find(p); left.unshift(column(p, near), ...between(near, then)); then = near; }
    for (let p = focus + 1, near = here; p < c.start + c.length && right.length < LETTERS / 2; p++) { const then = find(p); right.push(...between(near, then), column(p, then)); near = then; }
    return left.slice(-LETTERS / 2).concat(right.slice(0, LETTERS / 2));
  }
  function letterView() {
    const cols = columns(), rows = labels.filter(l => l === ref || isOpen(pairOf(l)));
    const odd = (c, l) => {                                 // does this genome differ here? With three bases, only the one that is alone is marked
      const code = c.codes[l], rest = rows.filter(m => m !== l && c.codes[m] !== null && c.codes[m] >= 0 && c.codes[m] < 4);
      if (code === null || code < 0 || code > 3 || !rest.length) return '';
      const same = rest.filter(m => c.codes[m] === code).length;
      return same === 0 || (rest.length > 1 && same < rest.length && rows.length === 2) ? ' diff' : '';
    };
    const tile = (c, l) => { const code = c.codes[l], here = c.p === focus ? ' here' : '', lone = code !== null && code >= 0 && rows.every(m => m === l || c.codes[m] === null || c.codes[m] < 0) && rows.some(m => c.codes[m] === -1);
      return code === null ? `<i class="off${here}"></i>` : code < 0 ? `<i class="gap${here}">-</i>` : `<i class="${code === 0 || code === 2 ? 'pu' : code < 4 ? 'py' : 'n'}${here}${lone ? ' lone' + l : odd(c, l)}">${BASES[code]}</i>`; };
    const row = l => `<div class="row">${badge(l)}${cols.map(c => tile(c, l)).join('')}</div>`;
    const first = cols.find(c => c.p >= 0), last = [...cols].reverse().find(c => c.p >= 0), off = rows.filter(l => cols.every(c => c.codes[l] === null)), far = labels.filter(l => !rows.includes(l));
    const list = differences(ref), here = list.filter(q => q.p === focus), chosen = step >= 0 && list[step]?.p === focus ? [list[step]] : here, near = list.filter(q => q.p >= first.p && q.p <= last.p).length - chosen.length;
    return `<p class="viewname">${cols.length} columns, ${cell(ref, first.p)} to ${cell(ref, last.p)} of genome ${ref}. Square: purine (A, G). Round: pyrimidine (C, T).</p>
      <div class="letters">${[ref, ...rows.filter(l => l !== ref)].sort().map(row).join('')}</div>
      ${off.length ? `<p>This place of genome ${ref} is not aligned with ${listOf(off.map(l => `genome ${l}`))}.</p>` : ''}${far.length ? `<p>${listOf(far.map(l => `Genome ${l}`))} ${isAre(far.length)} too different from genome ${ref} to align base by base.</p>` : ''}
      <div class="calls">${chosen.length ? chosen.flatMap(q => q.seen).map(([k, v]) => `<p>${pairBadges(k)} ${describe(k, v)}</p>`).join('') : '<p>No difference at the selected base.</p>'}${near > 0 ? `<p>This view has ${many(near, chosen.length ? 'more difference' : 'difference')}. Level 6 lists them.</p>` : ''}</div>`;
  }
  function describe(k, v) {
    const p = P(k), a = cell(p.first, v.a), effect = v.orf >= 0 ? ` Protein ${num(v.orf + 1)}${v.type === SNP && v.codon ? `, codon ${num(v.codon)}: ${amino(v.aaFrom)} to ${amino(v.aaTo)}` : ''} (${effectWords(v)}).` : ' Outside predicted proteins.';
    const what = v.type === SNP ? `SNP at ${a}: base ${BASES[v.ref]} in genome ${p.first}, base ${BASES[v.alt]} in genome ${p.second}.` : `${v.type === INS ? 'Insertion' : 'Deletion'} at ${a}: ${many(v.length, 'base')} only in genome ${v.type === INS ? p.second : p.first}.${v.last > v.a ? ` The same change can also be written up to ${many(v.last - v.a, 'base')} to the right.` : ''}`;
    const reads = [['readA', p.first], ['readB', p.second]].filter(([k]) => v[k]).map(([k, l]) => ` Reads of ${l}: ${VERDICT[v[k]]}${(v[k + 'Own'] ?? -1) >= 0 && (v[k + 'Other'] ?? -1) >= 0 ? ` (${v[k + 'Own']} show the own allele, ${v[k + 'Other']} the other)` : ''}.`).join('');
    return what + effect + (v.zone ? ` Note: ${zoneWords(v.zone)}.` : '') + reads;
  }

  // ----- moving to a place -----
  function show(first = false) {
    const root = document.getElementById('zoomer');
    if (!root) return;
    if (first || root.dataset.ref !== ref) { root.innerHTML = '<div></div><div></div><div></div><div></div><div></div>'; root.dataset.ref = ref; root.children[0].innerHTML = wholeView(); }
    const [from, to] = regionBounds(), x1 = xOf(ref, from, 1000), x2 = Math.max(x1 + 4, xOf(ref, to, 1000)), m = 1000 * (focus - from) / (to - from);
    root.children[1].innerHTML = funnel(x1, x2); root.children[2].innerHTML = regionView(); root.children[3].innerHTML = funnel(m - 4, m + 4); root.children[4].innerHTML = letterView();
    root.querySelectorAll('svg:not([aria-hidden])').forEach(s => s.setAttribute('tabindex', '0'));
    // the yellow marks in this graph and in the dot plots
    document.querySelectorAll('[data-lens]').forEach(q => { const l = q.dataset.lens, per = Number(q.dataset.per), size = Number(q.dataset.size || 0) / per; q.setAttribute('visibility', l === ref ? 'visible' : 'hidden'); if (l === ref) { q.setAttribute('x', ((size ? x1 : Number(q.dataset.x0) + (focus - 1) / per)).toFixed(1)); if (size) q.setAttribute('width', (x2 - x1).toFixed(1)); } });
  }
  function moveTo(l, p) {
    const g = seqOf(l), c = g.contigs[contigAt(g, Math.max(1, p))];
    ref = l; focus = Math.max(c.start, Math.min(c.start + c.length - 1, Math.round(p))); step = differences(ref).findIndex(q => q.p === focus);
    show();
  }
  // k = "AB", or one genome: "A". A place of genome B or C moves to the partner in genome A, if there is one: there all genomes are in rows.
  R.openPlace = (k, p) => {
    const l = k[0], home = l !== 'A' && isOpen('A' + l) ? across('A' + l, l, Math.round(p)) : null;
    if (home && home.p !== null) moveTo('A', home.p); else moveTo(l, p);
  };
  R.nextPlace = by => {
    const list = differences(ref);
    let i = step >= 0 ? step + by : by > 0 ? list.findIndex(q => q.p > focus) : list.length - 1 - [...list].reverse().findIndex(q => q.p < focus);
    if (step < 0 && by < 0 && !list.some(q => q.p < focus)) i = -1;
    if (!list[i]) return;
    step = i; focus = list[i].p; show();
  };
  // "Go to position": a number, or contig name:number. Wrong input gets an answer, never silence.
  R.typedPlace = () => {
    const input = document.getElementById('goto'), note = document.getElementById('goto-note'), g = seqOf(ref), m = /^(?:(.+):)?\s*(\d[\d, ]*)$/.exec(input.value.trim());
    const say = t => { note.textContent = t; };
    if (!m) return say(`Please type a position, for example 120000${g.contigs.length > 1 ? ` or ${g.contigs[0].name}:500` : ''}.`);
    const c = m[1] ? g.contigs.find(q => q.name.toLowerCase() === m[1].trim().toLowerCase()) : g.contigs[0], p = Number(m[2].replace(/[, ]/g, ''));
    if (!c) return say(`Genome ${ref} has no contig with the name "${m[1]}".`);
    if (p < 1 || p > c.length) return say(`${g.contigs.length > 1 ? c.name : 'Genome ' + ref} has positions 1 to ${num(c.length)}.`);
    say(''); moveTo(ref, c.start + p - 1);
  };
  // The first place: the first SNP in the window with most SNPs
  function firstPlace() {
    const k = [...openPairs].filter(q => D(q).variants.length).sort((x, y) => P(y).snps - P(x).snps)[0];
    if (!k) { const g = seqOf(ref), c = g.contigs[0]; return ['A', c.start + (c.length >> 1)]; }
    const w = P(k).windows;
    let best = -1;
    w.snps.forEach((v, i) => { if (v > 0 && (best < 0 || v > w.snps[best])) best = i; });
    if (best < 0) return [k, Math.max(1, D(k).variants[0].a)];
    const start = windowPlace(k, best).from, v = D(k).variants.find(q => q.type === SNP && q.a >= start);
    return [k, v ? v.a : start];
  }

  // ----- graphs of all pairs -----
  const densityFigure = () => {
    const high = highestOf(openPairs);
    return together('fig-density', { name: `SNPs per 1,000 aligned bases along the genome: ${listOf(openPairs.map(k => `the mean is ${rateText(snpRate(P(k)))} for ${k[0]} and ${k[1]}`))}`, key: 'density',
      words: `${three ? 'All panels have the same scale. The horizontal axis is the first genome of the pair. ' : ''}The numbers mark the windows with most SNPs (ten at most). They are in the table "Windows with most SNPs" below.` }, k => {
      const p = P(k), a = k[0], top = topWindows(k), few = isFew(k);
      if (!p.snps) return none(`There is no SNP between ${a} and ${k[1]}. We compared ${num(p.matches)} bases.`);
      if (few) {
        let s = D(k).variants.filter(v => v.type === SNP).map(v => { const x = xOf(a, v.a, 1000); return line(x, 14, x, 70, COLOR.diff, 2) + `<rect x="${(x - 5).toFixed(1)}" y="10" width="10" height="62" fill="transparent"${goMark(k, v.a)} data-tip="${esc(`SNP at ${where(a, v.a)} in ${a}`)}"/>`; }).join('');
        s += line(0, 70, 1000, 70, COLOR.soft, 1.5) + placeTicks(a, 90);
        return panel(`${many(p.snps, 'SNP')}. Each line is one SNP`, '', svg(1000, 96, `The SNPs along genome ${a}`, s));
      }
      // the numbers 1 to 10 stand in rows above the graph, so that they never cover each other
      const { rate, bars } = density(k), rows = [], marks = [...top].sort((u, v) => u.from - v.from).map(w => { const x = Math.min(988, Math.max(12, xOf(a, (w.from + w.to) / 2, 1000))); let r = 0; while (rows[r] !== undefined && x - rows[r] < 26) r++; rows[r] = x; return { ...w, x, r }; });
      const above = rows.length * 24 + 8, base = above + (three ? 100 : 170), t = track(a, rate, { top: above, base, high, tip: rateTip(a, rate, ' SNPs per 1,000 aligned bases') });
      let s = t.s;
      for (const m of marks) s += line(m.x, m.r * 24 + 22, m.x, base - 2, COLOR.ink, 1, 'stroke-dasharray="2 4" pointer-events="none"') + `<g${goMark(k, m.from)} data-tip="${esc(`Number ${m.rank}: ${many(m.snps, 'SNP')} in the window from ${where(a, m.from)}`)}"><circle cx="${m.x.toFixed(1)}" cy="${m.r * 24 + 12}" r="11" fill="${COLOR.ink}"/><text x="${m.x.toFixed(1)}" y="${m.r * 24 + 17}" text-anchor="middle" class="onfill">${m.rank}</text></g>`;
      s += line(0, base, 1000, base, COLOR.soft, 1.5) + placeTicks(a, base + 20);
      return panel(`${many(p.snps, 'SNP')}. Each bar is ${bars === 500 ? '1/500 of the genome' : 'one window'}. The highest window has ${num(top[0]?.snps ?? 0)}`, '', svg(1000, base + 26, `SNP density along genome ${a}`, s));
    });
  };
  const windowTables = () => pairTables('tab-windows', 'Windows with most SNPs', 'Windows of 1,000 bases, ten at most. Click a row to see its first base above. The genes are the numbers of the predicted proteins.', k => {
    const top = topWindows(k), a = k[0];
    if (!top.length) return none(`There is no SNP between ${a} and ${k[1]}.`);
    const w = P(k).windows, head = ['No.', `Position in ${a}`, 'SNPs', 'Indels', 'Aligned bases', 'Identity', `Genes of ${a}`];
    const all = { count: w.snps.length, head: ['Contig', 'From', 'To', 'SNPs', 'Indels', 'Aligned bases'], rows: () => w.snps.map((n, i) => { const q = windowPlace(k, i), g = seqOf(a), c = g.contigs[contigAt(g, q.from)]; return [c.name, q.from - c.start + 1, q.to - c.start, n, w.indels[i], w.aligned[i]]; }) };
    return { head, all, rows: top.map(q => ({ go: goTo(k, q.from), cells: [q.rank, `${cell(a, q.from)} to ${cell(a, q.to - 1)}`, num(q.snps), num(q.indels), num(q.aligned), identityText(100 - 100 * q.snps / q.aligned), geneNames(genesIn(a, q.from, q.to))] })) };
  });
  function identityFigure(k) {
    const w = P(k).windows, low = 80, bins = Array.from({ length: 41 }, (_, i) => ({ from: low + i * 0.5, value: 0 }));
    let used = 0, perfect = 0;
    w.aligned.forEach((n, i) => { if (n < 500) return; used++; const id = 100 - 100 * w.snps[i] / n; if (w.snps[i] === 0) perfect++; bins[Math.max(0, Math.min(40, Math.floor((id - low) * 2)))].value++; });
    if (!used) return none('No window of 1,000 bases has 500 aligned bases or more.');
    const name = i => (i === 40 ? '100%' : i === 0 ? 'below 80.5%' : `${bins[i].from}% to ${bins[i].from + 0.5}%`);
    const items = bins.map((b, i) => ({ value: b.value, label: i % 4 === 0 ? b.from + '%' : '', fill: i === 40 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'window')}: ${name(i)}` }));
    return panel(`Identity of ${many(used, 'window')} of 1,000 bases: ${num(perfect)} (${pct(perfect / used, 1)}) ${perfect === 1 ? 'has' : 'have'} no SNP (grey bar)`,
      'Each bar is the number of windows with this identity. A long tail to the left means that some regions are much more different than others.', barChart({ items, xTitle: 'Identity of the window', yTitle: 'Windows', label: 'Identity of windows' }), 'identity', [['Identity', 'Windows', 'Part of all windows'], bins.map((b, i) => [name(i), num(b.value), pct(b.value / used)]).filter((q, i) => bins[i].value)]);
  }
  function poissonFigure(k) {
    const s = spread(k), p = P(k);
    if (!s.testable) return none(p.snps ? `There ${p.snps === 1 ? 'is' : 'are'} only ${many(s.total, 'SNP')} in ${many(s.count, 'window')} with 500 aligned bases or more. We need at least 20 SNPs and 20 windows for this test.` : 'There is no SNP. So there is nothing to test.');
    const { rows, none } = poissonRows(k);
    const every = Math.ceil(rows.length / 14), small = v => (v < 0.05 ? '<0.1' : v < 100 ? fix(v, 1) : num(v));
    const items = rows.map((r, i) => ({ value: r.value, mark: r.mark, label: r.last ? `${r.first}+` : i % every === 0 && i < rows.length - 2 ? String(r.first) : '', fill: COLOR.diff, tip: `${r.name} SNPs: ${many(r.value, 'window')}, ${small(r.mark)} expected by chance` }));
    const verdictWords = s.index > 1 + s.noise ? 'the SNPs are clustered' : s.index < 1 - s.noise ? 'the SNPs are spread more evenly than by chance' : 'chance alone can explain the pattern';
    return panel(`Are the SNPs clustered? The index of dispersion is ${fix(s.index, 1)}: ${verdictWords}`,
      `Bars: windows that we see. <span class="key"><i class="ring dark"></i>windows that we expect if chance alone places the SNPs</span> By chance, ${small(none)} windows would have no SNP. We see ${num(s.none)}.`,
      barChart({ items, xTitle: 'SNPs in a window of 1,000 bases', yTitle: 'Windows', label: 'Windows by number of SNPs, observed and expected' }), 'poisson', [['SNPs in the window', 'Windows observed', 'Windows expected by chance'], rows.map(r => [r.name, num(r.value), small(r.mark)])]);
  }
  function spacingFigure(k) {
    const g = gaps(k).gaps;
    if (g.length < 20) return none(g.length ? `There ${g.length === 1 ? 'is' : 'are'} only ${many(g.length, 'pair')} of neighbouring SNPs in one block. We need at least 20 for this graph.` : 'There are no neighbouring SNPs in one block.');
    const rate = g.length / sumOf(g), edges = [1, 2, 3], rows = [];
    for (let v = 4; v <= g[g.length - 1]; v = (v - 1) * 2 + 1) edges.push(v);
    const beyond = d => (rate >= 1 ? (d < 1 ? 1 : 0) : power(1 - rate, d));       // part of the distances above d, if chance alone places the SNPs
    edges.forEach((from, i) => { const to = i + 1 < edges.length ? edges[i + 1] - 1 : from < 4 ? from : (from - 1) * 2; rows.push({ from, to, value: g.filter(v => v >= from && v <= to).length, mark: g.length * (beyond(from - 1) - beyond(to)) }); });
    const near = middle(g), mean = sumOf(g) / g.length, close = rows.slice(0, 5), seen = sumOf(close.map(r => r.value)), chance = sumOf(close.map(r => r.mark)), label = r => (r.from === r.to ? String(r.from) : `${num(r.from)}-${num(r.to)}`);
    return panel(`Distance to the next SNP: the median is ${many(near, 'base')}, the mean is ${fix(mean, 0)}`,
      `<span class="key"><i class="ring dark"></i>expected if chance alone places the SNPs</span> ${num(seen)} pairs are ${close[close.length - 1].to} bases apart or closer. By chance it would be ${num(chance)}.`,
      barChart({ items: rows.map((r, i) => ({ value: r.value, mark: r.mark, label: rows.length > 14 && i % 2 ? '' : num(r.from), fill: COLOR.diff, tip: `${label(r)} bases: ${many(r.value, 'pair')}, ${fix(r.mark, 1)} expected by chance` })), xTitle: 'Distance to the next SNP (bases). The number is the start of each group.', yTitle: 'Pairs of neighbouring SNPs', label: 'Distances between neighbouring SNPs' }), 'spacing', [['Distance (bases)', 'Pairs observed', 'Pairs expected by chance'], rows.map(r => [label(r), num(r.value), r.mark < 0.05 ? '<0.1' : fix(r.mark, 1)])]);
  }
  const landscapeTable = () => {
    const row = (name, pair, note, closed) => ({ name, pair, note, closed });
    return wideTable('tab-landscape', 'The distance between the genomes', '', [row('ANI (our method)', p => identityText(p.ani)), row('Aligned part', (p, k) => `${pct(p.afA, 1)} of ${k[0]}<br>${pct(p.afB, 1)} of ${k[1]}`, '', true), row('SNPs', p => num(p.snps)), row('SNPs per 1,000 aligned bases', p => rateText(snpRate(p))),
      row('Distance corrected for repeated changes', p => (p.distanceJC === null ? 'not available' : fix(p.distanceJC, 6)), 'Jukes-Cantor'), row('Windows without a SNP', (p, k) => (spread(k).count ? `${num(spread(k).none)} of ${num(spread(k).count)}` : '-'), 'windows of 1,000 bases with 500 aligned bases or more'),
      row('Index of dispersion', (p, k) => (spread(k).testable ? fix(spread(k).index, 1) : 'not tested'), '1 = spread by chance'), row('Longest stretch without a difference', (p, k) => (gaps(k).free.length ? `${many(gaps(k).free.length, 'base')}<br>at ${cell(k[0], gaps(k).free.a)} of ${k[0]}` : 'none'))]);
  };
  const how = () => method(['Between two anchors we align every base with dynamic programming (affine gaps). A stretch below 80% identity is not used for SNPs. It becomes a "divergent" segment (level 5). At the ends of a block we continue base by base with a stricter score. If a contig ends there, we also try its other end, because the genome may be a circle.',
    `${LIMITS.speciesAni.text} ${cite('richter2009')}, ${cite('goris2007')}. ${LIMITS.gapLow.text} ${cite('jain2018')}. This limit is debated: ${cite('murray2021')}. ${LIMITS.strainAni.text} ${cite('rodriguez2024')}. ${LIMITS.lettersAni.text} ${cite('yoon2017')}. ${LIMITS.minAf.text} ${cite('shaw2023')}.`,
    `The index of dispersion compares the variation between windows with the variation that chance gives (${cite('fisher1922')}). We use windows with 500 aligned bases or more.`],
    ['ANI = 100 x matches / (matches + SNPs). Indels are not in this number', 'Jukes-Cantor distance = -3/4 x ln(1 - 4/3 x p), p = SNPs / aligned bases', `Gap alignment: ${cite('gotoh1982')}`,
      'Index of dispersion = sum of (x - e)^2 / (e x (1 - r)) over all windows with 500 aligned bases or more, divided by (windows - 1). x = SNPs in the window, e = r x aligned bases of the window, r = SNPs / aligned bases of these windows', 'Range by chance: 1 plus or minus (2 x square root of 2 / (windows - 1) + 2 / SNPs). The last part corrects for small numbers: one single pair of SNPs in one window is no cluster', 'Expected windows with k SNPs = sum over all windows of the binomial probability of k, with n = aligned bases of the window and the probability r',
      'Expected pairs with a distance above d = pairs x (1 - q)^d, with q = 1 / mean distance'], ['match', 'mismatch', 'gapOpen', 'gapExtend', 'endMismatch', 'endGapOpen', 'endWindow', 'splitCells', 'maxCells', 'breakIdentity', 'breakScore'], LINUX.landscape,
    ['dnadiff counts every indel base as an error in its AvgIdentity, so its value is lower', 'FastANI and skani use fragments or k-mers, and skani corrects its value with a trained model', 'each tool decides in its own way which divergent regions still align', 'another window size gives another index of dispersion']);

  function zoomFigure() {
    if (!openPairs.length) return noGraph('fig-zoom', 'One place, three scales', [...new Set(pairNames.map(farWords))].join('<br>'));
    const [button, words] = explain('zoom');
    return `<figure class="zoomer" id="fig-zoom"><figcaption>One place, three scales, all genomes in rows</figcaption><p class="words">Click a view, or use the buttons.</p><div class="steps"><button data-step="-1">Previous difference</button><button data-step="1">Next difference</button><label>Go to position <input id="goto" size="16" autocomplete="off"></label><button data-goto>Go</button><span id="goto-note" role="status"></span></div><div id="zoomer"></div><div class="under">${button}</div>${words}</figure>`;
  }
  return {
    draw: () => section('landscape', { key: zoomFigure() + densityFigure(), table: landscapeTable(),
      extra: openPairs.length ? [['tab-windows', windowTables], ['fig-poisson', () => together('fig-poisson', { name: 'Are the SNPs clustered? Windows by their number of SNPs', words: 'Bars: windows that we see. Rings: windows that we expect by chance. Each panel has its own scale.' }, poissonFigure)],
        ['fig-spacing', () => together('fig-spacing', { name: 'Distance to the next SNP', words: 'Bars: pairs of neighbouring SNPs that we see. Rings: expected by chance. Each panel has its own scale.' }, spacingFigure)],
        ['fig-identity', () => together('fig-identity', { name: 'Identity of the windows of 1,000 bases', words: 'All panels have the same horizontal axis. Each panel has its own vertical scale.' }, identityFigure)]] : [], method: how() }),
    after: () => { if (openPairs.length) { const [k, p] = firstPlace(); R.openPlace(k, p); } },
  };
};
