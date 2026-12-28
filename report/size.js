// size.js - level 1: size, contigs, base composition, genes, and the likely origin of replication.
PARTS.size = R => {
  const { G, labels, three, once, pairNames, genome, seqOf, P, badge, pairBadges, shortName, skew, genes, contigs, tetra, where, cell, placeTicks, span, xOf, cite,
    figure, noGraph, tableBlock, panel, none, together, table, wideTable, method, section, small, gcText } = R;

  // How many bases of genome l have a partner in the other genomes? The place decides in which of the equal parts of the genome a base is counted.
  // sum and parts: the key has the letters of all genomes that have the base, for example "A", "AB", "ABC".
  const MID = '#8F9BAE', keyOf = (l, code) => labels.filter((x, i) => x === l || code >> i & 1).join('');
  const shares = l => once('shares ' + l, () => {
    const last = span(l), size = Math.max(1, last / 475), count = Math.ceil(last / size), code = new Uint8Array(last + 2), all = new Float64Array(8 * count);
    labels.forEach((x, i) => { if (x !== l) { const mask = R.masks(x < l ? x + l : l + x)[x < l ? 'b' : 'a']; for (let p = 1; p <= last; p++) if (mask[p]) code[p] |= 1 << i; } });
    for (const c of seqOf(l).contigs) for (let p = c.start; p < c.start + c.length; p++) all[8 * Math.min(count - 1, (p - 1) / size | 0) + code[p]]++;
    const bins = Array.from({ length: count }, (_, i) => Array.from(all.subarray(8 * i, 8 * i + 8))), sum = Array.from({ length: 8 }, (_, j) => sumOf(bins.map(b => b[j])));
    const keys = [...new Set(sum.map((_, code) => keyOf(l, code)))], add = list => { const out = Object.fromEntries(keys.map(key => [key, 0])); list.forEach((n, code) => { if (!(code >> labels.indexOf(l) & 1)) out[keyOf(l, code)] += n; }); return out; };
    return { sum: add(sum), bins: bins.map(add), size };
  });
  const inWords = key => (key.length === G.length ? (three ? 'in all three genomes' : 'in both genomes') : key.length === 1 ? `only in ${key}` : `only in ${key[0]} and ${key[1]}`);
  const sorted = (l, sum) => Object.entries(sum).filter(q => q[1]).sort((x, y) => y[0].length - x[0].length || (x[0] < y[0] ? -1 : 1));

  // Every genome at true scale: the shared and the own parts, the contigs, and the GC content
  function sizeFigure() {
    const max = Math.max(...G.map(g => g.length));
    let low = Infinity, high = -Infinity, s = '', y = 6;
    for (const g of G) for (const v of g.gcTrack) if (v !== null) { if (v < low) low = v; if (v > high) high = v; }
    low = Math.floor(low / 5) * 5; high = Math.max(low + 10, Math.ceil(high / 5) * 5);
    // the place of each GC window: contig and first base
    const windowsOf = g => { const out = []; for (const c of seqOf(g.label).contigs) for (let p = c.start; p < c.start + c.length; p += g.gcWindow) out.push(p); return out; };
    const starts = Object.fromEntries(G.map(g => [g.label, windowsOf(g)]));
    for (const g of G) {
      const d = seqOf(g.label), l = g.label, w = 950 * g.length / max, bar = 40, top = y + bar + 30, h = 60, yy = v => top + h * (1 - (v - low) / (high - low)), at = starts[l], track = g.gcTrack, own = at.length === track.length, part = shares(l), room = w / span(l) * part.size;
      const x = i => (own ? 36 + w * (at[i] - 1 + Math.min(g.gcWindow, span(l) - at[i]) / 2) / span(l) : 36 + w * (i + 0.5) / track.length);
      s += text(4, y + 30, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(36, y, w, bar, COLOR.same);
      // each part of the genome is a small column: the own bases stand on top of the shared ones
      const paths = { mid: '', own: '' };
      part.bins.forEach((b, i) => {
        const all = sumOf(Object.values(b)), mine = b[l], mid = sumOf(Object.entries(b).filter(([key]) => key.length > 1 && key.length < G.length).map(q => q[1]));
        if (!all) return;
        const x0 = 36 + i * room, x1 = Math.min(36 + w, x0 + room), h1 = bar * mine / all, h2 = bar * mid / all, piece = (from, to) => `M${x0.toFixed(2)} ${(y + from).toFixed(2)}H${x1.toFixed(2)}V${(y + to).toFixed(2)}H${x0.toFixed(2)}Z`;
        if (mine) paths.own += piece(0, h1);
        if (mid) paths.mid += piece(h1, h1 + h2);
      });
      s += `<path d="${paths.mid}" fill="${MID}"/><path d="${paths.own}" fill="${fillOf(l)}"/>` + rect(36, y, w, bar, 'none', '', `stroke="${COLOR[l]}" stroke-width="2.5"`);
      const cuts = d.contigs.slice(1);
      for (const c of cuts) { const q = xOf(l, c.start, w, 36); s += line(q, y - 4, q, y + bar + 4, '#fff', Math.max(0.4, Math.min(3, 0.3 * w / cuts.length))) + (cuts.length < 40 ? line(q, y - 4, q, y + bar + 4, COLOR.ink, 1) : ''); }
      part.bins.forEach((b, i) => { const all = sumOf(Object.values(b)); if (all) s += rect(36 + i * room, y, room, bar, 'transparent', `${where(l, Math.min(span(l), 1 + Math.floor(i * part.size)))}: ${sorted(l, b).map(([key, n]) => `${pct(n / all, 0)} ${inWords(key)}`).join(', ')}`); });
      const list = sorted(l, part.sum), big = list.filter(q => q[1] / g.length >= 0.001 || list.length === 1);
      s += text(36, y + bar + 20, `${num(g.length)} bases: ${big.map(([key, n]) => `${pct(n / g.length, 1)} ${inWords(key)}`).join(', ')}${big.length < list.length ? `, less than 0.1% ${list.length - big.length === 1 ? inWords(list.find(q => !big.includes(q))[0]) : 'in other groups'}` : ''}`, 'start', 'value');
      for (const t of [low, high]) s += line(36, yy(t), 36 + w, yy(t)) + text(32, yy(t) + 5, `${t}%`, 'end', 'tick');
      const points = track.map((v, i) => (v === null ? null : [x(i), yy(v)])).filter(Boolean);
      s += line(36, yy(g.gc), 36 + w, yy(g.gc), COLOR.soft, 1, 'stroke-dasharray="5 4"') + (points.length > 1 ? curve(points, COLOR[l], 1.6) : points.map(q => `<circle cx="${q[0]}" cy="${q[1]}" r="4" fill="${COLOR[l]}"/>`).join(''));
      if (own) track.forEach((v, i) => { s += rect(36 + w * (at[i] - 1) / span(l), top, w * Math.min(g.gcWindow, span(l) - at[i]) / span(l), h, 'transparent', v === null ? '' : `${where(l, at[i])}: GC ${fix(v, 1)}%`); });
      if (Math.min(yy(low) - yy(g.gc), yy(g.gc) - yy(high)) > 14) s += text(33, yy(g.gc) + 5, fix(g.gc, 1), 'end', 'tick strong');
      s += placeTicks(l, top + h + 17, 36, 36 + w);
      y = top + h + 36;
    }
    const long = G.reduce((m, g) => (g.length > m.length ? g : m)), short = G.reduce((m, g) => (g.length < m.length ? g : m)), most = G.map(g => [g.label, shares(g.label).sum[g.label] / g.length, shares(g.label).sum[g.label]]).sort((u, v) => v[1] - u[1])[0];
    const kinds = [...new Set(G.flatMap(g => Object.keys(shares(g.label).sum)))].sort((u, v) => v.length - u.length || (u < v ? -1 : 1)), key = (fill, words) => `<span class="key"><i style="background:${fill}"></i>${words}</span> `;
    return figure('fig-size', `${long.length === short.length ? `${three ? 'All genomes' : 'Both genomes'} have ${num(long.length)} bases.` : `Genome ${long.label} is ${many(long.length - short.length, 'base')} longer than genome ${short.label}.`} ${!most[2] ? `Every base has a partner in ${three ? 'another' : 'the other'} genome.` : most[1] < 0.001 ? `Almost every base has a partner in ${three ? 'another' : 'the other'} genome.` : `Genome ${most[0]} has the largest own part: ${pct(most[1], 1)} of its bases have no partner.`}`,
      `Each bar is one genome at true scale. ${key(COLOR.same, three ? 'aligns with both other genomes' : 'aligns with the other genome')}${three ? key(MID, 'aligns with one of them') : ''}<span class="key">${labels.map(l => `<i class="g${l}"></i>`).join('')} genome colour: no partner</span> Below: GC content in windows${G.every(g => g.gcWindow === G[0].gcWindow) ? ` of ${num(G[0].gcWindow)} bases` : ''}, and its mean (dashed).`, svg(1000, y - 8, 'Size, shared parts and GC content of each genome', s), 'size',
      [['Bases', ...G.flatMap(g => [`Genome ${g.label}`, `Part of ${g.label}`])], kinds.map(key => [cap(inWords(key)), ...G.flatMap(g => { const n = shares(g.label).sum[key]; return n === undefined ? ['', ''] : [num(n), pct(n / g.length)]; })]).concat([['Sum', ...G.flatMap(g => [num(g.length), '100%'])]])], { bin: num(shares(long.label).size) });
  }
  // Windows with the lowest and the highest GC content
  function gcTable() {
    const starts = g => { const out = []; for (const c of seqOf(g.label).contigs) for (let p = c.start; p < c.start + c.length; p += g.gcWindow) out.push(p); return out; };
    const ends = g => { const list = g.gcTrack.map((v, i) => [v, i]).filter(q => q[0] !== null).sort((u, v) => u[0] - v[0]); return list.length < 10 ? list.map(q => [q, '']) : [...list.slice(0, 5).map(q => [q, 'lowest']), ...list.slice(-5).map(q => [q, 'highest'])]; };
    const lists = G.map(g => { const at = starts(g); return at.length === g.gcTrack.length ? ends(g).map(([[v, i], name]) => [cell(g.label, at[i]), fix(v, 2) + '%', name]) : []; }), rows = Array.from({ length: Math.max(0, ...lists.map(q => q.length)) }, (_, i) => lists.flatMap(q => (q[i] ? [q[i][0], q[i][1]] : ['', ''])));
    return rows.length ? tableBlock('tab-gc', 'Windows with the lowest and the highest GC content', `The first rows are the five lowest windows of each genome, and the last rows are the five highest. A window with an unusual GC content can be DNA from another source, or an rRNA operon.`, G.flatMap(g => [`${badge(g.label)} window starts at`, 'GC content']), rows) : '';
  }
  // One panel for each genome, side by side, with the same scale
  function skewFigure() {
    const shown = G.filter(g => skew(g.label).long);
    if (!shown.length) return noGraph('fig-skew', 'GC skew', `Each contig is shorter than ${num(SKEW.shortest)} bases. Such a short sequence cannot show where replication starts and ends.`);
    const all = shown.map(g => skew(g.label)), top = Math.max(0.02, ...all.flatMap(k => k.windows.map(w => Math.abs(w.skew)))), lowest = Math.min(0, ...all.map(k => k.low.v)), highest = Math.max(0, ...all.map(k => k.high.v)), long = Math.max(...all.map(k => k.contig.length));
    const draw = g => {
      const l = g.label, k = skew(l), n = k.contig.length, L = 6, W = 328, X = p => L + W * (p - k.contig.start) / long, mid = 62, h = v => 44 * v / top, t0 = 146, H = 150, Y = v => t0 + 8 + (H - 16) * (1 - (v - lowest) / Math.max(1e-9, highest - lowest));
      let s = text(L, 11, `GC skew (axis: -${fix(top, 2)} to +${fix(top, 2)})`, 'start', 'tick');
      for (const w of k.windows) { const v = h(w.skew); if (v) s += rect(X(w.from), v > 0 ? mid - v : mid, Math.max(0.6, X(w.to) - X(w.from) - 0.15), Math.abs(v), v > 0 ? COLOR[l] : '#8F9BAE'); }
      s += line(L, mid, X(k.contig.start + n), mid, COLOR.soft, 1) + text(L, t0 - 6, 'Cumulative GC skew', 'start', 'tick') + line(L, Y(0), X(k.contig.start + n), Y(0));
      s += curve([[X(k.contig.start), Y(0)], ...k.windows.map(w => [X(w.to), Y(w.sum)])], COLOR[l], 2.5);
      for (const w of k.windows) s += rect(X(w.from), 14, X(w.to) - X(w.from), t0 + H - 14, 'transparent', `${where(l, w.from)} to ${num(w.to - k.contig.start)}: GC skew ${fix(w.skew, 3)}, cumulative ${num(w.sum)}`);
      if (k.clear) for (const [q, name, up] of [[k.low, 'origin?', false], [k.high, 'terminus?', true]]) {
        const x = X(q.p), yy = Y(q.v), side = x < 210 ? 'start' : 'end', near = side === 'start' ? 12 : -12, value = q.p - k.contig.start + 1;
        s += (up ? rect(x - 6, yy - 6, 12, 12, COLOR.diff) : `<circle cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="7" fill="${COLOR.diff}"/>`) + text(x + near, up ? yy + 5 : yy - 14, `${name} ${value >= 1e4 ? bp(value) : num(value)}`, side, 'halo');
      }
      for (const t of niceTicks(long, 4)) if (t <= n) s += text(X(k.contig.start + t), t0 + H + 18, t ? bp(t).replace('.00', '') : '1', t ? (X(k.contig.start + t) > 310 ? 'end' : 'middle') : 'start', 'tick');
      return `<div class="panel"><p class="panel-title">${badge(l)} ${k.clear ? `lowest at ${cell(l, k.low.p)}, highest at ${cell(l, k.high.p)}` : 'no clear signal'}</p><div>${small(t0 + H + 22, `GC skew and cumulative GC skew of genome ${l}`, s)}</div></div>`;
    };
    const clear = shown.filter(g => skew(g.label).clear);
    const reason = k => (k.clear ? 'yes' : !k.long ? 'no: the longest contig is too short' : k.chance < SKEW.chance ? 'no: the signal is weak' : 'no: the two points are not half a genome apart');
    const rows = G.map(g => { const k = skew(g.label); return [badge(g.label), esc(cutText(k.contig.name, 40)), ...(k.long ? [num(k.low.p - k.contig.start + 1), num(k.high.p - k.contig.start + 1), `${num(k.apart * k.contig.length)} bases (${pct(k.apart, 1)})`, fix(k.chance, 1) + ' times'] : ['-', '-', '-', '-']), reason(k)]; });
    return figure('fig-skew', clear.length ? `GC skew: ${clear.length === G.length ? 'every genome has' : `genome ${listOf(clear.map(g => g.label))} ${clear.length > 1 ? 'have' : 'has'}`} a clear signal for the origin and the terminus of replication` : 'GC skew: no clear signal for the origin of replication',
      `On the leading strand, most bacteria have more G than C. So the skew changes its sign where replication starts, and where it ends. All panels have the same scale. Windows of ${num(G[0].gcWindow)} bases${G.some(g => g.gcWindow !== G[0].gcWindow) ? ' or more' : ''}.`, `<div class="side">${shown.map(draw).join('')}</div>`, 'skew',
      [['Genome', 'Contig', 'Lowest point (origin?)', 'Highest point (terminus?)', 'Distance of the two points', 'Range against chance', 'Clear signal?'], rows]);
  }
  function contigFigure() {
    if (G.every(g => g.contigs.length === 1)) return noGraph('fig-nx', 'Contig lengths', 'Every genome has one contig only. So the N50 is the length of the genome, and there is nothing to sort.');
    const longest = Math.max(...G.map(g => contigs(g.label).lengths[0])), shortest = Math.min(...G.map(g => contigs(g.label).lengths[g.contigs.length - 1])), y = [Math.floor(log10(shortest)), Math.max(Math.floor(log10(shortest)) + 1, Math.ceil(log10(longest) - 1e-9))], ticks = [];
    for (let e = y[0]; e <= y[1]; e++) ticks.push([e, bp(Math.pow(10, e))]);
    const f = frame({ height: 360, right: 26, x: [0, 100], y, xTicks: [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100].map(v => [v, v + '%']), yTicks: ticks, xTitle: 'Part of the assembly, from the longest contig to the shortest', yTitle: 'Contig length (logarithmic)' });
    let s = line(f.X(50), 26, f.X(50), 302, COLOR.soft, 1.5, 'stroke-dasharray="5 4"');
    G.forEach((g, i) => {
      const c = contigs(g.label), points = [];
      c.steps.forEach((q, j) => { const v = f.Y(log10(q.length)); points.push([f.X(j ? c.steps[j - 1].share * 100 : 0), v], [f.X(q.share * 100), v]); });
      s += curve(points, COLOR[g.label], 3, ['', 'stroke-dasharray="12 5"', 'stroke-dasharray="3 5"'][i]);
      const yy = f.Y(log10(g.n50));
      s += `<circle cx="${f.X(50)}" cy="${yy.toFixed(1)}" r="6" fill="${COLOR[g.label]}" data-tip="${esc(`Genome ${g.label}: N50 = ${num(g.n50)} bases`)}"/>`;
    });
    // names of the lines at 50%, moved apart if they are too close
    const names = G.map(g => ({ g, y: f.Y(log10(g.n50)) - 10 })).sort((u, v) => u.y - v.y);
    names.forEach((q, i) => { if (i && q.y - names[i - 1].y < 20) q.y = names[i - 1].y + 20; });
    if (names[0].y < 40) { const down = 40 - names[0].y; names.forEach(q => { q.y += down; }); }
    s += names.map(q => text(f.X(50) + 12, q.y + 4, `${q.g.label}: N50 = ${num(q.g.n50)}`, 'start', 'halo')).join('');
    const most = G.reduce((m, g) => (g.contigs.length > m.contigs.length ? g : m)), rows = [10, 20, 30, 40, 50, 60, 70, 80, 90].map(x => [`N${x}`, ...G.map(g => { const q = contigs(g.label).at(x); return `${num(q.length)} (${many(q.count, 'contig')})`; })]);
    const list = G.filter(g => g.contigs.length > 1);
    return figure('fig-nx', `Contig lengths: genome ${most.label} has ${num(most.contigs.length)} contigs, and half of its bases are in contigs of ${num(most.n50)} bases or more`,
      'This is called an Nx curve. The value at 50% is the N50. A higher line means longer contigs.', f.end(s), 'nx', [['Value', ...G.map(g => `Genome ${g.label}: contig length`)], rows])
      + tableBlock('tab-contigs', `The longest contigs${list.length === 1 ? ` of genome ${list[0].label}` : ''}`, 'A short contig with another GC content can be a plasmid. The FASTA file does not say this.', ['Genome', 'Contig', 'Length', 'Part of the genome', 'GC content', 'Unknown letters (N)'],
        list.flatMap(g => [...g.contigs].sort((u, v) => v.length - u.length).slice(0, list.length > 1 ? 6 : 10).map(c => [badge(g.label), esc(cutText(c.name, 40)), num(c.length), pct(c.length / g.length), c.gc === null ? 'not available' : fix(c.gc) + '%', num(c.unknown)])));
  }
  function genesFigure() {
    if (G.every(g => !g.orfs)) return noGraph('fig-genes', 'Predicted proteins', 'We found no open reading frame of 100 amino acids or more.');
    const groups = Array.from({ length: 10 }, (_, i) => ({ label: i === 9 ? '1,000 or more' : `${100 * (i + 1)}-${100 * (i + 1) + 99}`, bars: G.map(g => { const n = genes(g.label).lengths.filter(v => Math.min(9, Math.floor(v / 100) - 1) === i).length; return { value: n, fill: fillOf(g.label), tip: `Genome ${g.label}: ${many(n, 'protein')} with ${i === 9 ? '1,000 amino acids or more' : `${100 * (i + 1)} to ${100 * (i + 1) + 99} amino acids`}` }; }) }));
    const row = (name, f) => [name, ...G.map(g => f(g, genes(g.label)))], mean = q => (q.mean === null ? 'none' : `${fix(q.mean, 0)}`);
    return figure('fig-genes', `Length of the predicted proteins: the mean is ${listOf(G.map(g => `${mean(genes(g.label))} in ${g.label}`))} (amino acids)`,
      'Each group of bars is one range of lengths. Genomes with the same genes have bars of the same height.', groupChart({ groups, xTitle: 'Length of the protein (amino acids)', yTitle: 'Predicted proteins', label: 'Length of the predicted proteins' }), 'genes',
      [['', ...G.map(g => `Genome ${g.label}`)], [row('Predicted proteins', g => num(g.orfs)), row('Part of the genome inside predicted genes', (g, q) => pct(q.covered / g.length)), row('Mean length (amino acids)', (g, q) => (q.mean === null ? '-' : fix(q.mean, 1))), row('Median length (amino acids)', (g, q) => (q.median === null ? '-' : fix(q.median, 1))), row('Longest protein (amino acids)', (g, q) => (q.longest === null ? '-' : num(q.longest))),
        row('Genes on the + strand', (g, q) => (g.orfs ? `${num(q.forward)} (${pct(q.forward / g.orfs, 1)})` : '-')), row('Genes on the leading strand (from the GC skew)', (g, q) => (q.counted ? `${num(q.leading)} of ${num(q.counted)} (${pct(q.leading / q.counted, 1)})` : 'not known'))]]);
  }

  // One panel for each pair, with the same scale: the words of four bases
  const tetraRange = () => once('tetra range', () => { const all = labels.flatMap(l => tetra(l).map(q => q.z)), low = Math.min(...all), high = Math.max(...all), pad = (high - low) * 0.06; return [low - pad, high + pad]; });
  // The word that each genome uses most, and least, against the number that its composition would give: genomes with the same words one time
  function extremeWords() {
    const m = new Map();
    for (const l of labels) { const z = tetra(l); if (!z || z.some(q => !Number.isFinite(q.z))) return ''; const list = [...z].sort((x, y) => y.z - x.z), key = `${tetraName(list[0].w)} is the most over-used word, and ${tetraName(list[list.length - 1].w)} is the most avoided one.`; m.set(key, (m.get(key) || []).concat(l)); }
    return [...m].map(([t, ls]) => ` ${ls.map(badge).join('')} ${t}`).join('');
  }
  function tetraFigure(k) {
    const p = P(k), a = p.first, b = p.second, x = tetra(a), y = tetra(b);
    if (p.tetra === null) return none('We cannot calculate the correlation for these sequences.');
    const range = tetraRange(), step = niceTicks(Math.max(range[1], -range[0]), 2)[1], ticks = [];
    for (let v = Math.ceil(range[0] / step) * step; v <= range[1]; v += step) ticks.push([v, String(Number(v.toPrecision(6)))]);
    const L = 44, side = 288, X = v => L + side * (v - range[0]) / (range[1] - range[0]), Y = v => 6 + side * (1 - (v - range[0]) / (range[1] - range[0]));
    let s = rect(L, 6, side, side, '#fff', '', `stroke="${COLOR.soft}"`);
    for (const [v, name] of ticks) s += line(X(v), 6, X(v), 6 + side) + line(L, Y(v), L + side, Y(v)) + text(X(v), 6 + side + 17, name, 'middle', 'tick') + text(L - 5, Y(v) + 5, name, 'end', 'tick');
    s += line(X(range[0]), Y(range[0]), X(range[1]), Y(range[1]), COLOR.soft, 1.5, 'stroke-dasharray="5 4"');
    const order = x.map((q, i) => ({ name: tetraName(q.w), twin: tetraName(q.twin), x: q.z, y: y[i].z })), byX = [...order].sort((u, v) => v.x - u.x || (u.name < v.name ? -1 : 1));
    for (const q of order) s += `<circle cx="${X(q.x).toFixed(1)}" cy="${Y(q.y).toFixed(1)}" r="3.6" fill="${COLOR.diff}" fill-opacity=".6" stroke="#fff" stroke-width=".6" data-tip="${esc(`${q.name}${q.twin === q.name ? '' : ` / ${q.twin}`}: z-score ${fix(q.x, 1)} in ${a}, ${fix(q.y, 1)} in ${b}`)}"/>`;
    // The names of the lowest and the highest dots, on the side where the graph is usually free, joined with their dot by a thin line
    const lowest = byX.slice(-2).reverse(), highest = byX.slice(0, 2), put = (q, xx, yy, side) => line(X(q.x), Y(q.y), xx + (side === 'end' ? 2 : -2), yy - 5, COLOR.soft, 1.2) + text(xx, yy, q.name, side, 'halo');
    let last = null;
    for (const q of lowest) { const yy = Math.min(side, last === null ? Y(q.y) + 4 : Math.min(Y(q.y) + 4, last - 18)); last = yy; s += put(q, X(q.x) + 46, yy, 'start'); }
    last = null;
    for (const q of highest) { const yy = Math.max(20, last === null ? Y(q.y) + 4 : Math.max(Y(q.y) + 4, last + 18)); last = yy; s += put(q, X(q.x) - 46, yy, 'end'); }
    s += text(L + side / 2, 6 + side + 36, `z-score in genome ${a}`, 'middle', 'tick') + `<text transform="translate(12 ${6 + side / 2}) rotate(-90)" text-anchor="middle" class="tick">z-score in genome ${b}</text>`;
    return panel(`correlation ${correlationText(p.tetra)}`, '', small(side + 48, `z-scores of the words of four bases in genome ${a} and genome ${b}`, s), 'tetra',
      [['Word', 'Reverse complement', `z-score in ${a}`, `z-score in ${b}`, 'Difference'], byX.map(q => [`<code>${q.name}</code>`, `<code>${q.twin}</code>`, fix(q.x, 2), fix(q.y, 2), fix(q.y - q.x, 2)])]);
  }

  // Three small tables next to each other: size, bases, and the difference in each pair
  const sizeTable = () => {
    const base = i => g => `${num(g.count[i])} <span class="nowrap">(${pct(g.count[i] / g.known)})</span>`, row = (name, of, note) => ({ name, of, note });
    const gcGap = k => { const d = Math.abs(genome(k[0]).gc - genome(k[1]).gc); return d && d < 0.001 ? '<0.001' : fix(d, d && d < 0.1 ? 3 : 2); };
    return `<div class="beside first">${wideTable('tab-size', 'Size and composition', '', [
      row('Name', g => esc(shortName(g.label))), row('Length (bases)', g => num(g.length)), row('Contigs', g => num(g.contigs.length)), row('N50 (bases)', g => num(g.n50)), row('Longest contig', g => num(contigs(g.label).lengths[0])), row('Shortest contig', g => num(contigs(g.label).lengths[g.contigs.length - 1])),
      ...(G.some(g => g.gaps?.count) ? [row('Assembly gaps', g => `${num(g.gaps.count)} (${many(g.gaps.bases, 'letter')})`, `${S.unknownRun} or more unknown letters (N) in a row`)] : []), row('GC content', g => gcText(g)), row('Repeated sequence', g => pct(g.repeated)), row('Predicted proteins', g => num(g.orfs)), row('Bases inside genes', g => pct(genes(g.label).covered / g.length)), row('SHA-256', g => `<code>${g.sha256.slice(0, 12)}</code>`)])}
      <div>${wideTable('tab-bases', 'The four bases, and unknown letters (N)', '', [row('A', base(0)), row('C', base(1)), row('G', base(2)), row('T', base(3)), row('N', g => num(g.unknown))], { first: 'Base' })}
      ${tableBlock('tab-size-pairs', three ? 'The difference in each pair' : 'The difference', '', [three ? 'Pair' : 'Genomes', 'Length (bases)', 'GC content (points)', 'Correlation of 4-base words'], pairNames.map(k => [pairBadges(k), num(Math.abs(genome(k[0]).length - genome(k[1]).length)), gcGap(k), correlationText(P(k).tetra)]))}</div></div>`;
  };
  const how = () => method(['We count the letters of each file. N50 is the contig length such that half of the assembly is in contigs of this length or longer. "Repeated sequence" is the part of the bases where no 21-mer is unique in its own genome.',
    `${LIMITS.gcSpecies.text} ${cite('meier2014')}. ${LIMITS.tetra.text} ${cite('richter2009')}.`,
    `The strands of bacterial DNA have different amounts of G and C, and the pattern changes at the origin and the terminus of replication (${cite('lobry1996')}). The cumulative skew makes these two points visible (${cite('grigoriev1998')}). We use the longest contig, if it has ${num(SKEW.shortest)} bases or more. We call the signal clear if the range of the line is at least ${SKEW.chance} times larger than chance gives, and if the two points are at least ${100 * SKEW.apart}% of the contig apart (our choice).`,
    `In many bacteria most genes lie on the leading strand (${cite('rocha2004')}). A gene is on the leading strand if it is read in the direction in which the replication fork moves.`],
    ['GC = (G + C) / (A + C + G + T)', 'GC skew of a window = (G - C) / (G + C)', 'Cumulative GC skew at base i = (number of G) - (number of C) from base 1 to i, minus i x (G - C of the whole contig) / length. The last part takes away the mean slope, so the start point of a circular genome does not matter',
      'Range by chance = 1.25 x square root of (G + C)', 'Part inside predicted genes = bases in at least one predicted gene / genome length',
      `Tetranucleotide z-score = (observed - expected) / standard deviation, with expected(n1n2n3n4) = N(n1n2n3) x N(n2n3n4) / N(n2n3). We report the Pearson correlation of the 256 z-scores. ${cite('teeling2004')}`], ['minOrf', 'orfOverlap'],
    LINUX.size, ['some tools divide GC by all letters, and include N', 'gene finders such as Prodigal also find short genes, so they report more proteins', 'many tools do not take away the mean slope of the cumulative GC skew. Their lowest point can move if the file starts at another base']);

  return { draw: () => section('size', {
    key: sizeFigure(), table: sizeTable(),
    extra: [['fig-skew', skewFigure], [G.every(g => g.contigs.length === 1) ? 'fig-nx' : 'fig-nx tab-contigs', contigFigure], ['fig-genes', genesFigure],
      ['fig-tetra', () => together('fig-tetra', { name: 'Words of four bases, for each pair of genomes', side: true, all: true, words: `Each dot is one word and its reverse complement. All panels have the same scale.${extremeWords()}` }, tetraFigure)], ['tab-gc', gcTable]],
    method: how() }) };
};
