// size.js - level 1: size, contigs, base composition, genes, and the likely origin of replication.
PARTS.size = R => {
  const { G, pairNames, genome, seqOf, orfsOf, P, badge, shortName, skew, genes, contigs, tetra, where, cell, placeTicks, span, xOf, cite,
    figure, noGraph, tableBlock, panel, none, together, wideTable, method, section, gcText } = R;

  // Every genome at true scale, with its contigs and its GC content
  function sizeFigure() {
    const max = Math.max(...G.map(g => g.length));
    let low = Infinity, high = -Infinity, s = '', y = 8;
    for (const g of G) for (const v of g.gcTrack) if (v !== null) { if (v < low) low = v; if (v > high) high = v; }
    low = Math.floor(low / 5) * 5; high = Math.max(low + 10, Math.ceil(high / 5) * 5);
    // the place of each GC window: contig and first base
    const windowsOf = g => { const out = []; for (const c of seqOf(g.label).contigs) for (let p = c.start; p < c.start + c.length; p += g.gcWindow) out.push(p); return out; };
    const starts = Object.fromEntries(G.map(g => [g.label, windowsOf(g)]));
    for (const g of G) {
      const d = seqOf(g.label), w = 950 * g.length / max, l = g.label, track = g.gcTrack, top = y + 38, h = 72, yy = v => top + h * (1 - (v - low) / (high - low)), at = starts[l], own = at.length === track.length;
      const x = i => (own ? 36 + w * (at[i] - 1 + Math.min(g.gcWindow, span(l) - at[i]) / 2) / span(l) : 36 + w * (i + 0.5) / track.length);
      s += text(4, y + 24, l, 'start', 'genome', `fill="${COLOR[l]}"`) + rect(36, y, w, 30, fillOf(l), `Genome ${l}: ${num(g.length)} bases`);
      for (const c of d.contigs.slice(1)) { const q = xOf(l, c.start, w, 36); s += line(q, y, q, y + 30, '#fff', 2); }
      for (const t of [low, high]) s += line(36, yy(t), 36 + w, yy(t)) + text(30, yy(t) + 5, `${t}%`, 'end', 'tick');
      const points = track.map((v, i) => (v === null ? null : [x(i), yy(v)])).filter(Boolean);
      s += line(36, yy(g.gc), 36 + w, yy(g.gc), COLOR.soft, 1, 'stroke-dasharray="5 4"') + (points.length > 1 ? curve(points, COLOR[l], 1.6) : points.map(q => `<circle cx="${q[0]}" cy="${q[1]}" r="4" fill="${COLOR[l]}"/>`).join(''));
      if (own) track.forEach((v, i) => { s += rect(36 + w * (at[i] - 1) / span(l), top, w * Math.min(g.gcWindow, span(l) - at[i]) / span(l), h, 'transparent', v === null ? '' : `${where(l, at[i])}: GC ${fix(v, 1)}%`); });
      s += placeTicks(l, top + h + 17, 36, 36 + w);
      s += text(Math.min(996, Math.max(500, 36 + w)), top + h + 38, `${num(g.length)} bases, mean GC ${gcText(g)}, windows of ${num(g.gcWindow)} bases`, 'end', 'value');
      y += 168;
    }
    const long = G.reduce((m, g) => (g.length > m.length ? g : m)), short = G.reduce((m, g) => (g.length < m.length ? g : m));
    const ends = g => { const list = g.gcTrack.map((v, i) => [v, i]).filter(q => q[0] !== null).sort((u, v) => u[0] - v[0]); return list.length < 10 ? list.map(q => [q, '']) : [...list.slice(0, 5).map(q => [q, 'lowest']), ...list.slice(-5).map(q => [q, 'highest'])]; };
    const rows = G.flatMap(g => (starts[g.label].length === g.gcTrack.length ? ends(g).map(([[v, i], name]) => [badge(g.label), cell(g.label, starts[g.label][i]), fix(v, 2) + '%', name]) : []));
    return figure('fig-size', long.length === short.length ? `Size and GC content: all genomes have ${num(long.length)} bases` : `Size and GC content: genome ${long.label} is ${many(long.length - short.length, 'base')} longer than genome ${short.label}`,
      'Each bar is one genome. All genomes have the same scale. A white line in a bar is the end of a contig. The line below the bar is the GC content in windows, and the dashed line is the mean.', svg(1000, y - 6, 'Size and GC content of each genome', s), 'size', rows.length ? [['Genome', 'Window starts at', 'GC content', 'Five lowest and five highest windows'], rows] : undefined);
  }
  function skewFigure() {
    const shown = G.filter(g => skew(g.label).long);
    if (!shown.length) return noGraph('fig-skew', 'GC skew', `Each contig is shorter than ${num(SKEW.shortest)} bases. Such a short sequence cannot show where replication starts and ends.`);
    let s = '', y = 14;
    for (const g of shown) {
      const l = g.label, k = skew(l), n = k.contig.length, X = p => 60 + 930 * (p - k.contig.start) / n, top = Math.max(0.02, ...k.windows.map(w => Math.abs(w.skew))), mid = y + 62, h = v => 42 * v / top;
      s += text(4, y + 14, l, 'start', 'genome', `fill="${COLOR[l]}"`) + text(60, y + 12, `GC skew in windows of ${num(g.gcWindow)} bases (highest value ${fix(top, 3)})`, 'start', 'axis');
      for (const w of k.windows) { const v = h(w.skew); if (v) s += rect(X(w.from), v > 0 ? mid - v : mid, Math.max(0.8, X(w.to) - X(w.from) - 0.4), Math.abs(v), v > 0 ? COLOR[l] : '#8F9BAE'); }
      s += line(60, mid, 990, mid, COLOR.soft, 1) + text(52, mid - 26, 'more G', 'end', 'tick') + text(52, mid + 36, 'more C', 'end', 'tick');
      const t0 = y + 128, H = 110, lowest = Math.min(0, ...k.windows.map(w => w.sum), k.low.v), highest = Math.max(0, ...k.windows.map(w => w.sum), k.high.v), Y = v => t0 + 8 + (H - 16) * (1 - (v - lowest) / Math.max(1e-9, highest - lowest));
      s += text(60, t0 - 4, `Cumulative GC skew`, 'start', 'axis') + line(60, Y(0), 990, Y(0));
      s += curve([[X(k.contig.start), Y(0)], ...k.windows.map(w => [X(w.to), Y(w.sum)])], COLOR[l], 2.5);
      for (const w of k.windows) s += rect(X(w.from), y + 18, X(w.to) - X(w.from), t0 + H - y - 18, 'transparent', `${where(l, w.from)} to ${num(w.to - k.contig.start)}: GC skew ${fix(w.skew, 3)}, cumulative ${num(w.sum)}`);
      if (k.clear) for (const [q, name, up] of [[k.low, 'lowest: origin?', false], [k.high, 'highest: terminus?', true]]) {
        const x = X(q.p), yy = Y(q.v), side = x < 330 ? 'start' : x > 800 ? 'end' : 'middle';
        s += (up ? rect(x - 7, yy - 7, 14, 14, COLOR.diff) : `<circle cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="8" fill="${COLOR.diff}"/>`) + text(up && x < 330 ? Math.max(210, x - 8) : side === 'middle' ? x : side === 'start' ? x - 8 : x + 8, yy + (up ? -12 : 23), `${name} ${where(l, q.p)}`, side, 'halo');
      }
      for (const t of niceTicks(n, 8)) if (t && t < 0.98 * n) s += text(X(k.contig.start + t), t0 + H + 34, bp(t), 'middle', 'tick');
      y = t0 + H + 64;
    }
    const clear = shown.filter(g => skew(g.label).clear), a = clear[0];
    const reason = k => (k.clear ? 'yes' : !k.long ? 'no: the longest contig is too short' : k.chance < SKEW.chance ? 'no: the signal is weak' : 'no: the two points are not half a genome apart');
    return figure('fig-skew', a ? `GC skew: in genome ${a.label} the origin of replication is probably near base ${cell(a.label, skew(a.label).low.p)}, and the terminus near ${cell(a.label, skew(a.label).high.p)}` : 'GC skew: no clear signal for the origin of replication',
      'On the leading strand, most bacteria have more G than C. So the skew changes its sign where replication starts, and where it ends.', svg(1000, y - 14, 'GC skew and cumulative GC skew', s), 'skew',
      [['Genome', 'Contig', 'Lowest point (origin?)', 'Highest point (terminus?)', 'Distance of the two points', 'Range against chance', 'Clear signal?'], G.map(g => { const k = skew(g.label); return [badge(g.label), esc(cutText(k.contig.name, 40)), ...(k.long ? [num(k.low.p - k.contig.start + 1), num(k.high.p - k.contig.start + 1), `${num(k.apart * k.contig.length)} bases (${pct(k.apart, 1)})`, fix(k.chance, 1) + ' times'] : ['-', '-', '-', '-']), reason(k)]; })]);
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

  // One panel for each pair: the words of four bases
  function tetraFigure(k) {
    const p = P(k), a = p.first, b = p.second, x = tetra(a), y = tetra(b);
    if (p.tetra === null) return none('We cannot calculate the correlation for these sequences.');
    const all = [...x, ...y].map(q => q.z), low = Math.min(...all), high = Math.max(...all), pad = (high - low) * 0.06, range = [low - pad, high + pad], step = niceTicks(Math.max(high, -low), 4)[1], ticks = [];
    for (let v = Math.ceil(range[0] / step) * step; v <= range[1]; v += step) ticks.push([v, String(Number(v.toPrecision(6)))]);
    const f = frame({ width: 1000, height: 520, x: range, y: range, xTicks: ticks, yTicks: ticks, xTitle: `z-score in genome ${a}`, yTitle: `z-score in genome ${b}` });
    let s = line(f.X(range[0]), f.Y(range[0]), f.X(range[1]), f.Y(range[1]), COLOR.soft, 1.5, 'stroke-dasharray="5 4"');
    const order = x.map((q, i) => ({ name: tetraName(q.w), twin: tetraName(q.twin), x: q.z, y: y[i].z })), byX = [...order].sort((u, v) => v.x - u.x || (u.name < v.name ? -1 : 1));
    for (const q of order) s += `<circle cx="${f.X(q.x).toFixed(1)}" cy="${f.Y(q.y).toFixed(1)}" r="5.5" fill="${COLOR.diff}" fill-opacity=".6" stroke="#fff" data-tip="${esc(`${q.name}${q.twin === q.name ? '' : ` / ${q.twin}`}: z-score ${fix(q.x, 1)} in ${a}, ${fix(q.y, 1)} in ${b}`)}"/>`;
    // Names of the three lowest dots above them, of the three highest dots below them: there the graph is usually free. A thin line joins name and dot.
    const placed = [];
    for (const [i, q] of [...byX.slice(-3), ...byX.slice(0, 3).reverse()].entries()) {
      const x0 = f.X(q.x), y0 = f.Y(q.y), wish = i < 3 ? -1 : 1, way = y0 + wish * 80 < 40 || y0 + wish * 80 > 450 ? -wish : wish, side = i < 3 ? 1 : -1;
      let yy = y0 + way * 34;
      while (placed.some(v => Math.abs(v[0] - x0) < 60 && Math.abs(v[1] - yy) < 18)) yy += way * 18;
      placed.push([x0, yy]);
      s += line(x0, y0 + way * 6, x0, yy - (way > 0 ? 0 : 10), COLOR.soft, 1.5) + text(x0 + side * 5, yy, q.name, side > 0 ? 'start' : 'end', 'halo');
    }
    const most = byX[0], least = byX[byX.length - 1];
    return panel(`Words of four bases: the correlation between ${a} and ${b} is ${correlationText(p.tetra)}`,
      `Each dot is one word and its reverse complement (${order.length} dots). In genome ${a}, ${most.name} is the most over-used word, and ${least.name} is the most avoided one.`, f.end(s), 'tetra',
      [['Word', 'Reverse complement', `z-score in ${a}`, `z-score in ${b}`, 'Difference'], byX.map(q => [`<code>${q.name}</code>`, `<code>${q.twin}</code>`, fix(q.x, 2), fix(q.y, 2), fix(q.y - q.x, 2)])]);
  }

  const sizeTable = () => {
    const base = i => g => `${num(g.count[i])}<br>(${pct(g.count[i] / g.known)})`, row = (name, of, pair, note) => ({ name, of, pair, note, closed: true });
    return wideTable('tab-size', 'Size and composition', '', [
      row('Name', g => esc(shortName(g.label))), row('Length (bases)', g => num(g.length), (p, k) => many(Math.abs(genome(k[0]).length - genome(k[1]).length), 'base'), 'pair: difference'),
      row('Contigs', g => num(g.contigs.length)), row('N50 (bases)', g => num(g.n50)), row('Longest contig (bases)', g => num(contigs(g.label).lengths[0])), row('Shortest contig (bases)', g => num(contigs(g.label).lengths[g.contigs.length - 1])),
      row('GC content', g => gcText(g), (p, k) => { const d = Math.abs(genome(k[0]).gc - genome(k[1]).gc); return (d && d < 0.001 ? '<0.001' : fix(d, d && d < 0.1 ? 3 : 2)) + ' points'; }, 'pair: difference'),
      row('Tetranucleotide correlation', undefined, p => correlationText(p.tetra)),
      row('A', base(0)), row('C', base(1)), row('G', base(2)), row('T', base(3)), row('Unknown letters (N)', g => num(g.unknown)),
      row('Repeated sequence', g => pct(g.repeated)), row('Predicted proteins', g => num(g.orfs), undefined, '100 amino acids or more'), row('Part inside predicted genes', g => pct(genes(g.label).covered / g.length)),
      row('SHA-256 of the sequence', g => `<code>${g.sha256.slice(0, 12)}</code>`)]);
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
      ['fig-tetra', () => together('fig-tetra', { name: 'Words of four bases, for each pair of genomes', all: true, words: 'Each panel has its own scale. Compare the shape of the cloud, not its size.' }, tetraFigure)]],
    method: how() }) };
};
