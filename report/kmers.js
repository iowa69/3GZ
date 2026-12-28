// kmers.js - level 2: the genomes as sets of words of 21 bases.
PARTS.kmers = R => {
  const { results, G, three, pairNames, P, pairBadges, cite, figure, noGraph, wideTable, method, section } = R;
  const sharing = results.sharing, all = sumOf(Object.values(sharing)), core = sharing['ABC'.slice(0, G.length)] || 0;
  const only = key => (key.length === G.length ? (three ? 'all three genomes' : 'both genomes') : key.length === 1 ? `genome ${key} only` : `genomes ${key[0]} and ${key[1]} only`);

  // One graph for all genomes: each bar is one genome, cut into the groups of words
  function wordBars() {
    let s = '', y = 6;
    const max = Math.max(1, ...G.map(g => g.distinctKmers));
    for (const g of G) {
      let x = 36;
      s += text(4, y + 32, g.label, 'start', 'genome', `fill="${COLOR[g.label]}"`);
      const groups = Object.entries(sharing).filter(([k, v]) => v && k.includes(g.label)).sort((a, b) => b[0].length - a[0].length || (a[0] < b[0] ? -1 : 1)), small = [];
      for (const [k, v] of groups) {
        const everywhere = k.length === G.length, own = k.length === 1, w = 950 * v / max, share = pct(v / g.distinctKmers, 1), name = everywhere ? (three ? 'in all three' : 'in both') : `only ${k.split('').join(' and ')}`;
        s += rect(x, y, Math.max(0.8, w), 48, everywhere ? COLOR.same : own ? fillOf(k) : '#8F9BAE', `${num(v)} k-mers: ${everywhere ? 'in all genomes' : own ? `only in genome ${k}` : `only in genomes ${k.split('').join(' and ')}`} (${pct(v / g.distinctKmers)})`);
        if (w > 210) s += text(x + w / 2, y + 30, `${name}: ${share}`, 'middle', own ? 'onfill' : 'value'); else small.push(`${name}: ${share}`);
        x += w;
      }
      s += text(36, y + 68, `${num(g.distinctKmers)} different words${small.length ? `. Small parts: ${small.join(', ')}` : ''}`, 'start', 'tick');
      y += 84;
    }
    return svg(1000, y - 6, 'Shared and own k-mers', s);
  }
  const wordData = () => { const keys = Object.keys(sharing).filter(k => sharing[k]).sort((a, b) => b.length - a.length || (a < b ? -1 : 1)); return [['Found in', '21-mers', ...G.map(g => `Part of the words of ${g.label}`)], keys.map(k => [only(k), num(sharing[k]), ...G.map(g => (k.includes(g.label) ? pct(sharing[k] / Math.max(1, g.distinctKmers)) : ''))])]; };
  // Two graphs next to each other, 500 units wide
  function jaccardFigure() {
    const W = 500, H = 350, L = 52, right = 16, shown = pairNames.filter(k => P(k).ani !== null || P(k).mash !== null), missing = pairNames.filter(k => !shown.includes(k));
    if (!shown.length) return noGraph('fig-mash', 'Shared k-mers against identity', 'The genomes share no 21-mer, and they do not align. So there is no point to draw.');
    const lowest = Math.min(90, ...shown.map(k => Math.floor((P(k).ani ?? P(k).mashIdentity) - 2))), low = Math.max(60, lowest);
    const cx = v => L + (W - L - right) * (v - low) / (100 - low), cy = v => 14 + (H - 74) * (1 - v), theoryLine = [];
    for (let i = 0; i <= 200; i++) { const id = low + (100 - low) * i / 200, keep = power(id / 100, S.k); theoryLine.push([cx(id), cy(keep / (2 - keep))]); }
    let s = '';
    for (const t of [0, 0.25, 0.5, 0.75, 1]) s += line(L, cy(t), W - right, cy(t)) + text(L - 8, cy(t) + 5, t.toFixed(2), 'end', 'tick');
    for (let t = 100, step = Math.max(1, niceTicks(100 - low, 5)[1]); t >= low; t -= step) s += text(cx(t), H - 38, t + '%', 'middle', 'tick');
    s += curve(theoryLine, COLOR.soft, 2.5);
    // Pairs at the same place get one name: "A-C, B-C"
    const theory = [], groups = [];
    for (const k of shown) {
      const p = P(k), id = p.ani ?? p.mashIdentity, out = id < low, x = cx(Math.max(low, id)), yy = cy(p.jaccard), keep = p.ani === null ? null : power(p.ani / 100, S.k), near = groups.find(g => Math.abs(g.x - x) < 90 && Math.abs(g.y - yy) < 20);
      theory.push([pairBadges(k), p.ani === null ? 'not given' : identityText(p.ani), keep === null ? 'not available' : correlationText(keep / (2 - keep)), correlationText(p.jaccard), keep === null ? 'not available' : fix(p.jaccard - keep / (2 - keep), 4)]);
      const name = `${k[0]}-${k[1]}${out ? ` (${identityText(id)})` : ''}`;
      if (near) near.names.push(name); else groups.push({ x, y: yy, names: [name] });
      s += out ? `<path d="M${(x - 12).toFixed(1)} ${yy.toFixed(1)}l14 -8v16z" fill="${COLOR.diff}"/>` : `<circle cx="${x.toFixed(1)}" cy="${yy.toFixed(1)}" r="7" fill="${p.ani === null ? '#fff' : COLOR.diff}" stroke="${COLOR.diff}" stroke-width="3" data-tip="${esc(`${p.first} and ${p.second}: Jaccard ${correlationText(p.jaccard)}, ${p.ani === null ? 'no ANI, Mash estimate' : 'ANI'} ${identityText(id)}`)}"/>`;
    }
    for (const g of groups) { const left = g.x > W / 2, low0 = g.y > H - 110; s += text(g.x + (left ? -14 : 14), g.y + (low0 ? -14 : 6), g.names.join(', '), left ? 'end' : 'start', 'halo'); }
    s += text((L + W) / 2, H - 8, 'Identity (ANI, measured by alignment)', 'middle', 'axis') + text(L + 4, 30, 'Jaccard index', 'start', 'axis halo');
    const first = shown[0];
    return figure('fig-mash', `Shared k-mers against identity: genomes ${first[0]} and ${first[1]} have a Jaccard index of ${correlationText(P(first).jaccard)}`,
      `The curve is the theory if SNPs are the only difference. A point below the curve means that a genome has DNA that the other one does not have.${missing.map(k => ` ${k[0]} and ${k[1]} share no 21-mer, so they have no point.`).join('')}`, svg(W, H, 'Jaccard index against identity', s), 'mash', [['Pair', 'ANI', 'Jaccard index in theory', 'Jaccard index measured', 'Measured minus theory'], theory]);
  }
  function methodsFigure() {
    const values = pairNames.map(k => { const p = P(k); return [k, [['ANI', p.ani], ['Mash', p.mash === null ? null : p.mashIdentity], ['Containment', p.containIdentity]]]; }), known = values.flatMap(v => v[1].map(q => q[1])).filter(v => v !== null);
    if (!known.length) return noGraph('fig-methods', 'Identity by three methods', 'The genomes share no 21-mer, and they do not align. So there is no value to show.');
    const least = Math.min(...known), low = least > 99.9 ? 99.8 : least > 99 ? 98.5 : Math.floor(least) - 1, H = values.length * 74 + 128, L = 76, X = v => L + (480 - L) * (v - low) / (100 - low), step = niceTicks(100 - low, 4)[1];
    let s = '';
    for (let t = 100; t >= low - 1e-9; t -= step) s += line(X(t), 74, X(t), H - 54) + text(X(t), H - 34, `${Number(t.toFixed(3))}%`, t === 100 ? 'end' : 'middle', 'tick');
    const mark = { ANI: (x, y) => `<circle cx="${x}" cy="${y}" r="8" fill="${COLOR.diff}"`, Mash: (x, y) => `<rect x="${x - 7}" y="${y - 7}" width="14" height="14" fill="#fff" stroke="${COLOR.ink}" stroke-width="3"`, Containment: (x, y) => `<path d="M${x} ${y - 10}l9 17h-18z" fill="#8F9BAE" stroke="${COLOR.ink}" stroke-width="2"` };
    values.forEach(([k, list], i) => {
      const y = 112 + i * 74;
      s += text(2, y + 6, `${k[0]} and ${k[1]}`, 'start', 'value') + line(L, y, 480, y);
      list.forEach(([name, v], j) => { if (v !== null) s += mark[name](Number(X(v).toFixed(1)), y + (j - 1) * 20) + ` data-tip="${esc(`${k[0]} and ${k[1]}, ${name}: ${identityText(v)}`)}"/>`; });
      if (list.every(q => q[1] === null)) s += text(L + 6, y - 6, 'no value: no shared 21-mer, no alignment', 'start', 'tick');
    });
    [['ANI', 'ANI (alignment)', 12, 14], ['Mash', 'Mash (shared 21-mers)', 180, 14], ['Containment', 'Containment (shared 21-mers)', 12, 44]].forEach(([name, label, x, y]) => { s += mark[name](x, y) + '/>' + text(x + 16, y + 6, label, 'start', 'value'); });
    s += text((L + 480) / 2, H - 8, 'Identity', 'middle', 'axis');
    const gaps = pairNames.filter(k => P(k).ani !== null && P(k).mash !== null).map(k => [k, Math.abs(P(k).ani - P(k).mashIdentity)]).sort((x, y) => y[1] - x[1]), most = gaps[0], points = v => (v < 0.005 ? 'less than 0.01' : fix(v));
    return figure('fig-methods', !most ? 'Identity by three methods: no pair has an ANI' : `Identity by three methods: Mash and ANI differ by ${gaps.length > 1 ? 'at most ' : ''}${points(most[1])} percentage points${gaps.length > 1 ? ` (${most[0][0]} and ${most[0][1]})` : ''}`,
      'Two different ways lead to the identity: the alignment, and the shared words. If they agree, you can trust the value more.', svg(500, H, 'Identity by three methods', s), 'methods', [['Pair', 'ANI (alignment)', 'Mash', 'Containment'], values.map(([k, list]) => [pairBadges(k), ...list.map(q => (q[1] === null ? 'not given' : identityText(q[1])))])]);
  }
  const wordTable = () => {
    const row = (name, of, pair, note) => ({ name, of, pair, note, closed: true });
    return wideTable('tab-kmers', 'The 21-mers of each genome and of each pair', '', [
      row('Different 21-mers', g => num(g.distinctKmers)), row('Only in this genome', g => `${num(sharing[g.label] || 0)}<br>(${pct((sharing[g.label] || 0) / Math.max(1, g.distinctKmers))})`), row('Shared 21-mers', undefined, p => num(p.sharedKmers)),
      row('Contained: first in second', undefined, p => pct(p.containA), 'part of the words of the first genome'), row('Contained: second in first', undefined, p => pct(p.containB), 'part of the words of the second genome'),
      row('Jaccard index', undefined, p => correlationText(p.jaccard)), row('Mash distance', undefined, p => (p.mash === null ? 'not defined' : fix(p.mash, 6))), row('Identity (Mash)', undefined, p => (p.mash === null ? 'not defined' : identityText(p.mashIdentity) + (p.jaccard < 0.01 ? ' (unreliable)' : ''))),
      row('Identity (containment)', undefined, p => identityText(p.containIdentity)), row('ANI, for comparison', undefined, p => (p.ani === null ? 'not given' : identityText(p.ani)), 'by alignment, level 4')]);
  };
  const upset = () => {
    const keys = three ? ['A', 'B', 'C', 'AB', 'AC', 'BC', 'ABC'] : ['A', 'B', 'AB'];
    return figure('fig-upset', `Groups of 21-mers: ${num(core)} ${core === 1 ? 'is' : 'are'} in ${three ? 'all three genomes' : 'both genomes'}`, 'The same words, sorted into groups. The filled dots show which genomes have the group.', upsetChart({ items: keys.map(key => ({ key, value: sharing[key] || 0 })), labels: G.map(g => g.label), totals: Object.fromEntries(G.map(g => [g.label, g.distinctKmers])), noun: '21-mers' }), 'upset', [['Found in', '21-mers', 'Part of all'], keys.map(k => [only(k), num(sharing[k] || 0), pct((sharing[k] || 0) / Math.max(1, all))])]);
  };
  const how = () => method(['A k-mer and its reverse complement count as one word (canonical k-mer). We compare the complete sets. Mash and sourmash compare a small sample of the set (a sketch), so they have a sampling error. We do not.',
    'If the Jaccard index is below 0.01, the identity from k-mers is not reliable: a few shared repeats or rRNA genes can dominate it.', `The graph with the filled dots is called an UpSet graph (${cite('lex2014')}).`],
    [`J = shared / (A + B - shared)`, `Mash distance D = -(1/k) x ln(2J / (1 + J)) ${cite('ondov2016')}`, 'Identity (Mash) = 1 - D', 'Identity (containment) = (shared / smaller set)^(1/k)', 'Curve: J = c / (2 - c), with c = identity^k'], ['k'], LINUX.kmers,
    ['Mash uses 1,000 k-mers by default. Use a larger sketch (<code>-s 100000</code>) to come closer to the exact value']);

  return { draw: () => section('kmers', {
    key: figure('fig-kmers', `All different 21-mers of each genome: ${pct(core / Math.max(1, all), 1)} of all words are in ${three ? 'all three genomes' : 'both genomes'}`, `Each bar is one genome, and its length is the number of different words. Light grey: in all genomes. ${three ? 'Dark grey: in two genomes. ' : ''}Genome colour: only in this genome.`, wordBars(), 'kmers', wordData()),
    table: wordTable(), extra: [['fig-methods fig-mash', () => `<div class="beside">${methodsFigure()}${jaccardFigure()}</div>`], ['fig-upset', upset]], method: how() }) };
};
