// reads.js - what the sequencing reads say about each assembly and about each difference.
PARTS.reads = R => {
  const { G, three, pairNames, openPairs, P, D, isOpen, badge, pairBadges, TYPE_WORDS, cite, seqOf, cell, where, xOf, span, placeTicks, goMark, figure, noGraph, panel, none, together, wideTable, tableBlock, saveTable, explain, table, toggle, method, section, smallBars, smallColumns } = R;
  const list = G.filter(g => g.reads), KINDS_OF = [['Supported', 'supported', COLOR.same], ['Contradicted', 'contradicted', COLOR.diff], ['Mixed', 'mixed', '#C25E8B'], ['Unclear', 'unclear', '#8F9BAE']];
  const judged = (k, l) => P(k).reads?.[l], sum = j => (j ? j.supported + j.contradicted + j.mixed + j.unclear : 0), withReads = k => [...k].filter(l => list.some(g => g.label === l));

  // Each difference, tested with the reads of each genome that has reads
  const evidence = () => together('fig-evidence', { name: 'Do the reads show the bases of their own assembly?', key: 'evidence', side: true, all: true, words: 'We test each difference between two genomes with the reads of each genome. The full width of a graph is 100% of the tested differences.' }, k => {
    const tested = withReads(k).filter(l => sum(judged(k, l)));
    if (!withReads(k).length) return none(`Genome ${k[0]} and genome ${k[1]} have no reads.`);
    if (!isOpen(k)) return none('This pair does not align, so the reads cannot test a difference.');
    if (!tested.length) return none('There is no difference between the two genomes, so there is nothing to test.');
    const graph = l => { const j = judged(k, l), all = sum(j); return `<p class="viewname">Reads of ${badge(l)}: ${many(all, 'difference')} tested</p>${smallBars(`Evidence of the reads of genome ${l}`, KINDS_OF.map(([name, key, fill]) => [name, j[key] / all, fill, `${num(j[key])} (${pct(j[key] / all, 1)})`]), 100, 1)}`; };
    const count = (l, t, v) => D(k).variants.filter(u => u.type === t && u[l === k[0] ? 'readA' : 'readB'] === v).length;
    return panel('', '', `<div class="duo">${tested.map(l => `<div>${graph(l)}</div>`).join('')}</div>`, '', [['Kind of difference', 'Reads of', ...KINDS_OF.map(q => q[0])], tested.flatMap(l => TYPE_WORDS.map((n, t) => [cap(n), badge(l), ...[1, 2, 3, 4].map(v => num(count(l, t, v)))]))]);
  });
  // One small panel for each genome
  const perGenome = (id, name, words, key, make) => {
    const parts = list.map(g => [g, make(g)]), [button, text1] = explain(key), [numbers, tables] = toggle('The exact numbers', 'Close the numbers', 'numbers', parts.map(([g, q]) => `<div data-part="${g.label}"><h4>${badge(g.label)}</h4>${table(...q.data)}</div>`).join('') + saveTable(id.replace(/^fig-/, '')));
    return `<figure id="${id}"><figcaption>${name}</figcaption><p class="words">${words}</p><div class="side">${parts.map(([g, q]) => `<div class="panel"><p class="panel-title">${badge(g.label)} ${q.title}</p>${q.body}</div>`).join('')}</div><div class="under">${button}${numbers}</div>${text1}${tables}</figure>`;
  };
  const depth = () => perGenome('fig-depth', 'How often does each 21-mer of an assembly occur in its reads?', 'Only 21-mers that the assembly has once. Plum bars are below the support limit. The last bar holds all higher values. Each panel has its own scale.', 'depth', g => {
    const r = g.reads, last = r.histogram.length - 1, step = Math.max(1, Math.ceil(last / 5));
    return { title: `median ${many(r.kmerDepth, 'time')}, limit ${many(r.threshold, 'read')}`, data: [['Times seen', 'k-mers'], r.histogram.map((v, i) => [i === last ? `${i} or more` : i, num(v)])],
      body: smallColumns(`Depth of the 21-mers of genome ${g.label}`, r.histogram.map((v, i) => ({ value: v, fill: i < r.threshold ? COLOR.diff : COLOR[g.label], tip: `${num(v)} k-mers occur ${i}${i === last ? ' times or more' : i === 1 ? ' time' : ' times'}` })), r.histogram.map((v, i) => [i, i === last ? `${i}+` : i]).filter(([i]) => i === last || (i % step === 0 && i < last - step / 2)), 'Times seen in the reads') };
  });
  const quality = () => {
    const longest = Math.max(...list.map(g => g.reads.quality.length)), W = 1000, H = 250, x = i => 60 + 925 * i / Math.max(1, longest - 1), y = v => 24 + 170 * (1 - Math.min(45, v) / 45), mean = q => (q.length ? sumOf(q) / q.length : 0);
    const same = (f, by = '') => { const all = [...new Set(list.map(f))]; return listOf(all.map(v => `${v} ${by ? '' : '('}${by}${listOf(list.filter(g => f(g) === v).map(g => g.label))}${by ? '' : ')'}`)); };       // equal values of several genomes stand once
    if (!longest) return noGraph('fig-quality', 'Quality of the reads', 'The files have no quality scores.');
    let s = [0, 10, 20, 30, 40].map(t => line(60, y(t), 985, y(t)) + text(52, y(t) + 5, String(t), 'end', 'tick')).join('');
    list.forEach((g, i) => { const q = g.reads.quality; s += curve(q.map((v, j) => [x(j), y(v)]), COLOR[g.label], 3, ['', 'stroke-dasharray="12 5"', 'stroke-dasharray="3 5"']['ABC'.indexOf(g.label)]) + text(70 + i * 210, y(4), `${g.label}: mean ${fix(mean(q), 1)}`, 'start', 'halo'); });
    s += text(60, 214, '1', 'start', 'tick') + text(985, 214, longest === 500 ? '500 and more' : String(longest), 'end', 'tick') + text(520, H - 8, 'Position in the read (base)', 'middle', 'axis') + text(60, 15, 'Mean quality score (Phred)', 'start', 'axis');
    const every = Math.ceil(longest / 50), rows = Array.from({ length: longest }, (_, i) => i).filter(i => i % every === 0 || i === longest - 1);
    return figure('fig-quality', `Quality of the reads: the mean is ${same(g => fix(mean(g.reads.quality), 1), 'for ')}`, `The line is the mean score at each position of the reads. The scores predict one error in ${same(g => `${num(1 / Math.max(1e-9, g.reads.meanError))} bases`)}.`, svg(W, H, 'Read quality', s), 'quality', [['Position in the read', ...list.map(g => `Mean score, reads of ${g.label}`)], rows.map(i => [i + 1, ...list.map(g => (g.reads.quality[i] === undefined ? '-' : fix(g.reads.quality[i], 2)))])]);
  };
  // The depth along each genome: the median of each window, divided by the median of the whole genome
  const windowsOf = g => { const out = []; for (const c of seqOf(g.label).contigs) for (let from = 0; from < c.length; from += g.gcWindow) out.push({ from: c.start + from, to: c.start + Math.min(c.length, from + g.gcWindow) - 1 }); return out; };
  const depthMap = () => {
    const known = list.filter(g => g.reads.kmerDepth > 0 && g.reads.depthTrack?.length), TOP = 3, x0 = 46, x1 = 1000;
    if (!known.length) return noGraph('fig-depthmap', 'Depth along the genome', 'The depth is too low for this graph.');
    const rows = known.map(g => { const w = windowsOf(g), r = g.reads; return { g, w, v: w.map((_, i) => (r.depthTrack[i] ?? null) === null ? null : r.depthTrack[i] / r.kmerDepth) }; });
    let s = '';
    rows.forEach(({ g, w, v }, i) => {
      const top = i * 128 + 28, base = top + 66, y = q => base - 66 * Math.min(TOP, q) / TOP, X = p => xOf(g.label, p, x1 - x0, x0), k = openPairs.find(q => q[0] === g.label);
      s += text(x0, top - 10, `Genome ${g.label}: 1x is the median, ${many(g.reads.kmerDepth, 'read')}`, 'start', 'axis strong') + [0, 1, 2, 3].map(q => line(x0, y(q), x1, y(q), q === 1 ? COLOR.soft : COLOR.path, q === 1 ? 1.5 : 1) + text(x0 - 8, y(q) + 5, q === TOP ? '3x+' : `${q}x`, 'end', 'tick')).join('');
      if (seqOf(g.label).contigs.length <= 60) s += seqOf(g.label).contigs.slice(1).map(c => line(X(c.start), top, X(c.start), base, COLOR.soft, 1, 'stroke-dasharray="3 3"')).join('');
      s += w.map((q, n) => (v[n] === null ? '' : rect(X(q.from), y(v[n]), Math.max(1, X(q.to) - X(q.from)), Math.max(2, base - y(v[n])), v[n] < 0.5 || v[n] > 1.5 ? COLOR.diff : COLOR[g.label]))).join('');
      s += w.map((q, n) => rect(X(q.from), top, Math.max(1, X(q.to) - X(q.from)), 66, 'transparent', `${where(g.label, q.from)} to ${num(q.to - seqOf(g.label).contigs[contigAt(seqOf(g.label), q.from)].start + 1)}: ${v[n] === null ? 'no 21-mer that the assembly has once' : `${fix(v[n], 2)}x the median`}`, k ? goMark(k, q.from) : '')).join('') + `<g pointer-events="none">${line(x0, y(1), x1, y(1), COLOR.ink, 1.5, 'stroke-dasharray="6 4"')}</g>` + placeTicks(g.label, base + 20, x0, x1);
    });
    const odd = rows.map(q => q.v.filter(v => v !== null && (v < 0.5 || v > 1.5)).length);
    return figure('fig-depthmap', `Depth along the genome: ${sumOf(odd) ? `far from the median in ${listOf(rows.map((q, i) => `${many(odd[i], 'window')} of ${q.g.label}`))}` : 'all windows are near the median'}`, 'Plum bars are below half of the median, or above 1.5 times the median.', svg(1000, rows.length * 128 + 6, 'Depth along each genome', s), 'depthmap',
      [['Genome', 'Window', 'Median depth', 'Compared with the genome'], rows.flatMap(({ g, w, v }) => w.map((q, n) => [badge(g.label), `${cell(g.label, q.from)}`, g.reads.depthTrack[n] === null || g.reads.depthTrack[n] === undefined ? '-' : num(g.reads.depthTrack[n]), v[n] === null ? '-' : `${fix(v[n], 2)}x`]))]);
  };
  const contigTable = () => {
    const rows = list.flatMap(g => seqOf(g.label).contigs.map((c, i) => ({ g, c, d: g.reads.contigDepth?.[i] ?? null }))).sort((x, y) => y.c.length - x.c.length), SHOWN = 20;
    const cells = ({ g, c, d }) => [badge(g.label), esc(cutText(c.name, 40)), num(c.length), d === null ? '-' : `${num(d)}x`, d === null || !g.reads.kmerDepth ? '-' : `${fix(d / g.reads.kmerDepth, 2)}x`];
    return tableBlock('tab-contigdepth', `Depth of ${rows.length > SHOWN ? `the ${SHOWN} longest contigs` : 'each contig'}`, 'A small contig with a much higher depth can be a plasmid with several copies in each cell, or a repeat that the assembly joined into one copy.', ['Genome', 'Contig', 'Length', 'Median depth', 'Compared with the genome'], rows.slice(0, SHOWN).map(cells),
      rows.length > SHOWN ? { all: { head: ['Genome', 'Contig', 'Length', 'Median depth', 'Compared with the genome'], count: rows.length, rows: () => rows.map(cells) } } : {});
  };
  // Places of an assembly that no read supports, and the difference of the comparison that stands there
  const HEAD = ['Genome', 'Place', 'Bases without support', '21-mers in a row without a read', 'What stands there'];
  const placesTable = () => {
    const all = list.flatMap(g => (g.reads.unsupported || []).map(u => ({ l: g.label, ...u }))), total = sumOf(list.map(g => g.reads.unsupportedCount || 0)), SHOWN = 12;
    if (!total) return noGraph('tab-unsupported', 'Places without support by reads', 'There are none: every 21-mer of the assembly occurs in the reads.');
    const notes = ({ l, contig, start, length }) => {
      const c = seqOf(l).contigs[contig], p = c.start + start - 1, out = [];
      if (start <= S.k || start + length > c.length - S.k) out.push('end of a contig: fewer reads cover it');
      for (const k of openPairs) if (k.includes(l)) { const v = D(k).variants.find(q => Math.abs((l === k[0] ? q.a : q.b) - p) <= 1); if (v) out.push(`${TYPE_WORDS[v.type]} between ${pairBadges(k)}`); }
      return out.join(', ');
    };
    const cells = u => [badge(u.l), `${esc(cutText(seqOf(u.l).contigs[u.contig].name, 30))}, base ${num(u.start)}`, num(u.length), num(u.words), notes(u)];
    return tableBlock('tab-unsupported', `Places without support by reads: ${listOf(list.map(g => `${num(g.reads.unsupportedCount || 0)} in ${g.label}`))}`, `The longest places stand first. One wrong base makes a row of ${S.k} such 21-mers.`, HEAD, all.slice(0, SHOWN).map(cells), all.length > SHOWN ? { all: { head: HEAD, count: all.length, rows: () => all.map(cells) } } : {});
  };
  const readsTable = () => {
    const row = (name, f, note) => ({ name, note, of: g => (g.reads ? f(g.reads) : '<span class="none">no reads</span>') }), low = r => (r.kmerDepth < 10 ? '<br>(low: weak evidence)' : r.baseDepth < LIMITS.goodDepth.value ? '<br>(below 50x)' : '');
    return wideTable('tab-reads', 'The reads in numbers', '', [row('Reads used', r => num(r.reads) + (r.capped ? `<br>(we stopped at ${S.readDepthCap}x)` : '')), row('Bases used', r => num(r.bases)), row('Read length', r => `${num(r.minLength)} to ${num(r.maxLength)} (mean ${fix(r.meanLength, 1)})`), row('Mean error', r => pct(r.meanError, 3), 'from the quality scores'), row('Depth', r => fix(r.baseDepth, 1) + 'x' + low(r), 'bases / genome length; 50x is recommended'), row('Median depth of a 21-mer', r => num(r.kmerDepth) + 'x'),
      row('21-mers of the assembly found in the reads', r => pct(r.seen, 3)), row('Places without support by reads', r => `${num(r.unsupportedCount || 0)} (${many(r.unsupportedBases || 0, 'base')})`), row('21-mers of the reads found in the assembly', r => pct(r.foundShare, 2)), row('Quality value of the assembly (QV)', r => (r.qv === null ? 'no missing 21-mer, so no upper limit' : fix(r.qv, 1) + (r.kmerDepth < 20 ? '<br>(depth too low for a good estimate)' : ''))), row('Reads needed to support a base', r => num(r.threshold))]);
  };
  const how = () => method(['We do not map the reads. For each difference we take the 21-mers that show one allele only: they cover the place, occur once in their own assembly, and do not occur in the other one. Then we count them in the reads.', 'Depth along the genome: we take the 21-mers that the assembly has once, and use the median of their counts in each window. A place without support is a row of 21-mers of the assembly that no read has. Its length is the number of bases that no 21-mer of the reads covers.', `Recommended depth for an assembly: 50x or more (${cite('riesco2024')}).`], ['depth = bases in reads / genome length', `QV = -10 x log10(E), E = 1 - (1 - missing / all)^(1/k) ${cite('rhie2020')}`, 'wrong bases in the assembly = genome length x 10^(-QV / 10)', '21-mers without a sequencing error = (1 - mean error)^21'], ['readDepthCap', 'minReadSupport', 'k'], LINUX.reads,
    ['mapping tools count reads per base. We count k-mers, so our depth is a little lower', `we stop reading at ${S.readDepthCap}x`, 'we count each different k-mer once for the QV. Another tool may count a repeated k-mer several times']);
  return { draw: () => section('reads', { key: evidence() + depth(), table: readsTable(), extra: [['fig-depthmap', depthMap], ['fig-quality', quality], ['tab-unsupported', placesTable]].concat(list.some(g => seqOf(g.label).contigs.length > 1) ? [['tab-contigdepth', contigTable]] : []), method: how() }) };
};
