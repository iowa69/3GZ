// reads.js - what the sequencing reads say about each assembly and about each difference.
PARTS.reads = R => {
  const { G, three, pairNames, P, D, isOpen, badge, pairBadges, TYPE_WORDS, cite, figure, noGraph, panel, none, together, wideTable, saveTable, explain, table, toggle, method, section, small, smallBars, smallColumns } = R;
  const list = G.filter(g => g.reads), KINDS_OF = [['Supported', 'supported', COLOR.same], ['Contradicted', 'contradicted', COLOR.diff], ['Mixed', 'mixed', '#C25E8B'], ['Unclear', 'unclear', '#8F9BAE']];
  const judged = (k, l) => P(k).reads?.[l], sum = j => (j ? j.supported + j.contradicted + j.mixed + j.unclear : 0), withReads = k => [...k].filter(l => list.some(g => g.label === l));

  // Each difference, tested with the reads of each genome that has reads
  const evidence = () => together('fig-evidence', { name: 'Do the reads show the bases of their own assembly?', key: 'evidence', side: true, all: true, words: 'We test each difference between two genomes with the reads of each genome. The bars are parts of all tested differences, so all panels have the same scale.' }, k => {
    const tested = withReads(k).filter(l => sum(judged(k, l)));
    if (!withReads(k).length) return none(`Genome ${k[0]} and genome ${k[1]} have no reads.`);
    if (!isOpen(k)) return none('This pair does not align, so the reads cannot test a difference.');
    if (!tested.length) return none('There is no difference between the two genomes, so there is nothing to test.');
    const graph = l => { const j = judged(k, l), all = sum(j); return `<p class="viewname">Reads of ${badge(l)}: ${many(all, 'difference')} tested</p>${smallBars(`Evidence of the reads of genome ${l}`, KINDS_OF.map(([name, key, fill]) => [name, j[key] / all, fill, `${num(j[key])} (${pct(j[key] / all, 1)})`]), 100, 1)}`; };
    const count = (l, t, v) => D(k).variants.filter(u => u.type === t && u[l === k[0] ? 'readA' : 'readB'] === v).length;
    return panel('', '', tested.map(graph).join(''), '', [['Kind of difference', 'Reads of', ...KINDS_OF.map(q => q[0])], tested.flatMap(l => TYPE_WORDS.map((n, t) => [cap(n), badge(l), ...[1, 2, 3, 4].map(v => num(count(l, t, v)))]))]);
  });
  // One small panel for each genome
  const perGenome = (id, name, words, key, make) => {
    const parts = list.map(g => [g, make(g)]), [button, text1] = explain(key), [numbers, tables] = toggle('The exact numbers', 'Close the numbers', 'numbers', parts.map(([g, q]) => `<div data-part="${g.label}"><h4>${badge(g.label)}</h4>${table(...q.data)}</div>`).join('') + saveTable(id.replace(/^fig-/, '')));
    return `<figure id="${id}"><figcaption>${name}</figcaption><p class="words">${words}</p><div class="side">${parts.map(([g, q]) => `<div class="panel"><p class="panel-title">${badge(g.label)} ${q.title}</p>${q.body}</div>`).join('')}</div><div class="under">${button}${numbers}</div>${text1}${tables}</figure>`;
  };
  const depth = () => perGenome('fig-depth', `Depth: how often each 21-mer of an assembly occurs in the reads`, 'Plum bars are below the support limit. The last bar holds all higher values. Each panel has its own scale.', 'depth', g => {
    const r = g.reads, last = r.histogram.length - 1, step = Math.max(1, Math.ceil(last / 5));
    return { title: `median ${many(r.kmerDepth, 'time')}, limit ${many(r.threshold, 'read')}`, data: [['Times seen', 'k-mers'], r.histogram.map((v, i) => [i === last ? `${i} or more` : i, num(v)])],
      body: smallColumns(`Depth of the 21-mers of genome ${g.label}`, r.histogram.map((v, i) => ({ value: v, fill: i < r.threshold ? COLOR.diff : COLOR[g.label], tip: `${num(v)} k-mers occur ${i}${i === last ? ' times or more' : i === 1 ? ' time' : ' times'}` })), r.histogram.map((v, i) => [i, i === last ? `${i}+` : i]).filter(([i]) => i === last || (i % step === 0 && i < last - step / 2)), 'Times seen in the reads') };
  });
  const quality = () => {
    const longest = Math.max(...list.map(g => g.reads.quality.length)), W = 1000, H = 250, x = i => 60 + 925 * i / Math.max(1, longest - 1), y = v => 24 + 170 * (1 - Math.min(45, v) / 45), mean = q => (q.length ? sumOf(q) / q.length : 0);
    if (!longest) return noGraph('fig-quality', 'Quality of the reads', 'The files have no quality scores.');
    let s = [0, 10, 20, 30, 40].map(t => line(60, y(t), 985, y(t)) + text(52, y(t) + 5, String(t), 'end', 'tick')).join('');
    list.forEach((g, i) => { const q = g.reads.quality; s += curve(q.map((v, j) => [x(j), y(v)]), COLOR[g.label], 3, ['', 'stroke-dasharray="12 5"', 'stroke-dasharray="3 5"']['ABC'.indexOf(g.label)]) + text(70 + i * 210, y(4), `${g.label}: mean ${fix(mean(q), 1)}`, 'start', 'halo'); });
    s += text(60, 214, '1', 'start', 'tick') + text(985, 214, longest === 500 ? '500 and more' : String(longest), 'end', 'tick') + text(520, H - 8, 'Position in the read (base)', 'middle', 'axis') + text(60, 15, 'Mean quality score (Phred)', 'start', 'axis');
    const every = Math.ceil(longest / 50), rows = Array.from({ length: longest }, (_, i) => i).filter(i => i % every === 0 || i === longest - 1);
    return figure('fig-quality', `Quality of the reads: the mean is ${listOf(list.map(g => `${fix(mean(g.reads.quality), 1)} for ${g.label}`))}`, `The line is the mean score at each position of the reads. The scores predict one error in ${listOf(list.map(g => `${num(1 / Math.max(1e-9, g.reads.meanError))} bases (${g.label})`))}.`, svg(W, H, 'Read quality', s), 'quality', [['Position in the read', ...list.map(g => `Mean score, reads of ${g.label}`)], rows.map(i => [i + 1, ...list.map(g => (g.reads.quality[i] === undefined ? '-' : fix(g.reads.quality[i], 2)))])]);
  };
  const readsTable = () => {
    const row = (name, f, note) => ({ name, note, of: g => (g.reads ? f(g.reads) : '<span class="none">no reads</span>') }), low = r => (r.kmerDepth < 10 ? '<br>(low: weak evidence)' : r.baseDepth < LIMITS.goodDepth.value ? '<br>(below 50x)' : '');
    return wideTable('tab-reads', 'The reads in numbers', '', [row('Reads used', r => num(r.reads) + (r.capped ? `<br>(we stopped at ${S.readDepthCap}x)` : '')), row('Bases used', r => num(r.bases)), row('Read length', r => `${num(r.minLength)} to ${num(r.maxLength)}<br>(mean ${fix(r.meanLength, 1)})`), row('Mean error', r => pct(r.meanError, 3), 'from the quality scores'), row('Depth', r => fix(r.baseDepth, 1) + 'x' + low(r), 'bases / genome length; 50x is recommended'), row('Median depth of a 21-mer', r => num(r.kmerDepth) + 'x'),
      row('21-mers of the assembly found in the reads', r => pct(r.seen, 3)), row('21-mers of the reads found in the assembly', r => pct(r.foundShare, 2)), row('Quality value of the assembly (QV)', r => (r.qv === null ? 'no missing 21-mer, so no upper limit' : fix(r.qv, 1) + (r.kmerDepth < 20 ? '<br>(depth too low for a good estimate)' : ''))), row('Reads needed to support a base', r => num(r.threshold))]);
  };
  const how = () => method(['We do not map the reads. For each difference we take the 21-mers that show one allele only: they cover the place, occur once in their own assembly, and do not occur in the other one. Then we count them in the reads.', `Recommended depth for an assembly: 50x or more (${cite('riesco2024')}).`], ['depth = bases in reads / genome length', `QV = -10 x log10(E), E = 1 - (1 - missing / all)^(1/k) ${cite('rhie2020')}`, 'wrong bases in the assembly = genome length x 10^(-QV / 10)', '21-mers without a sequencing error = (1 - mean error)^21'], ['readDepthCap', 'minReadSupport', 'k'], LINUX.reads,
    ['mapping tools count reads per base. We count k-mers, so our depth is a little lower', `we stop reading at ${S.readDepthCap}x`, 'we count each different k-mer once for the QV. Another tool may count a repeated k-mer several times']);
  return { draw: () => section('reads', { key: evidence() + depth(), table: readsTable(), extra: [['fig-quality', quality]], method: how() }) };
};
